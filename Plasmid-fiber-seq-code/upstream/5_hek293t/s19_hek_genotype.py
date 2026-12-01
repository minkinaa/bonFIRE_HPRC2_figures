#!/usr/bin/env python3
"""Supplementary figure, step 1: which library alleles does endogenous HEK293T carry at each locus?

Replaces the archived scripts/hek_genotype.py (archive/2026-09-29_pre_realign/) with the same per-fiber
assignment but a written-down, stricter locus rule, current reference files, a MAPQ filter and an
independent check against the PS01332 small-variant VCF.

Data
  PS01332: HEK293T genomic Fiber-seq (68x, same cell stock), sliced over every placed locus (+/- 2 kb).
  HEK293T is hypotriploid with long LOH tracts and ~30% of reads are unphased, so HiPhase HP tags are not used.

Per fiber (unchanged from the archived script)
  - primary, mapped, MAPQ >= MIN_MAPQ (new), spanning the hg38 core +/- SPAN_PAD bp;
  - the read's bases over the core (reverse-complemented for '-' loci) are compared with every construct insert
    at that locus by global edit distance;
  - allele call: closest insert if within max(MIN_ERR_ALLOWED, ERR_RATE * len) edits and strictly closer than
    every other insert; else 'novel' (too far) or 'ambiguous' (tie);
  - driver call: closest with-driver insert vs closest without-driver insert ('with' / 'without' / 'tie');
    informative only if the closer of the two is within the edit tolerance (new).

Per locus (new rule; fixed before looking at any accessibility readout)
  - n_inf = informative with + without fibers; minor = the smaller of the two.
  - n_inf < MIN_INFORMATIVE                                -> undetermined
  - minor / n_inf <= HOM_MAX_MINOR                          -> hom_with / hom_without
  - minor / n_inf >= HET_MIN_MINOR and minor >= HET_MIN_N  -> het
  - otherwise                                              -> unclear   (old rule had no such zone)
  - allele pair: construct alleles carried by >= PRESENT_FRAC of assigned fibers and >= PRESENT_MIN_N fibers.
    For het loci the pair gives the matching plasmid contrast (dbw_vs_obo = natural pair as in panel b;
    dbw_vs_dbo / obw_vs_obo = driver-only pair within one haplotype background).

Independent check (VCF)
  Single-substitution drivers at loci where a construct insert equals hg38 exactly: the driver base is placed on
  hg38, the hg38 base is asserted, and the PS01332 VCF genotype there is converted to a driver state.

Inputs   output/realign/refs/{allele_index.tsv, inserts.fa}, output/figB/hek/locus_hg38.tsv,
         output/figB/hek/slice/ps01332.loci.ft13.bam, output/figB/ps01332/PS01332.vcf.gz, hg38.fa,
         output/plasmid_background/locus_calls.tsv (bins; only for the summary counts),
         output/figB/hek/hek_locus_genotype.tsv (old calls; only for the agreement table)
Outputs  output/plasmid_background/hek293t/
           hek_fibers.tsv.gz              one row per spanning primary fiber (incl. MAPQ-failed, flagged)
           hek_genotype.tsv               one row per library locus
           hek_genotype_vcf_check.tsv     per-locus read call vs VCF call
           hek_genotype_by_bin.tsv        driver state x panel-b bin
           hek_genotype_vs_old.tsv        new vs archived call
           hek_genotype_summary.json      every number quoted in the log
"""
from __future__ import annotations

import collections
import csv
import gzip
import json
import random
import sys
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
REFS = ROOT / "output/realign/refs"
HEK = ROOT / "output/figB/hek"
BAM = HEK / "slice/ps01332.loci.ft13.bam"
VCF = ROOT / "output/figB/ps01332/PS01332.vcf.gz"
HG38 = "/mmfs1/gscratch/stergachislab/assemblies/simple-names/hg38.fa"
BINS = ROOT / "output/plasmid_background/locus_calls.tsv"
OLD = HEK / "hek_locus_genotype.tsv"
OUT = ROOT / "output/plasmid_background/hek293t"

SPAN_PAD = 5
MIN_MAPQ = 20
MIN_ERR_ALLOWED = 3
ERR_RATE = 0.02
MIN_INFORMATIVE = 10
HOM_MAX_MINOR = 0.05
HET_MIN_MINOR = 0.15
HET_MIN_N = 3
PRESENT_FRAC = 0.15
PRESENT_MIN_N = 3

ROLE_SHORT = {"driver_bg_with": "dbw", "driver_bg_without": "dbo",
              "outgroup_bg_with": "obw", "outgroup_bg_without": "obo"}
CARRIES = {"dbw": True, "obw": True, "dbo": False, "obo": False}
PAIR_CONTRAST = {("dbw", "obo"): "dbw_vs_obo", ("dbo", "dbw"): "dbw_vs_dbo",
                 ("obo", "obw"): "obw_vs_obo", ("dbo", "obw"): "obw_vs_dbo"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def edit_distance(a: str, b: str) -> int:
    """Global Levenshtein distance (Myers/Hyyro bit-vector, pattern a); same code as the archived script."""
    m = len(a)
    if m == 0:
        return len(b)
    peq: dict[str, int] = collections.defaultdict(int)
    for i, ch in enumerate(a):
        peq[ch] |= 1 << i
    mask = (1 << m) - 1
    top = 1 << (m - 1)
    pv, mv, score = mask, 0, m
    for ch in b:
        eq = peq.get(ch, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & mask)
        mh = pv & xh
        if ph & top:
            score += 1
        elif mh & top:
            score -= 1
        ph = ((ph << 1) | 1) & mask
        mh = (mh << 1) & mask
        pv = mh | (~(xv | ph) & mask)
        mv = ph & xv
    return score


def _dp(a: str, b: str) -> int:
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def self_test() -> None:
    rng = random.Random(1)
    for _ in range(300):
        a = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 90)))
        b = list(a)
        for _ in range(rng.randint(0, 8)):
            k = rng.randrange(len(b) + 1)
            op = rng.choice("sid")
            if op == "s" and k < len(b):
                b[k] = rng.choice("ACGT")
            elif op == "i":
                b.insert(k, rng.choice("ACGT"))
            elif op == "d" and k < len(b):
                del b[k]
        b = "".join(b)
        assert edit_distance(a, b) == _dp(a, b), (a, b)
    assert locus_state(0, 9) == "undetermined" and locus_state(20, 0) == "hom_with"
    assert locus_state(1, 19) == "hom_without" and locus_state(14, 6) == "het"
    assert locus_state(18, 2) == "unclear" and locus_state(10, 2) == "unclear"  # 2/12 = 0.167 but n < 3


def query_boundary(read: pysam.AlignedSegment, ref_pos: int) -> int | None:
    r, q = read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):
            if r <= ref_pos <= r + n:
                return q + (ref_pos - r)
            r += n
            q += n
        elif op in (2, 3):
            if r <= ref_pos <= r + n:
                return q
            r += n
        elif op in (1, 4):
            q += n
    return None


def locus_state(n_with: int, n_without: int) -> str:
    n = n_with + n_without
    if n < MIN_INFORMATIVE:
        return "undetermined"
    minor = min(n_with, n_without)
    f = minor / n
    if f <= HOM_MAX_MINOR:
        return "hom_with" if n_with > n_without else "hom_without"
    if f >= HET_MIN_MINOR and minor >= HET_MIN_N:
        return "het"
    return "unclear"


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def single_substitution(a: str, b: str) -> int | None:
    if len(a) != len(b):
        return None
    diff = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    return diff[0] if len(diff) == 1 else None


def main() -> int:
    self_test()
    OUT.mkdir(parents=True, exist_ok=True)
    inserts = read_fasta(REFS / "inserts.fa")
    ai = list(csv.DictReader(open(REFS / "allele_index.tsv"), delimiter="\t"))
    assert len(ai) == len(inserts) == 6000 and all(r["contig"] in inserts for r in ai)
    short = {r["contig"]: ROLE_SHORT[r["role"]] for r in ai}
    members: dict[str, list[str]] = collections.defaultdict(list)
    for r in ai:
        members[r["peak_id"]].append(r["contig"])
    place = {r["peak_id"]: r for r in csv.DictReader(open(HEK / "locus_hg38.tsv"), delimiter="\t")}
    assert set(place) == set(members), "placement table and allele index disagree on loci"

    bam = pysam.AlignmentFile(str(BAM), "rb")
    vcf = pysam.VariantFile(str(VCF))
    fa = pysam.FastaFile(HG38)

    fib_fh = gzip.open(OUT / "hek_fibers.tsv.gz", "wt")
    fw = csv.writer(fib_fh, delimiter="\t", lineterminator="\n")
    fw.writerow(["fiber", "peak_id", "mapq", "pass_mapq", "seg_len", "call", "best_contig", "best_role",
                 "best_d", "second_d", "driver_call", "d_with", "d_without"])
    geno_cols = ["peak_id", "hg38_chrom", "hg38_start", "hg38_end", "strand", "n_members", "placement_flags",
                 "n_span_all", "n_low_mapq", "n_span", "n_assigned", "n_ambiguous", "n_novel",
                 "n_dbw", "n_dbo", "n_obw", "n_obo", "present_roles",
                 "n_driver_with", "n_driver_without", "n_driver_tie", "driver_with_frac",
                 "driver_state", "het_pair", "plasmid_contrast", "flags"]
    geno_rows, vcf_rows = [], []

    for i, peak in enumerate(sorted(members)):
        loc = place[peak]
        row = {k: "" for k in geno_cols}
        row.update(peak_id=peak, n_members=len(members[peak]), placement_flags=loc["flags"])
        if not loc["hg38_start"]:
            row.update(driver_state="not_placed_hg38")
            geno_rows.append(row)
            continue
        chrom, hs, he, strand = loc["hg38_chrom"], int(loc["hg38_start"]), int(loc["hg38_end"]), loc["strand"]
        row.update(hg38_chrom=chrom, hg38_start=hs, hg38_end=he, strand=strand)
        alleles = {n: inserts[n] for n in members[peak]}
        has_w = any(CARRIES[short[n]] for n in alleles)
        has_wo = any(not CARRIES[short[n]] for n in alleles)
        assert has_w and has_wo, peak
        per_role, calls, drv = collections.Counter(), collections.Counter(), collections.Counter()
        n_all = n_low = 0
        for r in bam.fetch(chrom, hs, he):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            if r.reference_start > hs - SPAN_PAD or r.reference_end < he + SPAN_PAD:
                continue
            a, b = query_boundary(r, hs), query_boundary(r, he)
            if a is None or b is None or b <= a:
                continue
            seg = r.query_sequence[a:b].upper()
            if strand == "-":
                seg = revcomp(seg)
            n_all += 1
            ok_mapq = r.mapping_quality >= MIN_MAPQ
            d = {n: (0 if seg == s else edit_distance(s, seg)) for n, s in alleles.items()}
            order = sorted(d, key=d.get)
            best, bd = order[0], d[order[0]]
            sd = d[order[1]] if len(order) > 1 else None
            allowed = max(MIN_ERR_ALLOWED, ERR_RATE * len(alleles[best]))
            call = "novel" if bd > allowed else ("ambiguous" if sd == bd else "assigned")
            dw = min(v for k, v in d.items() if CARRIES[short[k]])
            dwo = min(v for k, v in d.items() if not CARRIES[short[k]])
            if dw == dwo:
                dc = "tie"
            elif min(dw, dwo) > allowed:
                dc = "uninformative"
            else:
                dc = "with" if dw < dwo else "without"
            fw.writerow([r.query_name, peak, r.mapping_quality, int(ok_mapq), len(seg), call, best, short[best],
                         bd, "" if sd is None else sd, dc, dw, dwo])
            if not ok_mapq:
                n_low += 1
                continue
            calls[call] += 1
            if call == "assigned":
                per_role[short[best]] += 1
            drv[dc] += 1
        n_span, n_ass = n_all - n_low, calls["assigned"]
        present = sorted(k for k, v in per_role.items()
                         if n_ass and v / n_ass >= PRESENT_FRAC and v >= PRESENT_MIN_N)
        state = locus_state(drv["with"], drv["without"])
        nd = drv["with"] + drv["without"]
        flags = []
        if n_all and n_low / n_all > 0.2:
            flags.append("many_low_mapq")
        if n_span and calls["ambiguous"] / n_span > 0.2:
            flags.append("many_ambiguous")
        if n_span and calls["novel"] / n_span >= 0.5:
            flags.append("mostly_novel")
        pair = contrast = ""
        if state == "het":
            pair = "+".join(present)
            contrast = PAIR_CONTRAST.get(tuple(present), "other")
        row.update(n_span_all=n_all, n_low_mapq=n_low, n_span=n_span, n_assigned=n_ass,
                   n_ambiguous=calls["ambiguous"], n_novel=calls["novel"],
                   n_dbw=per_role["dbw"], n_dbo=per_role["dbo"], n_obw=per_role["obw"], n_obo=per_role["obo"],
                   present_roles=",".join(present), n_driver_with=drv["with"], n_driver_without=drv["without"],
                   n_driver_tie=drv["tie"], driver_with_frac=f"{drv['with'] / nd:.3f}" if nd else "",
                   driver_state=state, het_pair=pair, plasmid_contrast=contrast, flags=",".join(flags))
        geno_rows.append(row)

        # VCF check: single-substitution driver, an insert that equals hg38 exactly, same length as the core
        ref_core = fa.fetch(chrom, hs, he).upper()
        ref_core_o = revcomp(ref_core) if strand == "-" else ref_core
        w = [n for n in alleles if CARRIES[short[n]]]
        wo = [n for n in alleles if not CARRIES[short[n]]]
        pairs = [(x, y) for x in w for y in wo if single_substitution(alleles[x], alleles[y]) is not None
                 and ref_core_o in (alleles[x], alleles[y])]
        if pairs:
            x, y = pairs[0]
            off = single_substitution(alleles[x], alleles[y])
            pos0 = hs + off if strand == "+" else he - 1 - off
            b_with, b_wo = alleles[x][off], alleles[y][off]
            if strand == "-":
                b_with, b_wo = revcomp(b_with), revcomp(b_wo)
            refb = fa.fetch(chrom, pos0, pos0 + 1).upper()
            assert refb in (b_with, b_wo), (peak, refb, b_with, b_wo)
            gt_s, alts = "not_in_vcf", set()
            for rec in vcf.fetch(chrom, pos0, pos0 + 1):
                if rec.pos - 1 != pos0 or len(rec.ref) != 1:
                    continue
                gt = rec.samples[0].get("GT")
                filt = ",".join(rec.filter.keys()) or "."
                if gt is None or None in gt:
                    gt_s = f"nocall:{filt}"
                    continue
                gt_s = f"{'/'.join(map(str, gt))}:{filt}"
                alts = {rec.alleles[g] for g in gt}
            if gt_s == "not_in_vcf":
                alts = {refb}
            vcf_state = ("" if not alts else "het" if alts == {b_with, b_wo} else
                         "hom_with" if alts == {b_with} else "hom_without" if alts == {b_wo} else "other_allele")
            vcf_rows.append({"peak_id": peak, "hg38_chrom": chrom, "hg38_pos1": pos0 + 1, "ref": refb,
                             "base_with": b_with, "base_without": b_wo, "vcf_gt": gt_s, "vcf_state": vcf_state,
                             "read_state": state, "n_driver_with": drv["with"], "n_driver_without": drv["without"]})
        if i % 250 == 0:
            print(f"[s19] {i:,}/{len(members):,} loci", file=sys.stderr, flush=True)
    fib_fh.close()

    def write(name: str, rows: list[dict], cols: list[str]) -> None:
        with open(OUT / name, "w") as fh:
            wr = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)

    write("hek_genotype.tsv", geno_rows, geno_cols)
    write("hek_genotype_vcf_check.tsv", vcf_rows, list(vcf_rows[0]))
    g = {r["peak_id"]: r for r in geno_rows}
    assert len(g) == 2501

    # driver state x panel-b bin
    states = ["het", "hom_with", "hom_without", "unclear", "undetermined", "not_placed_hg38"]
    bins = list(csv.DictReader(open(BINS), delimiter="\t"))
    assert len(bins) == 2179
    bin_of = lambda case: "both_closed" if case == "neither" else "ge1_open"
    by_bin = collections.Counter((bin_of(b["case_L08"]), g[b["locus"]]["driver_state"]) for b in bins)
    contrast_bin = collections.Counter((bin_of(b["case_L08"]), g[b["locus"]]["plasmid_contrast"])
                                       for b in bins if g[b["locus"]]["driver_state"] == "het")
    bin_rows = []
    for bn in ("ge1_open", "both_closed"):
        rr = {"bin": bn, **{s: by_bin[(bn, s)] for s in states}}
        rr["total"] = sum(rr[s] for s in states)
        for ct in ("dbw_vs_obo", "dbw_vs_dbo", "obw_vs_obo", "obw_vs_dbo", "other"):
            rr[f"het_{ct}"] = contrast_bin[(bn, ct)]
        bin_rows.append(rr)
    assert bin_rows[0]["total"] == 718 and bin_rows[1]["total"] == 1461
    write("hek_genotype_by_bin.tsv", bin_rows, list(bin_rows[0]))

    # new vs archived calls
    old = {r["peak_id"]: r["driver_state"] for r in csv.DictReader(open(OLD), delimiter="\t")}
    vs = collections.Counter((old.get(p, "not_placed_hg38"), r["driver_state"]) for p, r in g.items())
    write("hek_genotype_vs_old.tsv", [{"old": a, "new": b, "n_loci": n} for (a, b), n in sorted(vs.items())],
          ["old", "new", "n_loci"])

    vc = collections.Counter((r["vcf_state"], r["read_state"]) for r in vcf_rows)
    called = [r for r in vcf_rows if r["read_state"] in ("het", "hom_with", "hom_without")]
    summary = {
        "params": {k: globals()[k] for k in ("SPAN_PAD", "MIN_MAPQ", "MIN_ERR_ALLOWED", "ERR_RATE",
                                             "MIN_INFORMATIVE", "HOM_MAX_MINOR", "HET_MIN_MINOR", "HET_MIN_N",
                                             "PRESENT_FRAC", "PRESENT_MIN_N")},
        "loci": len(g),
        "driver_state": dict(collections.Counter(r["driver_state"] for r in geno_rows)),
        "het_contrast": dict(collections.Counter(r["plasmid_contrast"] for r in geno_rows
                                                 if r["driver_state"] == "het")),
        "flags": dict(collections.Counter(f for r in geno_rows for f in r["flags"].split(",") if f)),
        "fibers_per_locus_median": sorted(int(r["n_span"]) for r in geno_rows if r["n_span"] != "")[
            len([r for r in geno_rows if r["n_span"] != ""]) // 2],
        "vcf_check": {"loci": len(vcf_rows), "read_called": len(called),
                      "agree": sum(r["vcf_state"] == r["read_state"] for r in called),
                      "table": {f"vcf={a}|read={b}": n for (a, b), n in sorted(vc.items())}},
        "by_bin": bin_rows,
        "new_vs_old_same": sum(n for (a, b), n in vs.items() if a == b),
    }
    json.dump(summary, open(OUT / "hek_genotype_summary.json", "w"), indent=1)
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
