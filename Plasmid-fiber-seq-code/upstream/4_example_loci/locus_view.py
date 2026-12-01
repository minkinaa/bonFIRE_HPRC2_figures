#!/usr/bin/env python3
"""Fiberscope bundle and coverage summary for one locus of the plasmid library.

Usage: scripts/locus_view.py <peak_id> <label>      e.g. chr6_32451902_32452150 XL9

Reads come from output/realign/plasmid.alleles.fire.bam (one contig per allele). The view BAM holds the primary
records that pass the pre-specified core read filter (ANALYSIS_LOG.md, 2026-09-29): xt == assigned,
xs in {full_intact, full_defect, partial_insert}, whole-read m6A/AT 0.02-0.3 (per-read values from
output/qc/m6a/plasmid.reads.tsv.gz, the table Figure A used). Its header keeps only this locus's contigs, so the
Fiberscope reference picker lists just these alleles.

Footprints: the realigned BAM carries fibertools 0.13 calls only (Ma tag: nucleosomes, MSPs, FIRE), which have no
TF / PIC footprints. The view BAM is therefore run through fiberhmm-call (Hia5 / PacBio bundled model), exactly as
the lab plasmid pipeline does (plasmid-fiberseq-pipeline run_plasmid_fs.sh): --circular only for full-length
plasmid reads (split_for_fiberhmm.py criteria), linear mode for the rest, --min-mapq 0 --primary. FiberHMM writes
MA/AQ (nuc+ / msp+ / tf+ sections), which Fiberscope reads (tf+ intervals are binned by size into PIC 40-69 bp,
TF 20-39 bp, sub-TF < 20 bp), plus legacy ns/nl/as/al. The fibertools Ma/Aq tags are kept unchanged.

Paired sessions: Fiberscope shows several samples in one session only when they share one reference contig. The
two alleles of each haplotype background differ only at the designed variant (same length, same coordinates), so
for each background, <bg>_session/ holds one BAM per allele with its reads moved onto one contig
<label>_<bg>, plus that contig's .fa / .gbk (natural allele's sequence; the designed variant is annotated).

Per allele, refs/<contig>.fa and .gbk: the contig sequence (rotated, NotI cut = position 1, same coordinates
as the BAM) with backbone features lifted from pGL4.11c_SV40.gb by exact sequence match, plus the insert, the
Gibson arms, the designed variant and the driver/outgroup background differences.

Outputs output/locus_views/<label>/{<label>.view.bam(.bai), refs/, driver_session/, outgroup_session/,
coverage.tsv, README.md}
"""
from __future__ import annotations

import re
import shutil
import subprocess
import sys
from datetime import date
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[1]
RA = ROOT / "output/realign"
BAM = RA / "plasmid.alleles.fire.bam"
LO, HI = 0.02, 0.3
KEEP_XS = {"full_intact", "full_defect", "partial_insert"}
SKIP_FEATURES = {"source", "primer_bind"}
COMP = str.maketrans("ACGTN", "TGCAN")
FIBERHMM = "/mmfs1/home/bmallo/miniconda3/envs/general/bin/fiberhmm-call"
END_SLOP, CLIP_MAX, LEN_FRAC = 50, 100, 1.1  # full-length plasmid read, as split_for_fiberhmm.py
BACKGROUNDS = {"driver": ("dbw", "dbo", "dbw"), "outgroup": ("obw", "obo", "obo")}  # with, without, natural


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    out, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def genbank_features(path: Path) -> tuple[str, list[tuple[str, str, int, int, int]]]:
    """(sequence, [(type, label, start0, end0, strand)]) from a simple single-record GenBank file."""
    text = open(path).read()
    seq = re.sub(r"[^a-zA-Z]", "", text.split("\nORIGIN", 1)[1].split("//")[0]).upper()
    feats, cur = [], None
    for line in text.split("\nORIGIN")[0].split("FEATURES", 1)[1].splitlines()[1:]:
        if len(line) > 5 and line[5] != " ":
            ftype, loc = line[5:21].strip(), line[21:].strip()
            m = re.match(r"(complement\()?(\d+)\.\.(\d+)", loc)
            cur = [ftype, "", int(m[2]) - 1, int(m[3]), -1 if m[1] else 1]
            feats.append(cur)
        elif cur and "/label=" in line:
            cur[1] = line.split("/label=", 1)[1].strip().strip('"')
    return seq, [tuple(f) for f in feats if f[0] not in SKIP_FEATURES]


def lift(contig_seq: str, bb_seq: str, feats) -> tuple[list, list[str]]:
    """Place each backbone feature by an exact, unique match of its sequence (either strand) in the contig."""
    placed, missed = [], []
    for ftype, label, s, e, strand in feats:
        sub = bb_seq[s:e]
        hits = [(m.start(), strand) for m in re.finditer(f"(?={sub})", contig_seq)]
        hits += [(m.start(), -strand) for m in re.finditer(f"(?={rc(sub)})", contig_seq)]
        if len(hits) == 1:
            placed.append((ftype, label, hits[0][0], hits[0][0] + len(sub), hits[0][1]))
        else:
            missed.append(f"{label} ({len(hits)} matches)")
    return placed, missed


def write_gbk(path: Path, name: str, seq: str, feats, definition: str) -> None:
    lines = [f"LOCUS       {name[:16]:<16} {len(seq):>11} bp    DNA     linear   SYN "
             f"{date.today().strftime('%d-%b-%Y').upper()}",
             f"DEFINITION  {definition}", f"ACCESSION   {name}", f"VERSION     {name}", "KEYWORDS    .",
             "SOURCE      .", "  ORGANISM  .", "            .", "FEATURES             Location/Qualifiers"]
    for ftype, label, s, e, strand in sorted(feats, key=lambda f: (f[2], -f[3])):
        loc = f"{s + 1}..{e}" if e - s > 1 else f"{s + 1}"
        lines.append(f"     {ftype:<16}{f'complement({loc})' if strand < 0 else loc}")
        lines.append(f'                     /label="{label}"')
    lines.append("ORIGIN")
    low = seq.lower()
    for i in range(0, len(low), 60):
        lines.append(f"{i + 1:>9} " + " ".join(low[j:j + 10] for j in range(i, min(i + 60, len(low)), 10)))
    lines.append("//")
    path.write_text("\n".join(lines) + "\n")


def is_full_length(r: pysam.AlignedSegment, L: int) -> bool:
    if r.is_unmapped or r.has_tag("SA"):
        return False
    cig = r.cigartuples
    clip = sum(n for op, n in (cig[0], cig[-1]) if op == 4)
    return (r.reference_start <= END_SLOP and r.reference_end >= L - END_SLOP and clip <= CLIP_MAX
            and r.query_length <= LEN_FRAC * L)


def call_footprints(inp: Path, out_bam: Path, work: Path) -> dict[str, int]:
    """fiberhmm-call: circular mode for full-length plasmid reads, linear for the rest; merged, sorted, indexed."""
    work.mkdir(exist_ok=True)
    n = {"circ": 0, "linear": 0}
    with pysam.AlignmentFile(inp) as f:
        L = dict(zip(f.references, f.lengths))
        outs = {m: pysam.AlignmentFile(work / f"{m}.bam", "wb", template=f) for m in n}
        for r in f.fetch(until_eof=True):
            m = "circ" if is_full_length(r, L[r.reference_name]) else "linear"
            outs[m].write(r)
            n[m] += 1
        for o in outs.values():
            o.close()
    parts = []
    for m in n:
        if not n[m]:
            continue
        with open(work / f"{m}.fiberhmm.log", "w") as log:
            subprocess.run([FIBERHMM, "-i", str(work / f"{m}.bam"), "-o", str(work / f"{m}.fp.bam"), "--enzyme",
                            "hia5", "--seq", "pacbio", "--min-mapq", "0", "--primary", "-c", "4"]
                           + (["--circular"] if m == "circ" else []), stderr=log, check=True)
        pysam.sort("-o", str(work / f"{m}.fp.sorted.bam"), str(work / f"{m}.fp.bam"))
        parts.append(str(work / f"{m}.fp.sorted.bam"))
    pysam.merge("-f", str(out_bam), *parts)
    pysam.index(str(out_bam))
    n_out = int(pysam.view("-c", str(out_bam)).strip())
    assert n_out == sum(n.values()), (n, n_out)
    shutil.rmtree(work)
    return n


def write_session(view: Path, out: Path, label: str, bg: str, contigs: dict[str, str], seq: str,
                  feats: list) -> None:
    """One BAM per allele of a background, reads moved onto one shared contig, plus that contig's .fa/.gbk."""
    out.mkdir(exist_ok=True)
    name = f"{label}_{bg}"
    with pysam.AlignmentFile(view) as src:
        lens = dict(zip(src.references, src.lengths))
        assert len({lens[c] for c in contigs.values()}) == 1, f"{bg}: alleles differ in length; no shared coordinates"
        hdr = src.header.to_dict()
        hdr["SQ"] = [{"SN": name, "LN": len(seq)}]
        for which, c in contigs.items():
            tmp = out / f"{name}.{which}.unsorted.bam"
            with pysam.AlignmentFile(tmp, "wb", header=hdr) as dst:
                for rec in src.fetch(c):
                    d = rec.to_dict()
                    d["ref_name"] = name
                    if d["next_ref_name"] not in ("*", "="):
                        d["next_ref_name"] = name
                    dst.write(pysam.AlignedSegment.from_dict(d, dst.header))
            bam = out / f"{name}.{which}.bam"
            pysam.sort("-o", str(bam), str(tmp))
            tmp.unlink()
            pysam.index(str(bam))
    (out / f"{name}.fa").write_text(f">{name}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    write_gbk(out / f"{name}.gbk", name, seq, feats, f"{label} {bg} haplotype (natural allele's sequence); "
              "linearized at NotI (cut = position 1)")


def main(peak: str, label: str) -> None:
    out = ROOT / "output/locus_views" / label
    (out / "refs").mkdir(parents=True, exist_ok=True)
    idx = pd.read_csv(RA / "refs/allele_index.tsv", sep="\t")
    al = idx[idx.peak_id == peak].sort_values("role").reset_index(drop=True)
    if al.empty:
        sys.exit(f"{peak}: not in {RA / 'refs/allele_index.tsv'}")
    contigs = list(al.contig)
    seqs = read_fasta(RA / "refs/alleles.fa")

    # --- references ---
    bb_seq, bb_feats = genbank_features(ROOT / "pGL4.11c_SV40.gb")
    ins = {c: seqs[c][s:e] for c, s, e in zip(al.contig, al.insert_start, al.insert_end)}
    same_len = len({len(v) for v in ins.values()}) == 1
    missed_all = set()
    allele_feats = {}
    for r in al.itertuples():
        seq = seqs[r.contig]
        feats, missed = lift(seq, bb_seq, bb_feats)
        missed_all.update(missed)
        feats += [("misc_feature", "left Gibson arm", r.arm_l_start, r.insert_start, 1),
                  ("misc_feature", "right Gibson arm", r.insert_end, r.arm_r_end, 1),
                  ("misc_feature", f"insert {peak} ({r.role})", r.insert_start, r.insert_end, 1)]
        if same_len:  # every insert position where the alleles of this locus differ
            for i in range(r.insert_len):
                bases = {ins[c][i] for c in contigs}
                if len(bases) > 1:
                    alleles = "/".join(f"{c.split('_')[3]}:{ins[c][i]}" for c in contigs)
                    # designed variant = differs within a background (with vs without); else background difference
                    bg = {c.split("_")[3][0] for c in contigs}
                    kind = ("designed variant" if any(len({ins[c][i] for c in contigs if c.split("_")[3][0] == b}) > 1
                                                      for b in bg) else "background diff")
                    feats.append(("variation", f"{kind}, insert pos {i + 1} {alleles}", r.insert_start + i,
                                  r.insert_start + i + 1, 1))
        allele_feats[r.contig] = feats
        fa = out / "refs" / f"{r.contig}.fa"
        fa.write_text(f">{r.contig}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
        write_gbk(out / "refs" / f"{r.contig}.gbk", r.contig, seq, feats,
                  f"{peak} {r.role}; linearized at NotI (cut = position 1), insert {r.insert_start + 1}-"
                  f"{r.insert_end}")
        pysam.faidx(str(fa))

    # --- per-read m6A (Figure A table) ---
    m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                     usecols=["read_name", "n_at", "n_m6a", "allele"])
    m6 = m6[m6.allele.isin(contigs)]
    m6a = dict(zip(m6.read_name, m6.n_m6a / m6.n_at.where(m6.n_at > 0)))

    # --- view BAM + coverage ---
    rows = {c: dict(contig=c, role=al.set_index("contig").role[c], primary_records=0, assigned=0,
                    assigned_core_structure=0, pass_core_filter=0, full_intact_pass=0) for c in contigs}
    with pysam.AlignmentFile(BAM) as src:
        hdr = src.header.to_dict()
        hdr["SQ"] = [sq for sq in hdr["SQ"] if sq["SN"] in contigs]
        hdr.setdefault("PG", []).append({"ID": "locus_view", "PN": "locus_view.py",
                                         "CL": f"scripts/locus_view.py {peak} {label}"})
        tmp = out / f"{label}.view.unsorted.bam"
        with pysam.AlignmentFile(tmp, "wb", header=hdr) as dst:
            new_tid = {sq["SN"]: i for i, sq in enumerate(hdr["SQ"])}
            for c, s, e in zip(al.contig, al.insert_start, al.insert_end):
                for rec in src.fetch(c):
                    if rec.is_secondary or rec.is_supplementary:
                        continue
                    row = rows[c]
                    row["primary_records"] += 1
                    if rec.get_tag("xt") != "assigned":
                        continue
                    row["assigned"] += 1
                    if rec.get_tag("xs") not in KEEP_XS:
                        continue
                    row["assigned_core_structure"] += 1
                    f = m6a.get(rec.query_name)
                    if f is None or not (LO <= f <= HI):
                        continue
                    row["pass_core_filter"] += 1
                    row["full_intact_pass"] += rec.get_tag("xs") == "full_intact"
                    a = pysam.AlignedSegment.from_dict(rec.to_dict(), dst.header)
                    a.reference_id = new_tid[c]
                    dst.write(a)
    view = out / f"{label}.view.bam"
    split = call_footprints(tmp, view, out / "fiberhmm_work")
    tmp.unlink()
    print("fiberhmm-call reads:", split)

    # --- paired sessions: with / without the variant on one shared contig per background ---
    tag = {c.split("_")[3]: c for c in contigs}
    for bg, (w, wo, nat) in BACKGROUNDS.items():
        if not {w, wo} <= tag.keys():
            continue
        feats = []
        for f in allele_feats[tag[nat]]:
            if f[0] == "variation":
                if not f[1].startswith("designed variant"):
                    continue
                i = f[2] - al.insert_start[0]
                f = (f[0], f"designed variant, insert pos {i + 1}: with {ins[tag[w]][i]} / without {ins[tag[wo]][i]}",
                     *f[2:])
            elif f[1].startswith("insert "):
                f = (f[0], f"insert {peak} ({bg})", *f[2:])
            feats.append(f)
        write_session(view, out / f"{bg}_session", label, bg,
                      {"with_variant": tag[w], "without_variant": tag[wo]}, seqs[tag[nat]], feats)

    cov = pd.DataFrame(rows.values())
    led_cov = pd.read_csv(ROOT / "output/walkthrough/06_coverage_filters.tsv", sep="\t")
    med = led_cov.loc[~led_cov.blocklisted, "reads"].median()
    cov["library_median_assigned"] = med
    cov["assigned_percentile"] = [round((led_cov.loc[~led_cov.blocklisted, "reads"] < n).mean() * 100, 1)
                                  for n in cov.assigned]
    cov.to_csv(out / "coverage.tsv", sep="\t", index=False)

    # --- README ---
    md = [f"# {label} · {peak}", "",
          "Fiberscope: open https://bmallo.github.io/Plasmid_FS_dashboard/ (Chrome/Edge), drop "
          f"`{label}.view.bam` + `.bai`, pick an allele in the reference picker, and add "
          "`refs/<allele>.gbk` (features) and `.fa` (sequence). Coordinates are the realigned allele contigs: "
          "NotI cut = position 1, insert at "
          f"{al.insert_start[0] + 1}-{al.insert_end[0]}.", "",
          "View BAM = primary records passing the pre-specified core read filter "
          "(assigned; full_intact / full_defect / partial_insert; m6A/AT 0.02-0.3). Built by "
          f"`scripts/locus_view.py {peak} {label}` from `output/realign/plasmid.alleles.fire.bam`.", "",
          "| allele | role | primary reads | assigned | + structure | + m6A window (in BAM) | of which full_intact |",
          "|---|---|---:|---:|---:|---:|---:|"]
    md += [f"| {r.contig} | {r.role} | {r.primary_records:,} | {r.assigned:,} | {r.assigned_core_structure:,} | "
           f"{r.pass_core_filter:,} | {r.full_intact_pass:,} |" for r in cov.itertuples()]
    md += ["", "## Paired sessions (with vs without the variant, one browser session each)", "",
           "`driver_session/` and `outgroup_session/`: drop BOTH `.bam` files (+ `.bai`) of one folder into one "
           "session, then that folder's `.gbk` and `.fa`. The two alleles of a background are the same length and "
           "differ only at the designed variant, so their reads share one contig (natural allele's sequence; the "
           "variant is annotated in the `.gbk`).", "",
           "## Footprints", "",
           "TF / PIC footprints come from `fiberhmm-call` (Hia5 / PacBio bundled model; `--circular` for "
           f"full-length reads ({split['circ']}), linear for the rest ({split['linear']})), written to `MA` "
           "(`tf+` track; Fiberscope bins it PIC 40-69 bp, TF 20-39 bp, sub-TF < 20 bp). The fibertools calls stay "
           "in `Ma`. Caveat: FiberHMM calls a footprint > 500 bp on most of these lightly methylated reads, so "
           "footprint occupancy is not yet trustworthy for this run."]
    if missed_all:
        md += ["", "Backbone features not placed (no unique exact match): " + ", ".join(sorted(missed_all))]
    (out / "README.md").write_text("\n".join(md) + "\n")
    print(cov.to_string(index=False))
    if missed_all:
        print("not placed:", sorted(missed_all))


if __name__ == "__main__":
    main(*sys.argv[1:3])
