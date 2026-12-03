#!/usr/bin/env python3
"""LTR13 (HERV, PS01779 construct HERV): genomic FIRE and TF-footprint profiles from HPRC reads that carry the
non-reference LTR13 insertion (user 2026-11-24: "make a plot of the genomic FIRE and TF footprints. However, this region
has difficulty mapping to hg38 or CHM13").

The element: a ~1 kb non-reference insertion after CHM13 chr6:32,491,049 (HLA region). Christy LaFlamme built a contig
= CHM13 chr6:1-33,231,258 with the HiFi-majority consensus of the insertion (1,006 bp, from HG02132) spliced in after
32,491,049 (.../claflamm/projects/HPRC/T2T_HLA_entire_locus/nonref_ins_chr6_32491049/ref/chr6_ins32491049.fa). The
plasmid insert (HERV contig 3179-4183, 0-based) equals contig 32,491,048-32,492,052 (0-based) exactly (1,004 / 1,004
bases: the last CHM13 base before the insertion + consensus bases 1-1,003; checked here).

Reads: Christy's slices of the HPRC DSA-surjected CHM13 CRAMs (<sample>.HLA_entire_locus.bam, chr6:29.48-33.23 Mb; the
CRAMs themselves are no longer on klone), PacBio samples PS00971-PS00990 only (as the d / e genomic tracks; ONT FIRE has
not been checked against PacBio). Primary reads over the site whose CIGAR holds an insertion >= 800 bp within 100 bp
of 32,491,049 are re-aligned (minimap2 2.28 map-hifi, -y keeps MM/ML/as/al/aq/HP) to the contig; tags are in read
coordinates, so FIRE calls (as/al/aq from the DSA FIRE pipeline) and m6A stay valid. Carriers found (2026-11-24 scan):
HG01358, HG02074, HG02132 (homozygous), HG02135, HG02486, HG02559, HG02886.
Read filter, as the d / e genomic tracks (s57 --m6a-window) and the plasmid: primary alignment covering the LTR13
  +/- 100 bp; whole-read m6A / AT 0.02-0.3 (ft extract total_m6a_bp / total_AT_bp).
Allele per read (as s57's exact-haplotype grouping, adapted to 1 kb with HiFi errors): the carriers hold three LTR13
  alleles (SIG below); "A" = the plasmid sequence, which is the genomic track of the figure; B and C are profiled too.
FIRE: ft extract --all ref_fire_starts / lengths (as s41 / s57). TF: FiberHMM via tf_footprints.py, 20-60 bp.
Per base, each read counts once (FIRE elements or footprints of one read that touch after liftover are merged), and the
  TF denominator is the read's reference span, as FIRE's (2026-11-24: removed single-base spikes from 1-bp read
  deletions and touching intervals).
Per base: share of the reads covering it with FIRE / a TF footprint over it, pooled over samples (as s57).
Outputs output/locus_views/LTR13/genomic/{reads.tsv, profiles.tsv (per allele), summary.tsv (per allele), carriers.tsv,
        LTR13_genomic.bam(.bai)}
Usage: s114_ltr13_genomic_profiles.py            (general env; compute node)
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from Bio import Align

import tf_footprints as tfp
from s41_genomic_wide_profiles import ft_rows, ints
from s12_example_profiles import LO, HI

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/locus_views/LTR13/genomic"
CL = Path("/mmfs1/gscratch/stergachislab/claflamm/projects/HPRC/T2T_HLA_entire_locus")
CONTIG_FA = CL / "nonref_ins_chr6_32491049/ref/chr6_ins32491049.fa"
CONTIG = "chr6_ins32491049"
PLASMID_FA = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/ONT_vs_PacBio_plasmid_FS/results/work/"
                  "references/HPRC_all_plasmids_corrected.fa")
P_INS = (3179, 4183)                       # plasmid HERV insert, 0-based half-open
SITE = 32491049                            # CHM13 1-based last base before the insertion (= 0-based index of the 1st ins)
G0 = SITE - 1                              # contig 0-based start of the plasmid-equivalent LTR13
COVER, MIN_INS, THREADS = 100, 800, 4
SAMTOOLS = "/mmfs1/home/bmallo/miniconda3/envs/MPRA/bin/samtools"
MINIMAP2 = "/mmfs1/home/bmallo/miniconda3/envs/general/bin/minimap2"
TAGS = "MM,ML,MN,as,al,aq,ns,nl,nq,HP"


# LTR13 alleles among the carriers (recurrent differences from the plasmid insert in >= 5 reads, 2026-11-24 scan;
# 0-based insert positions, construct plus strand): A = the plasmid sequence (no signature difference); B and C = two
# other alleles. Scattered 1-bp homopolymer deletions (insert 729, 801, 884, 961; seen in reads of all alleles) are
# read errors and are ignored. A read is B / C with all (or all but one) of that allele's differences and none of the
# other's; anything else is "other" and excluded.
SIG = {"B": {(373, "snv", "G", "C"), (448, "del", "G", ""), (465, "snv", "C", "A"), (483, "snv", "T", "C"),
             (501, "snv", "C", "T"), (889, "snv", "G", "A")},
       "C": {(26, "snv", "C", "T"), (554, "snv", "A", "G"), (676, "snv", "T", "G"), (994, "snv", "C", "A")}}
ALLELES = {"A": "plasmid sequence", "B": "6 differences (373, 448del, 465, 483, 501, 889)",
           "C": "4 differences (26, 554, 676, 994)"}
_AL = Align.PairwiseAligner()
_AL.mode, _AL.match_score, _AL.mismatch_score, _AL.open_gap_score, _AL.extend_gap_score = "global", 2, -3, -5, -1


def diffs(ref: str, seg: str) -> set:
    """Differences of a read segment from ref: (ref pos 0-based, kind, ref bases, read bases)."""
    al = _AL.align(ref, seg)[0]
    out, pt, pq = set(), 0, 0
    for (t0, t1), (q0, q1) in zip(*al.aligned):
        if t0 > pt or q0 > pq:
            out.add((pt, "del" if q0 == pq else "ins" if t0 == pt else "sub", ref[pt:t0], seg[pq:q0]))
        out.update((t0 + i, "snv", ref[t0 + i], seg[q0 + i]) for i in range(t1 - t0) if ref[t0 + i] != seg[q0 + i])
        pt, pq = t1, q1
    if pt < len(ref) or pq < len(seg):
        out.add((pt, "end", ref[pt:], seg[pq:]))
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    work = OUT / "work"
    work.mkdir(exist_ok=True)
    with pysam.FastaFile(str(PLASMID_FA)) as f:
        pins = f.fetch("HERV", *P_INS).upper()
    with pysam.FastaFile(str(CONTIG_FA)) as f:
        gins = f.fetch(CONTIG, G0, G0 + len(pins)).upper()
    assert pins == gins, "plasmid LTR13 != contig"
    G1 = G0 + len(pins)

    # 1. carriers and their insertion reads
    rows, names = [], {}
    for bam in sorted(CL.glob("HG*_PS009*_PacBio.HLA_entire_locus.bam")):
        s = bam.name.split(".")[0]
        n_ins = n_no = 0
        with pysam.AlignmentFile(str(bam)) as b:
            for r in b.fetch("chr6", SITE - 30, SITE + 30):
                if r.flag & 0x904:
                    continue
                rp, hit = r.reference_start, False
                for op, ln in r.cigartuples:
                    if op == 1 and ln >= MIN_INS and abs(rp - SITE) < 100:
                        hit = True
                    if op in (0, 2, 3, 7, 8):
                        rp += ln
                if hit:
                    n_ins += 1
                    names.setdefault(s, []).append(r.query_name)
                elif r.reference_start < SITE - 100 and r.reference_end > SITE + 100:
                    n_no += 1
        rows.append((s, n_ins, n_no))
    car = pd.DataFrame(rows, columns=["sample", "reads_with_insertion", "reads_without"])
    car["genotype"] = np.where(car.reads_with_insertion == 0, "absent",
                               np.where(car.reads_without == 0, "homozygous", "heterozygous"))
    car.to_csv(OUT / "carriers.tsv", sep="\t", index=False)
    print(car[car.reads_with_insertion > 0].to_string(index=False))

    # 2. re-align those reads (tags carried) to the insertion contig
    fq = work / "reads.fq"
    with open(fq, "w") as out:
        for s, nm in names.items():
            lst = work / f"{s}.names"
            lst.write_text("\n".join(nm) + "\n")
            sub = subprocess.run([SAMTOOLS, "view", "-b", "-F", "0x904", "-N", str(lst),
                                  str(CL / f"{s}.HLA_entire_locus.bam"), f"chr6:{SITE - 30}-{SITE + 30}"],
                                 check=True, capture_output=True).stdout
            fqs = subprocess.run([SAMTOOLS, "fastq", "-T", TAGS, "-"], input=sub, check=True,
                                 capture_output=True).stdout.decode()
            # sample name into the read name (for per-sample counts)
            out.write("".join(f"@{s}|{ln[1:]}\n" if i % 4 == 0 else ln + "\n"
                              for i, ln in enumerate(fqs.rstrip("\n").split("\n"))))
    al_bam = OUT / "LTR13_genomic.bam"
    mm = subprocess.Popen([MINIMAP2, "-t", str(THREADS), "-a", "-x", "map-hifi", "-y", "-Y", "--MD", str(CONTIG_FA), str(fq)],
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    subprocess.run([SAMTOOLS, "sort", "-o", str(al_bam), "-"], stdin=mm.stdout, check=True)
    assert mm.wait() == 0
    subprocess.run([SAMTOOLS, "index", str(al_bam)], check=True)

    # 3. read filter and LTR13 allele per read
    info = {}
    with pysam.AlignmentFile(str(al_bam)) as b:
        for r in b.fetch(CONTIG, G0, G1):
            if r.flag & 0x904:
                continue
            covers = r.reference_start <= G0 - COVER and r.reference_end >= G1 + COVER
            qa = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
            d = set()
            if covers and G0 in qa and G1 - 1 in qa:
                d = diffs(pins, r.query_sequence[qa[G0]:qa[G1 - 1] + 1].upper())
            hit = {k: len(d & v) for k, v in SIG.items()}
            allele = ("A" if covers and not any(hit.values()) else
                      next((k for k, v in SIG.items() if hit[k] >= len(v) - 1 and not any(hit[o] for o in SIG if o != k)),
                           "other") if covers else "not_covering")
            info[r.query_name] = dict(sample=r.query_name.split("|")[0], covers=covers, allele=allele,
                                      sig_B=hit["B"], sig_C=hit["C"], other_diffs=len(d - set().union(*SIG.values())),
                                      mapq=r.mapping_quality)
    for row, H in ft_rows(al_bam):
        n = row[H["fiber"]]
        if n in info:
            at = int(row[H["total_AT_bp"]])
            info[n]["m6a_frac"] = int(row[H["total_m6a_bp"]]) / at if at else np.nan
    rd = pd.DataFrame.from_dict(info, orient="index")
    rd["m6a_ok"] = rd.m6a_frac.between(LO, HI)
    rd["kept"] = rd.allele.isin(list(ALLELES)) & rd.m6a_ok
    rd.index.name = "read"
    rd.to_csv(OUT / "reads.tsv", sep="\t", float_format="%.4g")
    print(f"re-aligned primary reads over the LTR13: {len(rd)}; covering +/-{COVER}: {int(rd.covers.sum())}")
    print("allele x sample (covering reads):")
    print(pd.crosstab(rd.loc[rd.covers, "sample"], rd.loc[rd.covers, "allele"]).to_string())
    print(f"kept after m6A/AT {LO}-{HI}:")
    print(pd.crosstab(rd.loc[rd.kept, "sample"], rd.loc[rd.kept, "allele"]).to_string())

    # 4. FIRE and TF per base, per allele
    W0, W1 = G0 - COVER, G1 + COVER
    n_ = W1 - W0
    keep = rd.allele[rd.kept].to_dict()
    cov = {a: np.zeros(n_) for a in ALLELES}
    fire = {a: np.zeros(n_) for a in ALLELES}
    fire_reads = {a: set() for a in ALLELES}
    for row, H in ft_rows(al_bam):
        name = row[H["fiber"]]
        if name not in keep:
            continue
        a = keep[name]
        s0, e0 = int(row[H["st"]]), int(row[H["en"]])
        cov[a][max(s0, W0) - W0:max(0, min(e0, W1) - W0)] += 1
        hit = np.zeros(n_, bool)                 # one count per read per base (two FIRE elements of a read can
        for s, ln in zip(ints(row[H["ref_fire_starts"]]), ints(row[H["ref_fire_lengths"]])):   # touch after liftover)
            if s >= 0 and ln > 0 and s < W1 and s + ln > W0:
                hit[max(s, W0) - W0:min(s + ln, W1) - W0] = True
                if s < G1 and s + ln > G0:
                    fire_reads[a].add(name)
        fire[a] += hit
    kb = work / "kept.bam"
    with pysam.AlignmentFile(str(al_bam)) as b, pysam.AlignmentFile(str(kb), "wb", template=b) as o:
        for r in b.fetch(CONTIG, G0, G1):
            if not r.flag & 0x904 and r.query_name in keep:
                o.write(r)
    pysam.index(str(kb))
    fh = work / "fhmm.bam"
    tfp.call(kb, fh, THREADS)
    tcov = {a: np.zeros(n_) for a in ALLELES}
    tocc = {a: np.zeros(n_) for a in ALLELES}
    n_ma = {a: 0 for a in ALLELES}
    with pysam.AlignmentFile(str(fh), check_sq=False) as fb:
        for r in fb:
            if r.flag & 0x904 or r.query_name not in keep:
                continue
            a = keep[r.query_name]
            fps = tfp.tf_footprints(r)
            if fps is None:
                continue
            n_ma[a] += 1
            # denominator = the read's reference span, as FIRE (st-en): a 1-bp read deletion must not drop the read
            # from one base's denominator while its footprint still covers it; one count per read per base
            tcov[a][max(r.reference_start, W0) - W0:max(0, min(r.reference_end, W1) - W0)] += 1
            hit = np.zeros(n_, bool)
            for s, e in fps:
                if s < W1 and e > W0:
                    hit[max(s, W0) - W0:min(e, W1) - W0] = True
            tocc[a] += hit
    with pysam.FastaFile(str(CONTIG_FA)) as f:
        base = f.fetch(CONTIG, W0, W1).upper()
    frames, summ = [], []
    for a in ALLELES:
        fs = np.divide(fire[a], cov[a], out=np.full(n_, np.nan), where=cov[a] > 0)
        ts = np.divide(tocc[a], tcov[a], out=np.full(n_, np.nan), where=tcov[a] > 0)
        frames.append(pd.DataFrame({"allele": a, "contig_pos1": np.arange(W0, W1) + 1,
                                    "plasmid_pos1": np.arange(W0, W1) - G0 + P_INS[0] + 1,
                                    "part": ["5' flank" if p < G0 else "LTR13" if p < G1 else "3' flank"
                                             for p in range(W0, W1)],
                                    "base": list(base), "coverage": cov[a].astype(int),
                                    "fire_reads": fire[a].astype(int), "fire_share": fs,
                                    "tf_coverage": tcov[a].astype(int), "tf_share": ts}))
        k = rd[rd.kept & (rd.allele == a)]
        summ.append({"allele": a, "description": ALLELES[a], "samples": k["sample"].nunique(), "reads_kept": len(k),
                     "reads_per_sample": ";".join(f"{x}:{v}" for x, v in k["sample"].value_counts().sort_index().items()),
                     "reads_fire_in_ltr13": len(fire_reads[a]),
                     "fire_plus_share": len(fire_reads[a]) / max(1, len(k)), "reads_fiberhmm_annotated": n_ma[a],
                     "ltr13_mean_fire_share": float(np.nanmean(fs[COVER:COVER + len(pins)])),
                     "ltr13_max_tf_share": float(np.nanmax(ts[COVER:COVER + len(pins)]))})
    pd.concat(frames).to_csv(OUT / "profiles.tsv", sep="\t", index=False, float_format="%.5g")
    sm = pd.DataFrame(summ)
    sm.to_csv(OUT / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_colwidth", 90):
        print(sm.to_string(index=False))
    for p in (kb, kb.with_suffix(".bam.bai"), fh):
        p.unlink(missing_ok=True)

if __name__ == "__main__":
    main()
