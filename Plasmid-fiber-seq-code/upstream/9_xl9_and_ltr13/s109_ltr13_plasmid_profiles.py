#!/usr/bin/env python3
"""LTR13 (HERV) plasmid: per-base FIRE and TF-footprint share of reads, the inputs of a panel d/e style plot (user
2026-11-23: "for the LTR13 element, just plot the -SV40 plasmid data to match the look of panels d and e").

Data: PS01779 (EMSA_V2 20-construct library, PacBio Revio, m6A by ft predict-m6a 0.8.0), aligned and length-filtered by
the ONT_vs_PacBio_plasmid_FS pipeline (pbmm2 CCS preset to HPRC_all_plasmids_corrected.fa). Construct HERV = pGL4.11c
with the 1,004 bp LTR13 insert at 3180-4183 (1-based; GenBank feature complement(3180..4183)); no SV40 enhancer. Single
allele: no partner construct differs from it at a variant. Not placed in the genome: best hg38 / CHM13 match ~91%
identity, several LTR13 copies about equally close (checked 2026-11-23), so there are no genomic tracks.

Read filter = the main library's core filter, rebuilt from its definitions because PS01779 has no read ledger:
  structure   primary alignment covering the insert +/- 100 bp (= full_intact + full_defect + partial_insert of
              scripts/realign/assign.py), no supplementary alignment, read <= 1.5x the contig (not a multimer)
  m6A / AT    0.02-0.3; m6A = calls with ML >= 125 on A+a / T-a, AT = A + T bases in the read (scripts/lib/fiberseq.py)
Calls, as the main library (output/realign/plasmid.alleles.fire.bam header): ft 0.13.0 add-nucleosomes then ft fire;
  FiberHMM as tf_footprints.py (hia5, pacbio, linear, min-mapq 0); TF footprint = 20-60 bp.
Profiles as s13: FIRE share = reads with a FIRE element over the base / reads whose aligned blocks cover it; TF share =
  reads with a 20-60 bp footprint over the base / reads FiberHMM annotated that cover it.
Backbone reference: tile L08 (luciferase, main-library contig 2081-2273), placed in the HERV contig by exact sequence.

Outputs output/locus_views/LTR13/{plasmid_profiles.tsv.gz, read_filter.tsv, summary.tsv, HERV.fire.bam(.bai)}
Usage: s109_ltr13_plasmid_profiles.py            (general env; 4 threads)
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts/lib"), str(ROOT / "scripts/plasmid_background")]
from fiberseq import n_at, n_m6a                                  # noqa: E402
from s12_example_profiles import L08, LO, HI, fire_intervals, ft_rows  # noqa: E402
import tf_footprints as tfp                                       # noqa: E402

PS = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/ONT_vs_PacBio_plasmid_FS")
SRC_BAM = PS / "results/work/filtered/HPRC_pacbio.bam"
REF = PS / "results/work/references/HPRC_all_plasmids_corrected.fa"
MAIN_REF = ROOT / "output/realign/refs/alleles.fa"
FT = "/mmfs1/gscratch/stergachislab/bin/fibertools-rs/ft-wrapper.sh"   # loads libtorch (as s12)
CONTIG, INS = "HERV", (3179, 4183)        # 0-based half-open insert
COVER, THREADS = 100, 4
OUT = ROOT / "output/locus_views/LTR13"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    work = OUT / "work"
    work.mkdir(exist_ok=True)
    with pysam.FastaFile(str(REF)) as fa:
        seq = fa.fetch(CONTIG).upper()
    Lc = len(seq)
    # L08 placed by exact sequence (main-library contig, NotI rotation, insert slot at 3617 -> L08 is left of it)
    with pysam.FastaFile(str(MAIN_REF)) as fa:
        l08 = fa.fetch(fa.references[0]).upper()[L08[0]:L08[1]]
    hits = [i for i in range(Lc - len(l08) + 1) if seq.startswith(l08, i)]
    assert len(hits) == 1, hits
    l08_herv = (hits[0], hits[0] + len(l08))

    rows, kept = [], work / "filtered.bam"
    with pysam.AlignmentFile(str(SRC_BAM)) as src, pysam.AlignmentFile(str(kept), "wb", template=src) as dst:
        for rec in src.fetch(CONTIG):
            if rec.flag & 0x904:
                continue
            rl = rec.infer_read_length()
            covers = rec.reference_start <= INS[0] - COVER and rec.reference_end >= INS[1] + COVER
            multimer = rec.has_tag("SA") or rl > 1.5 * Lc
            n_hi = n_m6a(rec)[1]
            at = n_at(rec)
            f = n_hi / at if at else np.nan
            keep = covers and not multimer and LO <= f <= HI
            rows.append((rec.query_name, rl, rec.reference_start, rec.reference_end, covers, multimer, at, n_hi, f, keep))
            if keep:
                dst.write(rec)
    rf = pd.DataFrame(rows, columns=["read_name", "read_len", "ref_start", "ref_end", "covers_insert", "multimer",
                                     "n_at", "n_m6a", "m6a_frac", "kept"])
    rf.to_csv(OUT / "read_filter.tsv", sep="\t", index=False, float_format="%.5g")
    n_kept = int(rf.kept.sum())
    print(f"HERV primary reads {len(rf):,}; cover insert +/-{COVER} {int(rf.covers_insert.sum()):,}; "
          f"not multimer {int((rf.covers_insert & ~rf.multimer).sum()):,}; m6A/AT {LO}-{HI}: {n_kept:,}")
    print("m6A/AT among insert-covering reads: quantiles",
          rf[rf.covers_insert].m6a_frac.quantile([0.05, 0.25, 0.5, 0.75, 0.95]).round(3).tolist())

    nuc, fire_bam = work / "nuc.bam", OUT / "HERV.fire.bam"
    subprocess.run([FT, "add-nucleosomes", "-t", str(THREADS), str(kept), str(nuc)], check=True)
    subprocess.run([FT, "fire", "-t", str(THREADS), str(nuc), str(work / "fire_unsorted.bam")], check=True)
    pysam.sort("-o", str(fire_bam), str(work / "fire_unsorted.bam"))
    pysam.index(str(fire_bam))

    cov, fire = np.zeros(Lc), np.zeros(Lc)
    with pysam.AlignmentFile(str(fire_bam)) as b:
        n_b = 0
        for rec in b:
            n_b += 1
            for s, e in rec.get_blocks():
                cov[s:e] += 1
    assert n_b == n_kept, (n_b, n_kept)
    n_fire_pos = 0
    for r, H in ft_rows(fire_bam):
        iv = fire_intervals(r, H)
        for s, e in iv:
            fire[s:min(e, Lc)] += 1
        n_fire_pos += any(s < INS[1] and e > INS[0] for s, e in iv)

    fh = work / "fhmm.bam"
    tfp.call(fire_bam, fh, THREADS)
    tcov, tocc, n_fh, n_ma, n_whole = np.zeros(Lc), np.zeros(Lc), 0, 0, 0
    with pysam.AlignmentFile(str(fh), check_sq=False) as fb:
        for rec in fb:
            if rec.flag & 0x904:
                continue
            n_fh += 1
            fps = tfp.tf_footprints(rec)
            if fps is None:
                continue
            n_ma += 1
            ma = rec.get_tag("MA").split(";")
            if any(p.startswith("nuc") and len(p.split(":")[1].split(",")) == 1
                   and int(p.split(":")[1].split("-")[-1] or 0) > 0.9 * rec.query_length for p in ma[1:]):
                n_whole += 1                                   # one footprint over > 90% of the read
            for s, e in rec.get_blocks():
                tcov[s:e] += 1
            for s, e in fps:
                tocc[s:min(e, Lc)] += 1
    assert n_fh == n_kept, (n_fh, n_kept)
    fs = np.divide(fire, cov, out=np.full(Lc, np.nan), where=cov > 0)
    ts = np.divide(tocc, tcov, out=np.full(Lc, np.nan), where=tcov > 0)
    pd.DataFrame({"allele": "HERV", "pos1": np.arange(1, Lc + 1), "base": list(seq), "coverage": cov.astype(int),
                  "fire_share": fs, "tf_coverage": tcov.astype(int), "tf_share": ts}) \
        .to_csv(OUT / "plasmid_profiles.tsv.gz", sep="\t", index=False, float_format="%.5g")
    bb = float(np.nanmean(fs[l08_herv[0]:l08_herv[1]]))
    summ = {"contig": CONTIG, "contig_len": Lc, "insert_start0": INS[0], "insert_end0": INS[1],
            "l08_start0": l08_herv[0], "l08_end0": l08_herv[1], "reads_primary": len(rf),
            "reads_cover_insert": int(rf.covers_insert.sum()), "reads_kept": n_kept, "reads_fire_in_insert": n_fire_pos,
            "fire_plus_share": n_fire_pos / n_kept, "backbone_L08_fire_share": bb, "reads_fiberhmm_annotated": n_ma,
            "reads_single_whole_footprint": n_whole, "insert_max_fire_share": float(np.nanmax(fs[INS[0]:INS[1]])),
            "insert_max_tf_share": float(np.nanmax(ts[INS[0]:INS[1]]))}
    pd.Series(summ).to_csv(OUT / "summary.tsv", sep="\t", header=False)
    for k, v in summ.items():
        print(f"  {k}: {v:.4g}" if isinstance(v, float) else f"  {k}: {v}")
    for p in (kept, nuc, work / "fire_unsorted.bam", fh):
        p.unlink()


if __name__ == "__main__":
    main()
