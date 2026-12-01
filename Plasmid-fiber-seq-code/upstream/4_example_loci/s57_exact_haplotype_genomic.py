#!/usr/bin/env python3
"""Panels d / e (layout trials; formerly c / d): genomic FIRE and TF-occupancy tracks from reads that carry the exact
plasmid haplotype sequences (user 2026-10-27: "remake the genomic plots using only reads that contain the exact
haplotype sequences").

Usage: s57_exact_haplotype_genomic.py [--m6a-window] [<key> <peak>]   (general env; run on a compute node)
  <key> <peak>: one other locus instead of the two figure panels (2026-11-23: XL9); writes profiles_<key>.tsv,
                per_sample_<key>.tsv and summary_<key>.tsv, leaving the figure's summary.tsv untouched
  --m6a-window: also apply the plasmid tracks' read filter, whole-read m6A / AT 0.02-0.3 (s12 LO / HI; from ft
                extract total_m6a_bp / total_AT_bp), so genomic and plasmid tracks use the same read-level filter
                (user 2026-10-27: comparability). Output then goes to genomic_exact_haplotype_m6a/.

Same reads, window, FIRE and TF rules as s41_genomic_wide_profiles.py, with one change to the grouping:
  "+" = reads whose sequence over the element contains the driver haplotype's insert exactly (allele driver_bg_with:
        the natural driver haplotype, driver variant included)
  "-" = reads that contain the non-driver haplotype's insert exactly (allele outgroup_bg_without)
  Everything else (other haplotypes, sequencing errors anywhere in the insert, e.g. homopolymer miscalls) is excluded
  and counted. No haplotype (HP) vote: each read is judged on its own sequence.
Read sequence tested: the query bases aligned from 15 bp before to 15 bp after the hg38 element (the insert must lie
  inside it), in hg38 orientation; the allele is reverse-complemented if it maps to the minus strand.
Outputs output/plasmid_background/examples/genomic_exact_haplotype/
  profiles_<panel>.tsv, per_sample_<panel>.tsv, summary.tsv   (columns as s41)
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tf_footprints as tfp  # noqa: E402
from s41_genomic_wide_profiles import ft_rows, ints, INS0, LEFT, RIGHT, PAD, MIN_SAMPLE_COV  # noqa: E402
from s12_example_profiles import LO, HI  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
M6A_WINDOW = "--m6a-window" in sys.argv
OUT = ROOT / ("output/plasmid_background/examples/genomic_exact_haplotype" + ("_m6a" if M6A_WINDOW else ""))
PANELS = {"c": "chr2_130366087_130366267", "d": "chr12_9266379_9266604"}   # CTCF, ETS (figure panels d, e)
_ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
if _ARGS:                                          # one extra locus (2026-11-23)
    PANELS = {_ARGS[0]: _ARGS[1]}
EDGE = 15
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def haplotype_inserts(peak: str, chrom: str, el0: int, el1: int) -> tuple[str, str, int]:
    """Driver / non-driver haplotype inserts in hg38 orientation, and the strand they map to."""
    from Bio import Align
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    al = ix[ix.peak_id == peak].set_index("role")
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as f:
        d, o = (f.fetch(al.loc[r, "contig"]).upper()[al.loc[r, "insert_start"]:al.loc[r, "insert_end"]]
                for r in ("driver_bg_with", "outgroup_bg_without"))
    aligner = Align.PairwiseAligner(); aligner.mode = "global"
    with pysam.FastaFile("/mmfs1/gscratch/stergachislab/assemblies/simple-names/hg38.fa") as f:
        ref = f.fetch(chrom, el0, el1).upper()
    strand = 1 if aligner.score(ref, o) >= aligner.score(ref, rc(o)) else -1
    return (d, o, 1) if strand == 1 else (rc(d), rc(o), -1)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    win = pd.read_csv(ROOT / "output/qc/hprc/windows_hg38.tsv", sep="\t").set_index("window_id")
    samples = sorted((ROOT / "output/qc/hprc").glob("work_PS009*/fire.bam"))
    assert len(samples) == 20
    summ = []
    for panel, peak in PANELS.items():
        w = win.loc[peak]
        chrom, el0, el1 = w.contig, int(w.el_start), int(w.el_end)
        g0, g1 = el0 - LEFT, el1 + RIGHT
        n = g1 - g0
        hap_p, hap_m, strand = haplotype_inserts(peak, chrom, el0, el1)
        print(f"{panel} {peak}: {chrom}:{el0 + 1:,}-{el1:,} strand {strand}; + insert {len(hap_p)} bp, - insert {len(hap_m)} bp")
        cov = {g: np.zeros((len(samples), n)) for g in "+-"}
        fire = {g: np.zeros((len(samples), n)) for g in "+-"}
        tcov = {g: np.zeros((len(samples), n)) for g in "+-"}
        tocc = {g: np.zeros((len(samples), n)) for g in "+-"}
        excl, per, n_ma, n_m6a_out, n_out0 = 0, [], 0, 0, 0
        for si, bam in enumerate(samples):
            tmp = OUT / f"tmp_{panel}_{bam.parent.name}.bam"
            group = {}
            with pysam.AlignmentFile(str(bam)) as f, pysam.AlignmentFile(str(tmp), "wb", template=f) as dst:
                for rec in f.fetch(chrom, el0 - PAD, el1 + PAD):
                    if rec.flag & 0x904 or rec.reference_start > el0 - PAD or rec.reference_end < el1 + PAD:
                        continue
                    q = [qp for qp, rp in rec.get_aligned_pairs(matches_only=True) if el0 - EDGE <= rp < el1 + EDGE]
                    sq = rec.query_sequence[q[0]:q[-1] + 1].upper() if q else ""
                    g = "+" if hap_p in sq else "-" if hap_m in sq else None
                    if g is None:
                        excl += 1
                        continue
                    group[rec.query_name] = g
                    dst.write(rec)
            k = {"+": [0, 0], "-": [0, 0]}
            seen = 0
            for r, H in ft_rows(tmp):
                seen += 1
                if M6A_WINDOW:
                    at = int(r[H["total_AT_bp"]])
                    if not (at and LO <= int(r[H["total_m6a_bp"]]) / at <= HI):
                        group.pop(r[H["fiber"]]); n_m6a_out += 1
                        continue
                g = group[r[H["fiber"]]]
                rs, re_ = int(r[H["st"]]), int(r[H["en"]])
                cov[g][si, max(rs - g0, 0):max(min(re_ - g0, n), 0)] += 1
                iv = [(s, s + l) for s, l in zip(ints(r[H["ref_fire_starts"]]), ints(r[H["ref_fire_lengths"]]))
                      if s >= 0 and l > 0]
                for s, e in iv:
                    fire[g][si, max(s - g0, 0):max(min(e - g0, n), 0)] += 1
                k[g][0] += 1
                k[g][1] += any(s < el1 and e > el0 for s, e in iv)
            assert seen == len(group) + (n_m6a_out - n_out0)
            n_out0 = n_m6a_out
            if group:
                fh = OUT / f"tmp_{panel}_{bam.parent.name}.fhmm.bam"
                tfp.call(tmp, fh)
                with pysam.AlignmentFile(str(fh), check_sq=False) as fb:
                    for rec in fb:
                        if rec.flag & 0x904:
                            continue
                        if rec.query_name not in group:          # dropped by the m6A window
                            continue
                        fps = tfp.tf_footprints(rec)
                        if fps is None:
                            continue
                        n_ma += 1
                        g = group[rec.query_name]
                        tcov[g][si, max(rec.reference_start - g0, 0):max(min(rec.reference_end - g0, n), 0)] += 1
                        for s, e in fps:
                            tocc[g][si, max(s - g0, 0):max(min(e - g0, n), 0)] += 1
                fh.unlink()
            tmp.unlink()
            for g in "+-":
                per.append(dict(sample=bam.parent.name.removeprefix("work_"), group=g, reads=k[g][0], fire_plus=k[g][1]))
        per = pd.DataFrame(per)
        per.to_csv(OUT / f"per_sample_{panel}.tsv", sep="\t", index=False)
        pos = np.arange(g0, g1)
        prof = pd.DataFrame({"hg38_chrom": chrom, "hg38_pos1": pos + 1, "plasmid_equiv_pos1": pos - g0 + (INS0 - LEFT) + 1,
                             "in_element": (pos >= el0) & (pos < el1)})
        for g in "+-":
            reads, fpos = int(per[per.group == g].reads.sum()), int(per[per.group == g].fire_plus.sum())
            c_, f_ = cov[g].sum(0), fire[g].sum(0)
            share = np.divide(f_, c_, out=np.full(n, np.nan), where=c_ > 0)
            ok = cov[g] >= MIN_SAMPLE_COV
            ps = np.divide(fire[g], cov[g], out=np.full_like(cov[g], np.nan), where=ok)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                psm = np.nanmean(ps, axis=0)
            tag = "plus" if g == "+" else "minus"
            prof[f"{tag}_coverage"], prof[f"{tag}_fire_reads"], prof[f"{tag}_fire_share"] = c_.astype(int), f_.astype(int), share
            prof[f"{tag}_sample_mean_share"], prof[f"{tag}_n_samples"] = psm, ok.sum(0)
            tc_, to_ = tcov[g].sum(0), tocc[g].sum(0)
            prof[f"{tag}_tf_coverage"] = tc_.astype(int)
            prof[f"{tag}_tf_share"] = np.divide(to_, tc_, out=np.full(n, np.nan), where=tc_ > 0)
            ins = slice(el0 - g0, el1 - g0)
            summ.append(dict(panel=panel, peak=peak, group=g, reads=reads,
                             samples=int((per[per.group == g].reads > 0).sum()), fire_plus_reads=fpos,
                             fire_plus_share=fpos / reads if reads else np.nan,
                             max_share=float(np.nanmax(share)) if reads else np.nan,
                             element_mean_share=float(np.nanmean(share[ins])) if reads else np.nan,
                             max_tf_share_element=float(np.nanmax(prof[f"{tag}_tf_share"].values[ins])) if reads else np.nan,
                             excluded_reads=excl, outside_m6a_window=n_m6a_out))
        prof.to_csv(OUT / f"profiles_{panel}.tsv", sep="\t", index=False, float_format="%.5g")
        print(f"{panel}: excluded {excl} reads (neither exact haplotype); TF footprints from {n_ma} reads")
    sm = pd.DataFrame(summ)
    sm.to_csv(OUT / ("summary.tsv" if not _ARGS else f"summary_{_ARGS[0]}.tsv"), sep="\t", index=False,
              float_format="%.4g")
    print(sm.T.to_string())


if __name__ == "__main__":
    main()
