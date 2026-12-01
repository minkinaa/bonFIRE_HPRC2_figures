#!/usr/bin/env python3
"""Panels c/d: genomic (HPRC) FIRE profiles over the same bp window as the plasmid tracks (user 2026-10-14).

Usage: s41_genomic_wide_profiles.py                      panels c and d (general env: pysam 0.22.0; ft 0.13.0)
       s41_genomic_wide_profiles.py <key> <peak> <label>  one extra locus (e.g. a panel d option; needs s12 run for
                                                          <label>); writes profiles_<key>.tsv, summary_<key>.tsv

Window: the plasmid track window of s16, 1,000 bp either side of the insert (user 2026-10-14: luciferase / AmpR
  dropped from the map, insert centred; was luciferase 3' end -> AmpR end), placed on hg38 with the insert on its hg38
  element (insert = element, no gaps; asserted in s16). Both panel loci lie on the hg38 plus strand.
Indel / complex drivers (no s12 summary): reads are grouped by the dbw / dbo sequence around the variant (+/- 8 bp), and
  phased reads take their haplotype's majority call (HP tag, >= 4 called reads), which outvotes homopolymer miscalls.
Reads (s12 rule, unchanged): the 20 HPRC hg38 slices (output/qc/hprc/work_PS009*/fire.bam), primary reads spanning the
  element +/- 100 bp, split by the base at the driver SNV: "+" = the dbw base, "-" = the dbo base; other base or a
  deletion is excluded and counted. The counts are asserted equal to s12's summary.tsv.
Per-base FIRE share (primary, user-approved 2026-10-14): reads of the group with a FIRE element over the base / reads of
  the group covering the base (read start-end from `ft extract`), pooled over samples, as s12 and the plasmid tracks.
Sensitivity (user-approved): per-sample-mean share = mean over samples of each sample's share at the base, using
  samples with >= 5 reads of the group covering that base (fixed before plotting).
FIRE+ reads (locus readout, as s12): >= 1 FIRE element overlapping the element by >= 1 bp; asserted equal to s12.
TF occupancy (2026-10-18): FiberHMM on the same grouped reads (tf_footprints.py); per base, share of reads with a 20-60 bp
  footprint over it (columns <group>_tf_share, <group>_tf_coverage).
Outputs output/plasmid_background/examples/genomic_wide/
  profiles_<panel>.tsv   per base: hg38 position, plasmid-equivalent coordinate, pooled coverage / FIRE reads / share,
                         per-sample-mean share and the number of samples behind it
  per_sample_<panel>.tsv per sample and group: reads, FIRE+ reads
  summary.tsv            per panel and group: reads, samples, FIRE+ reads, coverage range, max share, pooled vs
                         per-sample-mean difference
"""
from __future__ import annotations

import subprocess
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

import tf_footprints as tfp

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/plasmid_background/examples/genomic_wide"
FT = "/mmfs1/gscratch/stergachislab/bin/fibertools-rs/ft-wrapper.sh"
PANELS = {"c": ("chr14_14411744_14411922", "c_CTCF_chr14"), "d": ("chr12_9266379_9266604", "d_ETS")}
INS0, FLANK_BP = 3617, 1000                            # insert slot (backbone_features.tsv); context each side, as s16
LEFT = RIGHT = FLANK_BP
PAD, MIN_SAMPLE_COV = 100, 5


def ints(v: str) -> list[int]:
    return [int(x) for x in v.split(",") if x not in ("", ".")]


def ft_rows(bam: Path):
    p = subprocess.Popen([FT, "extract", "--all", "-", str(bam)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                         text=True)
    H = {k: i for i, k in enumerate(p.stdout.readline().rstrip("\n").split("\t"))}
    for line in p.stdout:
        yield line.rstrip("\n").split("\t"), H
    assert p.wait() == 0


def driver_windows_hg38(peak: str, chrom: str, el0: int, el1: int, win: int = 8) -> tuple[str, str, int]:
    """dbw / dbo sequence around their difference (+/- win), in hg38 orientation (insert placed by global alignment)."""
    from Bio import Align
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    al = ix[ix.peak_id == peak].set_index("role")
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as f:
        a, b = (f.fetch(al.loc[r, "contig"]).upper()[al.loc[r, "insert_start"]:al.loc[r, "insert_end"]]
                for r in ("driver_bg_with", "driver_bg_without"))
    i = 0
    while a[i] == b[i]:
        i += 1
    j = 0
    while a[-1 - j] == b[-1 - j] and j < min(len(a), len(b)) - i:
        j += 1
    wp, wm = a[max(0, i - win):len(a) - j + win], b[max(0, i - win):len(b) - j + win]
    aligner = Align.PairwiseAligner(); aligner.mode = "global"; aligner.end_gap_score = 0
    with pysam.FastaFile("/mmfs1/gscratch/stergachislab/assemblies/simple-names/hg38.fa") as f:
        ref = f.fetch(chrom, el0, el1).upper()
    comp = str.maketrans("ACGTN", "TGCAN")
    rc_ = lambda s: s.translate(comp)[::-1]
    strand = 1 if aligner.score(ref, a) >= aligner.score(ref, rc_(a)) else -1
    return (wp, wm, 1) if strand == 1 else (rc_(wp), rc_(wm), -1)


def main(panels: dict = PANELS, summary_name: str = "summary.tsv") -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    win = pd.read_csv(ROOT / "output/qc/hprc/windows_hg38.tsv", sep="\t").set_index("window_id")
    bbf = pd.read_csv(ROOT / "output/plasmid_background/backbone_features.tsv", sep="\t").set_index("label")
    samples = sorted((ROOT / "output/qc/hprc").glob("work_PS009*/fire.bam"))
    assert len(samples) == 20
    summ = []
    for panel, (peak, label) in panels.items():
        w = win.loc[peak]
        el0, el1 = int(w.el_start), int(w.el_end)
        L = el1 - el0
        g0, g1 = el0 - LEFT, el1 + RIGHT
        assert w.win_start <= g0 and g1 <= w.win_end
        sfile = ROOT / "output/plasmid_background/examples" / label / "summary.tsv"
        snv_mode = sfile.exists()                     # s12 summary: SNV driver; otherwise (indel / complex) sequence windows
        if snv_mode:
            s12 = pd.read_csv(sfile, sep="\t").set_index("track")
            s0 = s12.iloc[0]
            assert s0.hg38_strand == 1
            chrom, snv1 = s0.hg38_snv_1based.split(":")
            snv = int(snv1) - 1
            assert el0 + int(s0.snv_insert_pos0) == snv
        else:                                         # as s49: + = reads carrying the dbw sequence around the variant
            chrom = w.contig
            wp, wm, strand_ = driver_windows_hg38(peak, chrom, el0, el1)
            print(f"{panel}: indel / complex driver; windows (hg38 orientation) + {wp} / - {wm}")
        n = g1 - g0
        cov = {g: np.zeros((len(samples), n)) for g in "+-"}
        fire = {g: np.zeros((len(samples), n)) for g in "+-"}
        tcov = {g: np.zeros((len(samples), n)) for g in "+-"}     # TF occupancy (2026-10-18): FiberHMM on the same reads
        tocc = {g: np.zeros((len(samples), n)) for g in "+-"}
        n_ma = 0
        excl = {"other_base": 0, "deletion": 0}
        per = []
        for si, bam in enumerate(samples):
            tmp = OUT / f"tmp_{panel}_{bam.parent.name}.bam"
            group = {}
            hp_call = {}
            if not snv_mode:                          # indel / complex: a read inherits its haplotype's majority call
                calls = {}                            # (HP tag; homopolymer miscalls in single reads are outvoted)
                with pysam.AlignmentFile(str(bam)) as f:
                    for rec in f.fetch(chrom, el0 - PAD, el1 + PAD):
                        if rec.flag & 0x904 or rec.reference_start > el0 - PAD or rec.reference_end < el1 + PAD \
                                or not rec.has_tag("HP"):
                            continue
                        q = [qp for qp, rp in rec.get_aligned_pairs(matches_only=True) if el0 <= rp < el1]
                        sq_ = rec.query_sequence[q[0]:q[-1] + 1].upper() if q else ""
                        c_ = "+" if wp in sq_ else "-" if wm in sq_ else None
                        if c_:
                            calls.setdefault(rec.get_tag("HP"), []).append(c_)
                hp_call = {hp: max("+-", key=v.count) for hp, v in calls.items() if len(v) >= 4}
            with pysam.AlignmentFile(str(bam)) as f, pysam.AlignmentFile(str(tmp), "wb", template=f) as dst:
                for rec in f.fetch(chrom, el0 - PAD, el1 + PAD):
                    if rec.flag & 0x904 or rec.reference_start > el0 - PAD or rec.reference_end < el1 + PAD:
                        continue
                    if snv_mode:
                        base = None
                        for qp, rp in rec.get_aligned_pairs():
                            if rp == snv:
                                base = "del" if qp is None else rec.query_sequence[qp]
                                break
                        g = "+" if base == s0.plus_base else "-" if base == s0.minus_base else None
                    else:
                        q = [qp for qp, rp in rec.get_aligned_pairs(matches_only=True) if el0 <= rp < el1]
                        sq_ = rec.query_sequence[q[0]:q[-1] + 1].upper() if q else ""
                        base = "other"
                        g = "+" if wp in sq_ else "-" if wm in sq_ else None
                        if rec.has_tag("HP") and rec.get_tag("HP") in hp_call:
                            g = hp_call[rec.get_tag("HP")]
                    if g is None:
                        excl["deletion" if base == "del" else "other_base"] += 1
                        continue
                    group[rec.query_name] = g
                    dst.write(rec)
            k = {"+": [0, 0], "-": [0, 0]}
            seen = 0
            for r, H in ft_rows(tmp):
                seen += 1
                g = group[r[H["fiber"]]]
                rs, re_ = int(r[H["st"]]), int(r[H["en"]])
                cov[g][si, max(rs - g0, 0):max(min(re_ - g0, n), 0)] += 1
                iv = [(s, s + l) for s, l in zip(ints(r[H["ref_fire_starts"]]), ints(r[H["ref_fire_lengths"]]))
                      if s >= 0 and l > 0]
                for s, e in iv:
                    fire[g][si, max(s - g0, 0):max(min(e - g0, n), 0)] += 1
                k[g][0] += 1
                k[g][1] += any(s < el1 and e > el0 for s, e in iv)
            fh = OUT / f"tmp_{panel}_{bam.parent.name}.fhmm.bam"
            tfp.call(tmp, fh)
            n_fh = 0
            with pysam.AlignmentFile(str(fh), check_sq=False) as fb:
                for rec in fb:
                    if rec.flag & 0x904:
                        continue
                    n_fh += 1
                    fps = tfp.tf_footprints(rec)
                    if fps is None:                          # FiberHMM skipped the read: out of both counts
                        continue
                    n_ma += 1
                    g = group[rec.query_name]
                    tcov[g][si, max(rec.reference_start - g0, 0):max(min(rec.reference_end - g0, n), 0)] += 1
                    for s, e in fps:
                        tocc[g][si, max(s - g0, 0):max(min(e - g0, n), 0)] += 1
            assert n_fh == len(group), (panel, bam, n_fh, len(group))
            fh.unlink()
            tmp.unlink()
            assert seen == len(group)
            for g in "+-":
                per.append(dict(sample=bam.parent.name.removeprefix("work_"), group=g, reads=k[g][0], fire_plus=k[g][1]))
        per = pd.DataFrame(per)
        per.to_csv(OUT / f"per_sample_{panel}.tsv", sep="\t", index=False)
        pos = np.arange(g0, g1)
        prof = pd.DataFrame({"hg38_chrom": chrom, "hg38_pos1": pos + 1, "plasmid_equiv_pos1": pos - g0 + (INS0 - LEFT) + 1,
                             "in_element": (pos >= el0) & (pos < el1)})
        for g in "+-":
            reads, fpos = int(per[per.group == g].reads.sum()), int(per[per.group == g].fire_plus.sum())
            if snv_mode:
                assert reads == s12.loc[f"genomic_{g}", "reads"] and fpos == s12.loc[f"genomic_{g}", "fire_pos"], (panel, g)
            c_, f_ = cov[g].sum(0), fire[g].sum(0)
            share = np.divide(f_, c_, out=np.full(n, np.nan), where=c_ > 0)
            ok = cov[g] >= MIN_SAMPLE_COV
            ps = np.divide(fire[g], cov[g], out=np.full_like(cov[g], np.nan), where=ok)
            nsamp = ok.sum(0)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)     # columns with no sample at >= 5 reads -> NaN
                psm = np.nanmean(ps, axis=0)
            tag = "plus" if g == "+" else "minus"
            prof[f"{tag}_coverage"], prof[f"{tag}_fire_reads"], prof[f"{tag}_fire_share"] = c_.astype(int), f_.astype(int), share
            prof[f"{tag}_sample_mean_share"], prof[f"{tag}_n_samples"] = psm, nsamp
            tc_, to_ = tcov[g].sum(0), tocc[g].sum(0)
            prof[f"{tag}_tf_coverage"] = tc_.astype(int)
            prof[f"{tag}_tf_share"] = np.divide(to_, tc_, out=np.full(n, np.nan), where=tc_ > 0)
            # s12 cross-check: the per-base share over the element must equal s12's genomic profile there
            if snv_mode:
                old = pd.read_csv(ROOT / "output/plasmid_background/examples" / label / "profiles.tsv", sep="\t")
                old = old[(old.track == f"genomic_{g}") & (old.x >= 0) & (old.x < L)].sort_values("x")
                new = share[el0 - g0: el1 - g0]
                assert np.allclose(old.fire_share.values, new, atol=1e-4, equal_nan=True), (panel, g)
                assert np.allclose(old.coverage.values, c_[el0 - g0: el1 - g0]), (panel, g)
            d = np.abs(share - psm)
            ins = slice(el0 - g0, el1 - g0)
            summ.append(dict(panel=panel, peak=peak, group=g, reads=reads,
                             samples=int((per[per.group == g].reads > 0).sum()), fire_plus_reads=fpos,
                             fire_plus_share=fpos / reads, cov_min=int(c_.min()), cov_max=int(c_.max()),
                             cov_window_ends=f"{int(c_[0])} / {int(c_[-1])}", max_share=float(np.nanmax(share)),
                             max_share_hg38_pos1=int(pos[np.nanargmax(share)] + 1),
                             element_mean_share=float(np.nanmean(share[ins])),
                             element_mean_sample_mean=float(np.nanmean(psm[ins])),
                             max_abs_pooled_vs_sample_mean=float(np.nanmax(d)),
                             median_abs_pooled_vs_sample_mean=float(np.nanmedian(d)),
                             min_samples_behind_sample_mean=int(nsamp.min()),
                             excluded_other_base=excl["other_base"], excluded_deletion=excl["deletion"]))
        prof.to_csv(OUT / f"profiles_{panel}.tsv", sep="\t", index=False, float_format="%.5g")
        print(f"{panel} {peak}: {chrom}:{g0 + 1:,}-{g1:,} ({n:,} bp); excluded {excl}; TF footprints from {n_ma} reads")
    sm = pd.DataFrame(summ)
    sm.to_csv(OUT / summary_name, sep="\t", index=False, float_format="%.4g")
    print(sm.T.to_string())


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 4:
        main({sys.argv[1]: (sys.argv[2], sys.argv[3])}, f"summary_{sys.argv[1]}.tsv")
    else:
        main()
