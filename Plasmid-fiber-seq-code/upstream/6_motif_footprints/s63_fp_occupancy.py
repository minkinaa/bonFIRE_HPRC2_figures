#!/usr/bin/env python3
"""Motif x footprint analysis, step 4: TF-footprint occupancy over each motif site, per allele; allele contrast.

EXPLORATORY (rules fixed before any footprint number was computed; see s62 and ANALYSIS_LOG.md).
Reads: s61 FiberHMM output (reads.informative.fp.bam; frozen read filter). Reads without an MA tag are dropped (counted).
A read is scored at a site only if its alignment spans the whole site.
Per read x site state (footprints from the MA tag, placed on the reference as tf_footprints.py):
  TF   = >= 1 footprint 20-60 bp (tf+ track or short nuc+ piece) overlapping the site by >= 1 bp
  NUC  = not TF, and a footprint > 60 bp overlaps the site (nucleosome-sized / other)
  ACC  = not TF / NUC, and an MSP overlaps the site (accessible, no footprint)
  OTH  = anything else (short < 20 bp footprints only, or unannotated)
Occupancy (primary) = TF / all spanning reads (= the panel c/d TF-occupancy definition).
Conditional occupancy (secondary) = TF / (TF + ACC): TF binding among reads where the site is not nucleosome-covered.
Variant sensitivity: TF footprint must overlap the driver-differing base(s) inside the site.
Contrast: with-driver vs without-driver allele of the s62 pair; two-sided Fisher exact on TF vs not; dOcc = with -
without. BH per (db, tier, group) family (primary family: HOCOMOCO primary, group 'sig' = the FIRE-significant
informative peaks).
Insert-flank control: a window of the same width inside the same insert, at the insert end farther from the site
(gap to the site recorded as flk_gap); separates a motif-local change from a change across the whole element.
Negative control: a window of the same width centred on backbone tile L08 (luciferase, 2081-2273) on the same reads.
Outputs output/plasmid_background/motif_footprint<motif_db.TAG>/{site_occupancy.tsv, read_drop.tsv} (sites read from the
same folder; the FiberHMM BAMs stay in output/plasmid_background/motif_footprint/, motif_db.FP_INPUT)
Usage: s63_fp_occupancy.py [--sites motif_sites.tsv] [--out site_occupancy.tsv] [fp_bam ...]
       (default BAMs: reads.informative.fp.bam and reads.not_informative.fp.bam; --sites / --out added 2026-11-11 for
       the s62 --ctcf-priority table: --sites motif_sites_ctcf.tsv --out site_occupancy_ctcf.tsv)
"""
import os
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy import stats

import motif_db as mdb

ROOT = Path(__file__).resolve().parents[2]
OUT = mdb.MOTIF_FOOTPRINT             # v12 original: output/plasmid_background/motif_footprint
TF_MIN, TF_MAX = 20, 60
L08_MID = (2081 + 2273) // 2


def read_features(rec):
    """Reference intervals of footprints (with length) and MSPs; None if no MA tag."""
    if not rec.has_tag("MA"):
        return None
    q2r = np.full(rec.query_length, -1, dtype=np.int64)
    for qp, rp in rec.get_aligned_pairs(matches_only=True):
        q2r[qp] = rp
    fps, msps = [], []
    for part in rec.get_tag("MA").split(";")[1:]:
        kind, vals = part.split(":", 1)
        for x in vals.split(","):
            if not x:
                continue
            s, length = map(int, x.split("-"))
            r_ = q2r[s - 1:s - 1 + length]
            r_ = r_[r_ >= 0]
            if not len(r_):
                continue
            iv = (int(r_.min()), int(r_.max()) + 1)
            (msps if kind.startswith("msp") else fps).append((iv[0], iv[1], length))
    return fps, msps


def state(fps, msps, s, e):
    ov = lambda a, b: a < e and b > s
    if any(TF_MIN <= L <= TF_MAX and ov(a, b) for a, b, L in fps):
        return "TF"
    if any(L > TF_MAX and ov(a, b) for a, b, L in fps):
        return "NUC"
    if any(ov(a, b) for a, b, _ in msps):
        return "ACC"
    return "OTH"


KEYS = ["n", "TF", "NUC", "ACC", "OTH", "TFvar", "ctl_n", "ctl_TF", "flk_n", "flk_TF", "flk_gap"]
BAM_PATH, JOBS = None, None


def count_contig(ct):
    js = JOBS[ct]
    cnt = {(i, role): dict.fromkeys(KEYS, 0) for i, role, *_ in js}
    js = js
    n_reads = n_noma = 0
    if ct not in BAM_PATH:
        return cnt, (ct, 0, 0)
    with pysam.AlignmentFile(BAM_PATH[ct]) as f:
        for rec in f.fetch(ct):
            if rec.flag & 0x904:
                continue
            n_reads += 1
            feat = read_features(rec)
            if feat is None:
                n_noma += 1
                continue
            fps, msps = feat
            rs, re_ = rec.reference_start, rec.reference_end
            for i, role, s, e, vs, ve, cs, ce, fs, fe in js:
                c = cnt[(i, role)]
                if rs <= fs and re_ >= fe:
                    c["flk_n"] += 1
                    c["flk_TF"] += state(fps, msps, fs, fe) == "TF"
                if rs <= s and re_ >= e:
                    st = state(fps, msps, s, e)
                    c["n"] += 1
                    c[st] += 1
                    c["TFvar"] += any(TF_MIN <= L <= TF_MAX and a < ve and b > vs for a, b, L in fps)
                if rs <= cs and re_ >= ce:
                    c["ctl_n"] += 1
                    c["ctl_TF"] += state(fps, msps, cs, ce) == "TF"
    return cnt, (ct, n_reads, n_noma)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def main() -> int:
    argv, opt = sys.argv[1:], {"--sites": "motif_sites.tsv", "--out": "site_occupancy.tsv"}
    for k in list(opt):
        if k in argv:
            i = argv.index(k)
            opt[k] = argv[i + 1]
            del argv[i:i + 2]
    bams = [Path(x) for x in argv] or [mdb.FP_INPUT / f"reads.{g}.fp.bam" for g in ("informative", "not_informative")]
    bam = {}
    for b in bams:   # contig -> the BAM holding its reads (each contig's reads are in exactly one BAM)
        with pysam.AlignmentFile(b) as f:
            for ct, n in zip(f.references, [x.mapped for x in f.get_index_statistics()]):
                if n:
                    assert ct not in bam, ct
                    bam[ct] = b
    sites = pd.read_csv(OUT / opt["--sites"], sep="\t")
    # per contig: list of (row index, role, start, end, var_start, var_end)
    ins = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").set_index("contig")
    jobs: dict[str, list] = {}
    gaps = {}
    for i, r in sites.iterrows():
        for role in ("with", "without"):
            ct = r[f"contig_{role}"]
            s0, e0 = r[f"site_start_{role}"], r[f"site_end_{role}"]
            w = e0 - s0
            a, b = ins.at[ct, "insert_start"], ins.at[ct, "insert_end"]
            # insert-flank control: same width, at the insert end farther from the site
            fs, fe = (a, a + w) if s0 - a >= b - e0 else (b - w, b)
            gaps[(i, role)] = max(fs - e0, s0 - fe)
            jobs.setdefault(ct, []).append((i, role, s0, e0, r[f"var_start_{role}"], r[f"var_end_{role}"],
                                            L08_MID - w // 2, L08_MID - w // 2 + w, fs, fe))
    global BAM_PATH, JOBS
    BAM_PATH, JOBS = bam, jobs
    cnt, drop = {}, []
    with Pool(int(os.environ.get("SLURM_CPUS_ON_NODE") or len(os.sched_getaffinity(0)))) as pool:
        for c, d in pool.imap_unordered(count_contig, list(jobs)):
            cnt.update(c)
            drop.append(d)
    for i in sites.index:
        for role in ("with", "without"):
            cnt.setdefault((i, role), dict.fromkeys(KEYS, 0))
            cnt[(i, role)]["flk_gap"] = gaps[(i, role)]
    keys = KEYS
    res = sites.copy()
    for role in ("with", "without"):
        for k in keys:
            res[f"{k}_{role}"] = [cnt[(i, role)][k] for i in sites.index]
    res = res[(res.n_with > 0) & (res.n_without > 0)].copy()

    def contrast(a, na, b, nb):
        p = [stats.fisher_exact([[x, n - x], [y, m - y]]).pvalue for x, n, y, m in zip(a, na, b, nb)]
        return np.asarray(a / na - b / nb, float), np.asarray(p)

    res["occ_with"], res["occ_without"] = res.TF_with / res.n_with, res.TF_without / res.n_without
    res["d_occ"], res["p_occ"] = contrast(res.TF_with, res.n_with, res.TF_without, res.n_without)
    res["cocc_with"] = res.TF_with / (res.TF_with + res.ACC_with)
    res["cocc_without"] = res.TF_without / (res.TF_without + res.ACC_without)
    res["d_cocc"], res["p_cocc"] = contrast(res.TF_with, res.TF_with + res.ACC_with,
                                            res.TF_without, res.TF_without + res.ACC_without)
    res["d_occvar"], res["p_occvar"] = contrast(res.TFvar_with, res.n_with, res.TFvar_without, res.n_without)
    res["d_flk"], res["p_flk"] = contrast(res.flk_TF_with, res.flk_n_with, res.flk_TF_without, res.flk_n_without)
    res["d_ctl"], res["p_ctl"] = contrast(res.ctl_TF_with, res.ctl_n_with, res.ctl_TF_without, res.ctl_n_without)
    for m in ("occ", "cocc", "occvar", "ctl", "flk"):
        res[f"q_{m}"] = np.nan
        for _, g in res.groupby(["db", "tier", "group"]):
            res.loc[g.index, f"q_{m}"] = bh(g[f"p_{m}"])
    res.to_csv(OUT / opt["--out"], sep="\t", index=False, float_format="%.6g")
    d = pd.DataFrame(drop, columns=["contig", "reads", "no_ma_tag"])
    d.to_csv(OUT / opt["--out"].replace("site_occupancy", "read_drop"), sep="\t", index=False)
    print(f"contigs {len(d)}; reads {d.reads.sum():,}; no MA tag {d.no_ma_tag.sum():,}; site rows {len(res)} / {len(sites)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
