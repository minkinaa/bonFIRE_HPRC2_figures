#!/usr/bin/env python3
"""Supplementary figure, step 2: endogenous HEK293T FIRE readout for the panel-b bins.

Pre-specified 2026-10-12 (ANALYSIS_LOG.md, Step 2) before any endogenous number was looked at.

Fibers (PS01332, ft 0.13 re-call: output/figB/hek/slice/ps01332.loci.ft13.all.tsv.gz)
  - the spanning primary fibers genotyped by s19 (hek_fibers.tsv.gz), MAPQ >= 20 (s19 pass_mapq);
  - whole-read m6A/AT 0.02-0.30 inclusive (the frozen plasmid read filter);
  - FIRE+ = >= 1 FIRE element (ft 0.13 default) overlapping the hg38 core by >= 1 bp (same as the plasmid insert).

Readouts
  Locus level (all placed loci): HEK FIRE+ share over all passing fibers; in_hek_peak = the core overlaps a PS01332
    FIRE peak (production `PS01332-fire-v0.1-01-fire-peaks.bed.gz`) by >= 1 bp.
  Allelic (s19 het loci): FIRE+ share of 'with' and 'without' fibers (s19 driver_call); hek_dfire = with - without
    (same orientation as plasmid dFIRE = dbw - obo); two-sided Fisher exact; BH over every het locus tested.
    Tested if >= MIN_ALLELE_FIBERS passing fibers per allele.

Tests (panel-b bins from output/plasmid_background/panel_b_two_categories/panel_b_source.tsv)
  T1 locus level: share in a HEK293T FIRE peak, >= 1 open vs both closed: two-sided Fisher exact, odds ratio with
     95% CI (conditional MLE). Secondary: HEK FIRE+ share, two-sided Mann-Whitney U.
  T2 allelic: het loci carrying the natural pair (dbw_vs_obo) in the >= 1 open bin: Spearman rho of hek_dfire vs
     plasmid_dfire, 95% CI from 10,000 locus bootstraps (seed 1), as panel b. Reported alongside: the same in the
     both-closed bin; sign agreement among loci significant in both (plasmid Fisher q < 0.05 and HEK q < 0.05).
  Driver-only het pairs (dbw_vs_dbo, obw_vs_obo) are reported against the matching plasmid contrast
  (output/bg/draft/loci.tsv) but are not part of T2.

Cross-check: FIRE+ per fiber is compared with the archived readout (output/figB/hek/hek_readout.tsv.gz,
fire_core_max > 0) built from the same table.

Outputs (output/plasmid_background/hek293t/)
  hek_locus_readout.tsv    one row per library locus: bin, plasmid and HPRC values, HEK genotype, HEK readouts
  hek_readout_stats.json   T1/T2 and every number quoted in the log
"""
from __future__ import annotations

import collections
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy import stats
from scipy.stats.contingency import odds_ratio

csv.field_size_limit(sys.maxsize)
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/plasmid_background/hek293t"
FT13 = ROOT / "output/figB/hek/slice/ps01332.loci.ft13.all.tsv.gz"
PEAKS = ROOT / "output/figB/ps01332/PS01332-fire-v0.1-01-fire-peaks.bed.gz"
UNREL = ROOT / "output/figB/ps01332/unreliable-coverage-regions.bed.gz"
OLD_READOUT = ROOT / "output/figB/hek/hek_readout.tsv.gz"
PANEL_B = ROOT / "output/plasmid_background/panel_b_two_categories/panel_b_source.tsv"
LOCUS_CALLS = ROOT / "output/plasmid_background/locus_calls.tsv"
BG = ROOT / "output/bg/draft/loci.tsv"

M6A_RANGE = (0.02, 0.30)
MIN_ALLELE_FIBERS = 10
Q_SIG = 0.05
N_BOOT = 10_000
SEED = 1


def ints(s: str) -> list[int]:
    return [int(x) for x in s.split(",") if x not in ("", ".")] if s and s != "." else []


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def spearman_boot(x: np.ndarray, y: np.ndarray) -> dict:
    rho = stats.spearmanr(x, y).statistic
    rng = np.random.default_rng(SEED)
    n = len(x)
    bs = np.empty(N_BOOT)
    for i in range(N_BOOT):
        k = rng.integers(0, n, n)
        bs[i] = stats.spearmanr(x[k], y[k]).statistic
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return {"n": int(n), "rho": round(float(rho), 3), "ci95": [round(float(lo), 3), round(float(hi), 3)],
            "p": float(stats.spearmanr(x, y).pvalue)}


def main() -> int:
    geno = pd.read_csv(OUT / "hek_genotype.tsv", sep="\t", dtype={"hg38_chrom": str})
    fib = pd.read_csv(OUT / "hek_fibers.tsv.gz", sep="\t", usecols=["fiber", "peak_id", "pass_mapq", "driver_call"])
    assert not fib.duplicated(["fiber", "peak_id"]).any()
    want: dict[str, dict[str, str]] = collections.defaultdict(dict)  # fiber -> {peak: driver_call}
    for f, p, ok, dc in fib.itertuples(index=False):
        if ok == 1:
            want[f][p] = dc
    core = {r.peak_id: (int(r.hg38_start), int(r.hg38_end)) for r in geno.dropna(subset=["hg38_start"]).itertuples()}

    # per (fiber, locus): m6A/AT and FIRE+ over the core
    rec = {}
    with gzip.open(FT13, "rt") as fh:
        rd = csv.reader(fh, delimiter="\t")
        h = {k: i for i, k in enumerate(next(rd))}
        for row in rd:
            f = row[h["fiber"]]
            if f not in want or int(row[h["sam_flag"]]) & 0x904:
                continue
            at = int(row[h["total_AT_bp"]])
            m6a = int(row[h["total_m6a_bp"]]) / at if at else 0.0
            fs, fl = ints(row[h["ref_fire_starts"]]), ints(row[h["ref_fire_lengths"]])
            for p in want[f]:
                s, e = core[p]
                fire = any(a >= 0 and a < e and a + l > s for a, l in zip(fs, fl))
                assert (f, p) not in rec, (f, p)
                rec[(f, p)] = (m6a, fire)
    n_want = sum(len(v) for v in want.values())
    assert len(rec) == n_want, f"{n_want - len(rec)} genotyped fibers missing from the ft13 table"

    # cross-check vs archived readout
    old = pd.read_csv(OLD_READOUT, sep="\t", usecols=["qname", "peak_id", "fire_core_max"])
    old = {(q, p): v > 0 for q, p, v in old.itertuples(index=False)}
    shared = [k for k in rec if k in old]
    xcheck = {"shared": len(shared), "agree": int(sum(rec[k][1] == old[k] for k in shared))}

    fr = pd.DataFrame([(f, p, want[f][p], m, fi) for (f, p), (m, fi) in rec.items()],
                      columns=["fiber", "peak_id", "driver_call", "m6a_at", "fire"])
    fr["pass_m6a"] = fr.m6a_at.between(*M6A_RANGE)
    ok = fr[fr.pass_m6a]
    n_fib = {"mapq_pass": int(len(fr)), "m6a_pass": int(len(ok))}

    loc = ok.groupby("peak_id").agg(hek_n=("fire", "size"), hek_fire_n=("fire", "sum"))
    loc["hek_fire_share"] = loc.hek_fire_n / loc.hek_n
    al = ok[ok.driver_call.isin(["with", "without"])].groupby(["peak_id", "driver_call"]).fire.agg(["size", "sum"])
    al = al.unstack("driver_call")
    al.columns = [f"hek_{a}_{b}" for a, b in [("n" if c == "size" else "fire", d) for c, d in al.columns]]
    loc = loc.join(al, how="left")

    # FIRE peaks and unreliable regions
    tb, tu = pysam.TabixFile(str(PEAKS)), pysam.TabixFile(str(UNREL))
    peak_fdr_max = 0.0
    inpk, minfdr, unrel = {}, {}, {}
    gi = geno.set_index("peak_id")
    for p, (s, e) in core.items():
        chrom = gi.at[p, "hg38_chrom"]
        hits = [l.split("\t") for l in tb.fetch(chrom, s, e)] if chrom in tb.contigs else []
        inpk[p] = bool(hits)
        minfdr[p] = min((float(x[20]) for x in hits), default=np.nan)
        for x in hits:
            peak_fdr_max = max(peak_fdr_max, float(x[20]))
        unrel[p] = bool(list(tu.fetch(chrom, s, e))) if chrom in tu.contigs else False

    df = geno.set_index("peak_id")[["hg38_chrom", "hg38_start", "hg38_end", "driver_state", "het_pair",
                                    "plasmid_contrast", "placement_flags", "flags"]].rename(
        columns={"flags": "hek_geno_flags"})
    df = df.join(loc, how="left")
    df["in_hek_peak"] = pd.Series(inpk)
    df["hek_peak_min_fdr"] = pd.Series(minfdr)
    df["in_unreliable"] = pd.Series(unrel)
    pb = pd.read_csv(PANEL_B, sep="\t").set_index("locus")
    lc = pd.read_csv(LOCUS_CALLS, sep="\t").set_index("locus")
    df = df.join(pb[["bin", "hprc_dfire", "plasmid_open_d", "plasmid_open_o", "plasmid_dfire", "fisher_q",
                     "significant"]].rename(columns={"bin": "case_L08", "fisher_q": "plasmid_fisher_q",
                                                     "significant": "plasmid_significant"}), how="left")
    assert (df.loc[lc.index, "case_L08"] == lc.case_L08).all()
    df["bin"] = np.where(df.case_L08.isna(), "", np.where(df.case_L08 == "neither", "both_closed", "ge1_open"))

    # allelic test at het loci
    het = df.driver_state.eq("het") & (df.hek_n_with >= MIN_ALLELE_FIBERS) & (df.hek_n_without >= MIN_ALLELE_FIBERS)
    df["hek_with_share"] = df.hek_fire_with / df.hek_n_with
    df["hek_without_share"] = df.hek_fire_without / df.hek_n_without
    df["hek_dfire"] = np.where(het, df.hek_with_share - df.hek_without_share, np.nan)
    pv = {p: stats.fisher_exact([[r.hek_fire_with, r.hek_n_with - r.hek_fire_with],
                                 [r.hek_fire_without, r.hek_n_without - r.hek_fire_without]]).pvalue
          for p, r in df[het].iterrows()}
    df["hek_fisher_p"] = pd.Series(pv)
    q = bh(np.array(list(pv.values())))
    df["hek_fisher_q"] = pd.Series(dict(zip(pv.keys(), q)))
    df["hek_tested"] = het

    # driver-only pairs vs the matching plasmid contrast
    bg = pd.read_csv(BG, sep="\t").set_index("locus")
    sh = {r: bg[f"fire_{r}"] / bg[f"reads_{r}"] for r in ("dbw", "dbo", "obw", "obo")}
    match = {"dbw_vs_obo": None, "dbw_vs_dbo": ("dbw", "dbo"), "obw_vs_obo": ("obw", "obo")}
    df["plasmid_dfire_matched"] = df.plasmid_dfire
    for p in df.index[df.plasmid_contrast.isin(["dbw_vs_dbo", "obw_vs_obo"])]:
        a, b = match[df.at[p, "plasmid_contrast"]]
        df.at[p, "plasmid_dfire_matched"] = (sh[a][p] - sh[b][p]) if p in bg.index else np.nan

    df.index.name = "peak_id"
    df.to_csv(OUT / "hek_locus_readout.tsv", sep="\t")

    # ---- tests
    inb = df[df.bin != ""]
    placed = inb[inb.hek_n.notna()]
    tab = pd.crosstab(placed.bin, placed.in_hek_peak).reindex(index=["ge1_open", "both_closed"],
                                                              columns=[True, False]).fillna(0).astype(int)
    orr = odds_ratio(tab.values)
    ci = orr.confidence_interval(0.95)
    t1 = {"table_in_peak_true_false": tab.to_dict("index"),
          "share_in_peak": {b: round(tab.at[b, True] / tab.loc[b].sum(), 4) for b in tab.index},
          "fisher_p": float(stats.fisher_exact(tab.values).pvalue),
          "odds_ratio": round(float(orr.statistic), 3), "or_ci95": [round(float(ci.low), 3), round(float(ci.high), 3)]}
    a_, b_ = placed[placed.bin == "ge1_open"].hek_fire_share, placed[placed.bin == "both_closed"].hek_fire_share
    t1["hek_fire_share_median"] = {"ge1_open": round(float(a_.median()), 4), "both_closed": round(float(b_.median()), 4)}
    t1["mannwhitney_p"] = float(stats.mannwhitneyu(a_, b_, alternative="two-sided").pvalue)
    t1["n_fibers_per_locus_median"] = int(placed.hek_n.median())
    t1["by_case"] = {c: {"n": int(len(g)), "in_peak": int(g.in_hek_peak.sum())}
                     for c, g in placed.groupby("case_L08")}

    t2 = {}
    for b in ("ge1_open", "both_closed"):
        s = inb[(inb.bin == b) & inb.hek_tested & (inb.plasmid_contrast == "dbw_vs_obo")]
        res = spearman_boot(s.hek_dfire.to_numpy(), s.plasmid_dfire.to_numpy())
        both_sig = s[(s.plasmid_fisher_q < Q_SIG) & (s.hek_fisher_q < Q_SIG)]
        res.update(n_het_natural=int(((inb.bin == b) & (inb.plasmid_contrast == "dbw_vs_obo")).sum()),
                   n_hek_sig=int((s.hek_fisher_q < Q_SIG).sum()),
                   n_plasmid_sig=int((s.plasmid_fisher_q < Q_SIG).sum()),
                   n_both_sig=int(len(both_sig)),
                   n_both_sig_same_sign=int((np.sign(both_sig.hek_dfire) == np.sign(both_sig.plasmid_dfire)).sum()),
                   n_in_hek_peak=int(s.in_hek_peak.sum()))
        t2[b] = res
    d_only = inb[inb.hek_tested & inb.plasmid_contrast.isin(["dbw_vs_dbo", "obw_vs_obo"])]
    t2["driver_only_pairs"] = d_only[["bin", "plasmid_contrast", "hek_dfire", "plasmid_dfire_matched",
                                      "hek_fisher_q"]].round(4).reset_index().to_dict("records")

    out = {"params": {"M6A_RANGE": M6A_RANGE, "MIN_ALLELE_FIBERS": MIN_ALLELE_FIBERS, "Q_SIG": Q_SIG,
                      "N_BOOT": N_BOOT, "SEED": SEED},
           "fibers": n_fib, "fire_crosscheck_vs_archived": xcheck, "peak_file_max_fdr": peak_fdr_max,
           "het_tested": int(het.sum()), "het_total": int(df.driver_state.eq("het").sum()),
           "T1": t1, "T2": t2,
           "closed_bin_in_hek_peak_loci": int(placed[(placed.bin == "both_closed") & placed.in_hek_peak].shape[0])}
    json.dump(out, open(OUT / "hek_readout_stats.json", "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k != "T2"} | {"T2": {k: v for k, v in t2.items()
                                                                          if k != "driver_only_pairs"}},
                     indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
