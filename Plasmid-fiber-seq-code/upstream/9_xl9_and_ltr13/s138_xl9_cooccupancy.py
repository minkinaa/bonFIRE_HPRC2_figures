#!/usr/bin/env python3
"""XL9: formal single-molecule co-occupancy test of the CTCF and NFI footprints (user 2026-11-28; EXPLORATORY, all
rules below fixed before any number was computed; the s131 counts were known).

Sites (contig coordinates, 0-based half-open, same in all four XL9 inserts): CTCF core [3690, 3705) (motif in dbo,
obo; the driver destroys it), NFI core [3720, 3740) (motif in obw, obo; created by background variants). 15 bp apart.
Reads: reads.informative.fp.bam, primary alignments spanning both cores, FiberHMM footprints / MSPs (MA tag, s63
read_features).

Per molecule (primary rule):
  pair footprint   one 61-90 bp footprint overlapping both cores -> both sites bound (CTCF + NFI too close for the
                   caller to split; s131: 26% of obo molecules vs <= 4% in the alleles with one motif)
  TF footprint     20-60 bp; assigned to ONE site, the core it overlaps by more bases (a footprint reaching both cores
                   is not counted twice); assigned -> that site bound
  excluded         any other footprint > 60 bp over either core (nucleosome-sized: the site is not available), or a
                   site with neither a footprint nor an MSP over its core (state unknown)
  unbound          an MSP over the core and no footprint assigned to it
Tests:
  1  obo (both motifs): 2 x 2 CTCF bound x NFI bound among eligible molecules; conditional MLE odds ratio with exact
     95% CI and two-sided Fisher p (scipy); observed / expected both-bound (expected = p_CTCF x p_NFI x n) with a
     bootstrap 95% CI (2,000 resamples of molecules, seed 1)
  2  control alleles (dbo: CTCF motif only; obw: NFI motif only; dbw: neither): the same table. Without the second motif
     any association is footprint geometry or shared accessibility, so they give the baseline for test 1
  3  difference in association: logistic regression NFI_bound ~ allele + CTCF_bound + CTCF_bound:is_obo over the four
     alleles; likelihood-ratio test (1 df) of the obo interaction = is the CTCF-NFI association in obo beyond the
     baseline seen without both motifs
  4  sensitivity: (a) pair footprints -> molecule excluded; (b) pair footprints -> neither bound (separate calls only);
     (c) s131 rule (any 20-60 bp overlap counts for each site, no MSP requirement); (d) primary without the MSP
     requirement
  5  pair-footprint specificity: rate per allele, Fisher obo vs each other allele
Output  output/locus_views/XL9/cooccupancy/{molecules.tsv, tables.tsv, interaction.tsv, summary.txt}
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pysam  # noqa: E402
import statsmodels.api as sm  # noqa: E402
from scipy import stats  # noqa: E402
from scipy.stats.contingency import odds_ratio  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/plasmid_background"))
from s63_fp_occupancy import read_features  # noqa: E402

BAM = ROOT / "output/plasmid_background/motif_footprint/reads.informative.fp.bam"
OUT = ROOT / "output/locus_views/XL9/cooccupancy"
CTCF, NFI = (3690, 3705), (3720, 3740)
CONTIG = {"dbw": "6_32451902_d6_dbw_HG02572_1", "dbo": "6_32451902_d6_dbo_HG02572_1",
          "obw": "6_32451902_d6_obw_HG02622_2", "obo": "6_32451902_d6_obo_HG02622_2"}
MOTIFS = {"dbw": "neither", "dbo": "CTCF only", "obw": "NFI only", "obo": "both"}
RULES = ("primary", "pair_excluded", "pair_neither", "s131_rule", "no_msp_requirement")


def ovl(a, b, site):
    return max(0, min(b, site[1]) - max(a, site[0]))


def classify(fps, msps, rule):
    """-> (ctcf_bound, nfi_bound, pair, excluded_reason or '')."""
    pair = [f for f in fps if 61 <= f[2] <= 90 and ovl(f[0], f[1], CTCF) and ovl(f[0], f[1], NFI)]
    if pair and rule == "pair_excluded":
        return False, False, True, "pair"
    big = [f for f in fps if f[2] > 60 and f not in pair and (ovl(f[0], f[1], CTCF) or ovl(f[0], f[1], NFI))]
    if big:
        return False, False, bool(pair), "nucleosome-sized"
    tf = [f for f in fps if 20 <= f[2] <= 60 and (ovl(f[0], f[1], CTCF) or ovl(f[0], f[1], NFI))]
    if rule == "s131_rule":
        c = any(ovl(a, b, CTCF) for a, b, _ in tf)
        n = any(ovl(a, b, NFI) for a, b, _ in tf)
    else:
        c = any(ovl(a, b, CTCF) > ovl(a, b, NFI) for a, b, _ in tf)
        n = any(ovl(a, b, NFI) >= ovl(a, b, CTCF) for a, b, _ in tf)   # ties (none expected at 15 bp) go to NFI
    if pair and rule in ("primary", "s131_rule", "no_msp_requirement"):
        c = n = True
    if rule in ("primary", "pair_excluded", "pair_neither"):
        for site, bound in ((CTCF, c), (NFI, n)):
            if not bound and not any(ovl(a, b, site) for a, b, _ in msps):
                return False, False, bool(pair), "state unknown"
    return c, n, bool(pair), ""


def table(d):
    t = np.array([[int((d.c & d.n).sum()), int((d.c & ~d.n).sum())], [int((~d.c & d.n).sum()), int((~d.c & ~d.n).sum())]])
    res = odds_ratio(t, kind="conditional")
    ci = res.confidence_interval(0.95)
    p = stats.fisher_exact(t)[1]
    n = t.sum()
    exp = (t[0].sum() / n) * (t[:, 0].sum() / n) * n
    return t, res.statistic, (ci.low, ci.high), p, exp


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1)
    rows = []
    with pysam.AlignmentFile(str(BAM)) as f:
        for code, ct in CONTIG.items():
            for rec in f.fetch(ct):
                if rec.flag & 0x904 or not (rec.reference_start <= CTCF[0] and rec.reference_end >= NFI[1]):
                    continue
                feat = read_features(rec)
                if feat is None:
                    continue
                fps, msps = [tuple(x) for x in feat[0]], [tuple(x) for x in feat[1]]
                r = {"read": rec.query_name, "allele": code}
                for rule in RULES:
                    c, n, pair, why = classify(fps, msps, rule)
                    r.update({f"{rule}_ctcf": c, f"{rule}_nfi": n, f"{rule}_excluded": why})
                r["pair_footprint"] = pair
                rows.append(r)
    M = pd.DataFrame(rows)
    M.to_csv(OUT / "molecules.tsv", sep="\t", index=False)

    say, tabs = [], []
    say.append("Molecules spanning both cores: " + ", ".join(f"{a} {int((M.allele == a).sum())}" for a in CONTIG))
    ex = M.groupby("allele").primary_excluded.value_counts().unstack(fill_value=0).reindex(list(CONTIG))
    say += ["Primary rule, exclusions per allele:", ex.to_string(), ""]
    for rule in RULES:
        say.append(f"## Rule: {rule}")
        for a in CONTIG:
            d = M[(M.allele == a) & (M[f"{rule}_excluded"] == "")]
            d = pd.DataFrame({"c": d[f"{rule}_ctcf"].astype(bool), "n": d[f"{rule}_nfi"].astype(bool)})
            t, orr, ci, p, exp = table(d)
            oe_ci = (np.nan, np.nan)
            if rule == "primary" and t[0, 0] > 0:
                bs = []
                arr = d.to_numpy()
                for _ in range(2000):
                    s = arr[rng.integers(0, len(arr), len(arr))]
                    pc, pn = s[:, 0].mean(), s[:, 1].mean()
                    if pc > 0 and pn > 0:
                        bs.append((s[:, 0] & s[:, 1]).mean() / (pc * pn))
                oe_ci = tuple(np.percentile(bs, [2.5, 97.5]))
            tabs.append({"rule": rule, "allele": a, "motifs": MOTIFS[a], "n": int(t.sum()), "both": int(t[0, 0]),
                         "ctcf_only": int(t[0, 1]), "nfi_only": int(t[1, 0]), "neither": int(t[1, 1]),
                         "p_ctcf": t[0].sum() / t.sum(), "p_nfi": t[:, 0].sum() / t.sum(), "expected_both": exp,
                         "obs_over_exp": t[0, 0] / exp if exp > 0 else np.nan, "oe_ci_lo": oe_ci[0], "oe_ci_hi": oe_ci[1],
                         "odds_ratio": orr, "or_ci_lo": ci[0], "or_ci_hi": ci[1], "fisher_p": p})
            r_ = tabs[-1]
            say.append(f"  {a} ({MOTIFS[a]}): n {r_['n']}; both {r_['both']}, CTCF only {r_['ctcf_only']}, NFI only "
                       f"{r_['nfi_only']}, neither {r_['neither']}; expected both {exp:.1f} (O/E {r_['obs_over_exp']:.2f}"
                       + (f" [{oe_ci[0]:.2f}, {oe_ci[1]:.2f}]" if rule == "primary" and np.isfinite(oe_ci[0]) else "")
                       + f"); OR {orr:.2f} [{ci[0]:.2f}, {ci[1]:.2f}], p {p:.2g}")
        say.append("")
    T = pd.DataFrame(tabs)
    T.to_csv(OUT / "tables.tsv", sep="\t", index=False, float_format="%.4g")

    # test 3: does obo show more association than the alleles lacking a motif?
    inter = []
    for rule in RULES:
        d = M[M[f"{rule}_excluded"] == ""].copy()
        d["c"], d["n"] = d[f"{rule}_ctcf"].astype(int), d[f"{rule}_nfi"].astype(int)
        d["obo"] = (d.allele == "obo").astype(int)
        X0 = pd.get_dummies(d.allele, drop_first=True, dtype=float)
        X0["c"] = d.c.astype(float)
        X1 = X0.copy()
        X1["c_x_obo"] = (d.c * d.obo).astype(float)
        f0 = sm.GLM(d.n, sm.add_constant(X0), family=sm.families.Binomial()).fit()
        f1 = sm.GLM(d.n, sm.add_constant(X1), family=sm.families.Binomial()).fit()
        lr = 2 * (f1.llf - f0.llf)
        inter.append({"rule": rule, "n": len(d), "log_or_controls": f1.params["c"],
                      "or_controls": np.exp(f1.params["c"]), "log_or_extra_obo": f1.params["c_x_obo"],
                      "or_ratio_obo_vs_controls": np.exp(f1.params["c_x_obo"]),
                      "ratio_ci_lo": np.exp(f1.conf_int().loc["c_x_obo", 0]),
                      "ratio_ci_hi": np.exp(f1.conf_int().loc["c_x_obo", 1]), "lr_stat": lr, "p": stats.chi2.sf(lr, 1)})
    I = pd.DataFrame(inter)
    I.to_csv(OUT / "interaction.tsv", sep="\t", index=False, float_format="%.4g")
    say += ["## Test 3: CTCF-NFI association in obo beyond the alleles without both motifs (logistic, LRT 1 df)",
            I.to_string(index=False, float_format=lambda v: f"{v:.3g}"), ""]

    pr = M.groupby("allele").pair_footprint.agg(["sum", "size"]).reindex(list(CONTIG))
    say.append("## Test 5: pair footprints (61-90 bp over both cores) per allele")
    for a in CONTIG:
        line = f"  {a} ({MOTIFS[a]}): {int(pr.loc[a, 'sum'])} / {int(pr.loc[a, 'size'])} ({100 * pr.loc[a, 'sum'] / pr.loc[a, 'size']:.1f}%)"
        if a != "obo":
            p = stats.fisher_exact([[pr.loc["obo", "sum"], pr.loc["obo", "size"] - pr.loc["obo", "sum"]],
                                    [pr.loc[a, "sum"], pr.loc[a, "size"] - pr.loc[a, "sum"]]])[1]
            line += f"; obo vs {a} p {p:.2g}"
        say.append(line)
    (OUT / "summary.txt").write_text("\n".join(say) + "\n")
    print("\n".join(say))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
