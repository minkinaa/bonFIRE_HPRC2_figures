#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 4: the pre-specified statistics (ANALYSIS_LOG Stage 2.3-2.6).

Panel b (primary): Spearman rho(plasmid dFIRE, HPRC dFIRE) over the 2,179 loci, two-sided p, 95% CI from a locus
bootstrap (10,000, seed 1). Secondary: sign agreement (binomial vs 0.5), Theil-Sen slope with 95% CI, Lin's
concordance with bootstrap CI, and rho within HPRC dFIRE > 0 and < 0.
Panel b colouring: Fisher exact per locus (2x2 allele x FIRE+/FIRE-), BH q < 0.05.
Panel a: rho over all alleles with a locus-cluster bootstrap CI (no pooled p), rho for driver and for outgroup
alleles separately, median plasmid - HPRC open share.
Panel c: 10 equal-count bins of HPRC dFIRE (edges from HPRC only), median plasmid dFIRE with bootstrap CI.
Lin's CCC is computed in-script and validated against a worked example (scripts/figA/test_ccc.py).
Inputs  output/figA/stage3/locus_table.tsv
Outputs output/figA/stats/{results.json, panel_b_loci.tsv, panel_a_alleles.tsv, panel_c_bins.tsv}
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/figA/stats"
N_BOOT, SEED, N_BINS, Q = 10_000, 1, 10, 0.05
OUT.mkdir(parents=True, exist_ok=True)


def ccc(x, y):
    """Lin's concordance correlation coefficient (population form, as in Lin 1989)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    vx, vy = x.var(), y.var()
    cov = ((x - x.mean()) * (y - y.mean())).mean()
    return 2 * cov / (vx + vy + (x.mean() - y.mean()) ** 2)


def boot_ci(fn, n, rng, *, level=0.95):
    v = np.array([fn(rng.integers(0, n, n)) for _ in range(N_BOOT)])
    lo, hi = np.percentile(v[np.isfinite(v)], [(1 - level) / 2 * 100, (1 + level) / 2 * 100])
    return float(lo), float(hi)


loc = pd.read_csv(ROOT / "output/figA/stage3/locus_table.tsv", sep="\t", index_col=0)
x, y = loc.hprc_dfire.to_numpy(), loc.plasmid_dfire.to_numpy()
n = len(loc)
rng = np.random.default_rng(SEED)
R: dict = {"n_loci": n, "n_boot": N_BOOT, "seed": SEED}

# ---------------------------------------------------------------- panel b primary
rho, p = stats.spearmanr(x, y)
R["panel_b"] = {"spearman_rho": float(rho), "spearman_p_two_sided": float(p),
                "spearman_ci95": boot_ci(lambda i: stats.spearmanr(x[i], y[i])[0], n, np.random.default_rng(SEED))}
same = np.sign(x) == np.sign(y)
bt = stats.binomtest(int(same.sum()), n, 0.5)
R["panel_b"]["sign_agreement"] = {"n_same": int(same.sum()), "n": n, "share": float(same.mean()),
                                  "p_two_sided": float(bt.pvalue),
                                  "ci95": [float(v) for v in bt.proportion_ci(0.95)]}
ts = stats.theilslopes(y, x, 0.95)
R["panel_b"]["theil_sen"] = {"slope": float(ts.slope), "ci95": [float(ts.low_slope), float(ts.high_slope)],
                             "intercept": float(ts.intercept)}
R["panel_b"]["lins_ccc"] = {"value": float(ccc(x, y)),
                            "ci95": boot_ci(lambda i: ccc(x[i], y[i]), n, np.random.default_rng(SEED))}
R["panel_b"]["pearson_r"] = float(stats.pearsonr(x, y)[0])
for lab, m in [("hprc_positive", x > 0), ("hprc_negative", x < 0)]:
    xs, ys = x[m], y[m]
    r_, p_ = stats.spearmanr(xs, ys)
    R["panel_b"][f"within_sign_{lab}"] = {
        "n": int(m.sum()), "spearman_rho": float(r_), "spearman_p_two_sided": float(p_),
        "spearman_ci95": boot_ci(lambda i: stats.spearmanr(xs[i], ys[i])[0], int(m.sum()), np.random.default_rng(SEED))}

# ---------------------------------------------------------------- panel b per-locus significance
pv = np.array([stats.fisher_exact([[fd, rd - fd], [fo, ro - fo]])[1]
               for fd, rd, fo, ro in zip(loc.fire_d, loc.reads_d, loc.fire_o, loc.reads_o)])
qv = stats.false_discovery_control(pv, method="bh")
loc["fisher_p"], loc["fisher_q"] = pv, qv
loc["significant"] = qv < Q
R["panel_b"]["fisher_bh"] = {"q_threshold": Q, "n_significant": int((qv < Q).sum()),
                             "share": float((qv < Q).mean()),
                             "n_significant_same_sign_as_hprc": int((same & (qv < Q)).sum())}
sig = qv < Q
if sig.sum():
    rs, ps = stats.spearmanr(x[sig], y[sig])
    R["panel_b"]["rho_significant_loci_only"] = {"n": int(sig.sum()), "spearman_rho": float(rs),
                                                 "spearman_p_two_sided": float(ps)}
loc.round(6).to_csv(OUT / "panel_b_loci.tsv", sep="\t")

# ---------------------------------------------------------------- panel a (alleles, 2 per locus)
al = pd.concat([
    pd.DataFrame({"locus": loc.index, "allele_type": "driver", "hprc_open": loc.hprc_open_d.to_numpy(),
                  "plasmid_open": loc.open_d.to_numpy(), "reads": loc.reads_d.to_numpy()}),
    pd.DataFrame({"locus": loc.index, "allele_type": "outgroup", "hprc_open": loc.hprc_open_o.to_numpy(),
                  "plasmid_open": loc.open_o.to_numpy(), "reads": loc.reads_o.to_numpy()})], ignore_index=True)
al.round(6).to_csv(OUT / "panel_a_alleles.tsv", sep="\t", index=False)
ax_, ay_ = al.hprc_open.to_numpy(), al.plasmid_open.to_numpy()
xd = np.column_stack([loc.hprc_open_d, loc.hprc_open_o])
yd = np.column_stack([loc.open_d, loc.open_o])
R["panel_a"] = {"n_alleles": len(al), "n_loci": n,
                "spearman_rho": float(stats.spearmanr(ax_, ay_)[0]),
                "spearman_ci95_locus_cluster": boot_ci(
                    lambda i: stats.spearmanr(xd[i].ravel(), yd[i].ravel())[0], n, np.random.default_rng(SEED)),
                "median_plasmid_minus_hprc_open": float(np.median(ay_ - ax_)),
                "median_plasmid_open": float(np.median(ay_)), "median_hprc_open": float(np.median(ax_))}
for lab, xs, ys in [("driver", loc.hprc_open_d.to_numpy(), loc.open_d.to_numpy()),
                    ("outgroup", loc.hprc_open_o.to_numpy(), loc.open_o.to_numpy())]:
    r_, p_ = stats.spearmanr(xs, ys)
    R["panel_a"][f"{lab}_alleles"] = {"n": n, "spearman_rho": float(r_), "spearman_p_two_sided": float(p_),
                                      "spearman_ci95": boot_ci(lambda i: stats.spearmanr(xs[i], ys[i])[0], n,
                                                               np.random.default_rng(SEED))}

# ---------------------------------------------------------------- panel c (deciles of HPRC dFIRE)
edges = np.quantile(x, np.linspace(0, 1, N_BINS + 1))
edges[0], edges[-1] = -np.inf, np.inf
b = pd.cut(x, edges, labels=False, include_lowest=True)
rows = []
for k in range(N_BINS):
    m = b == k
    yk = y[m]
    rb = np.random.default_rng(SEED)
    med = np.array([np.median(yk[rb.integers(0, m.sum(), m.sum())]) for _ in range(N_BOOT)])
    lo, hi = np.percentile(med, [2.5, 97.5])
    rows.append(dict(bin=k + 1, n=int(m.sum()), hprc_lo=float(x[m].min()), hprc_hi=float(x[m].max()),
                     hprc_median=float(np.median(x[m])), plasmid_median=float(np.median(yk)),
                     ci_lo=float(lo), ci_hi=float(hi), ratio=float(np.median(yk) / np.median(x[m]))))
c = pd.DataFrame(rows)
c.round(6).to_csv(OUT / "panel_c_bins.tsv", sep="\t", index=False)
R["panel_c"] = {"n_bins": N_BINS, "bins": rows}
json.dump(R, open(OUT / "results.json", "w"), indent=1)

print(json.dumps({k: v for k, v in R["panel_b"].items() if k != "fisher_bh"}, indent=1)[:2000])
print("fisher_bh", R["panel_b"]["fisher_bh"])
print(json.dumps(R["panel_a"], indent=1))
print(c.round(4).to_string(index=False))
