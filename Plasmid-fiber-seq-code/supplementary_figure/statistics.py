"""Supplementary Fig. 4 statistics, recomputed from the counts in data/ and main_figure/data/.

Run main_figure/statistics.py first: panels b-g use its per-peak calls (informative peaks, plasmid dFIRE and its
Fisher q) and its four-allele table.
a  Library optimisation: +SV40 / -SV40 full-length read ratio per construct before and after transfection, Wilcoxon
   signed-rank test (exact, two-sided) on log(after / before), n = 7 constructs; share of reads with < 3 nucleosomes;
   share of aligned reads on plasmid vs genome after a short and a long PlasmidSafe digest (different libraries).
b-d HEK293T: a peak is comparable when HEK293T carries both natural alleles (genotype "both") with >= 10 reads each.
   HEK293T dFIRE = FIRE share driver - non-driver allele; two-sided Fisher exact, BH over every comparable locus of
   the library (435, including 49 outside the 2,179 analysed peaks). Informative peaks: same sign of HEK293T and
   plasmid dFIRE. Non-informative peaks: no effect in either, effect = q < 0.05 and |dFIRE| >= 0.05 (this floor was
   chosen after inspecting the data). Spearman rho per group, 95% CI from 10,000 locus bootstraps (seed 1).
f-g Four-allele peaks (the 170 of Fig. 4c). Overdispersion phi = squared robust SD (MAD) of the interaction z.
   Driver test: G = G(driver+ vs driver-, driver haplotype) + G(non-driver+ vs non-driver-), G / phi ~ chi2(2),
   BH over 170. Background test: the same with haplotypes swapped. Peaks with a background effect: background
   q < 0.05, plus chr6_32451902_32452150 (XL9; included by a decision made after inspecting the data). "Wrong driver":
   background effect and (driver q >= 0.05 or mean |driver effect| < 0.5 x mean |background effect|; size rule chosen
   after inspecting the data).
h-i Motif change x TF footprint (439 FIRE-significant informative peaks with a motif change at the site): footprint
   occupancy = reads with a 20-60 bp footprint over the motif / reads spanning it; two-sided Fisher exact between the
   alleles with and without the driver variant, BH over the 439; "follows the motif change" = gained and up, or lost
   and down; two-sided exact binomial test against 50%.
Outputs output/supplementary_figure/statistics.tsv and per-panel tables used by the plotting scripts.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import OUTPUT, Stats, bh, fmt_p  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
OUT = OUTPUT / "supplementary_figure"
OUT.mkdir(parents=True, exist_ok=True)
Q, N_BOOT, XL9 = 0.05, 10_000, "chr6_32451902_32452150"
S = Stats("supplementary_figure")
pk = pd.read_csv(OUTPUT / "main_figure/peak_calls.tsv", sep="\t").set_index("peak")
fa = pd.read_csv(OUTPUT / "main_figure/four_allele_calls.tsv", sep="\t").set_index("peak")

# ---------------------------------------------------------------- a
y = pd.read_csv(DATA / "library_sv40_yield.tsv", sep="\t")
y["ratio_before"] = y.before_reads_plus_sv40 / y.before_reads_minus_sv40
y["ratio_after"] = y.after_reads_plus_sv40 / y.after_reads_minus_sv40
w = stats.wilcoxon(np.log(y.ratio_after / y.ratio_before), alternative="two-sided", method="exact")
S.add("a", "constructs", f"n = {len(y)} constructs")
S.add("a", "SV40 yield Wilcoxon P", f"P = {fmt_p(w.pvalue)}", value=w.pvalue, n=len(y),
      test=f"Wilcoxon signed-rank, exact, two-sided, W = {w.statistic:g}")
y.to_csv(OUT / "library_sv40_yield.tsv", sep="\t", index=False)
nuc = pd.read_csv(DATA / "library_nucleosomes.tsv", sep="\t")
for sv in ("minus", "plus"):
    g = nuc[nuc.sv40 == sv]
    S.add("a", f"{sv} SV40 reads with < 3 nucleosomes",
          f"{100 * g.reads[g.nucleosomes_per_read < 3].sum() / g.reads.sum():.0f}%", n=int(g.reads.sum()))
reads = {sv: np.repeat(g.nucleosomes_per_read, g.reads) for sv, g in nuc.groupby("sv40")}
mw = stats.mannwhitneyu(reads["plus"], reads["minus"], alternative="two-sided")
S.add("a", "nucleosomes per read, +SV40 vs -SV40 (legend)", f"median {np.median(reads['plus']):g} vs "
      f"{np.median(reads['minus']):g}", value=mw.pvalue, n=sum(map(len, reads.values())),
      test="Mann-Whitney U, two-sided, on reads")
ps = pd.read_csv(DATA / "library_plasmidsafe.tsv", sep="\t")
for r in ps.itertuples():
    tot = r.plasmid_reads + r.genomic_reads
    S.add("a", f"{r.digest}: plasmid / genomic %",
          f"{100 * r.plasmid_reads / tot:.0f} / {100 * r.genomic_reads / tot:.0f}", n=tot)

# ---------------------------------------------------------------- b-d HEK293T
h = pd.read_csv(DATA / "hek293t_loci.tsv", sep="\t").set_index("peak")
h["comparable"] = (h.hek293t_genotype == "both") & (h.hek293t_reads_driver >= 10) & (h.hek293t_reads_nondriver >= 10)
c = h[h.comparable].copy()
c["hek_dfire"] = c.hek293t_fire_reads_driver / c.hek293t_reads_driver \
    - c.hek293t_fire_reads_nondriver / c.hek293t_reads_nondriver
c["hek_q"] = bh([stats.fisher_exact([[a, n - a], [b, m - b]]).pvalue for a, n, b, m in
                 zip(c.hek293t_fire_reads_driver, c.hek293t_reads_driver, c.hek293t_fire_reads_nondriver,
                     c.hek293t_reads_nondriver)])
c = c.join(pk[["informative", "plasmid_dfire", "fisher_q"]], how="inner")       # the 2,179 analysed peaks
eff = lambda d, q: (q < Q) & (d.abs() >= 0.05)
c["agree"] = np.where(c.informative, np.sign(c.hek_dfire) == np.sign(c.plasmid_dfire),
                      ~(eff(c.plasmid_dfire, c.fisher_q) | eff(c.hek_dfire, c.hek_q)))
for lab, inf in (("informative", True), ("non-informative", False)):
    g, tot = c[c.informative == inf], int((pk.informative == inf).sum())
    S.add("b", f"{lab}: comparable in HEK293T", f"{len(g)} / {tot:,}", n=tot)
    S.add("b", f"{lab}: comparable %", f"{100 * len(g) / tot:.0f}%")
    k = int(g.agree.sum())
    S.add("c", f"{lab}: yes", f"{k} ({100 * k / len(g):.0f}%)", n=len(g),
          test="same sign of dFIRE" if inf else "no effect in either (q < 0.05 and |dFIRE| >= 0.05)")
    S.add("c", f"{lab}: no", f"{len(g) - k} ({100 * (len(g) - k) / len(g):.0f}%)")
    x_, y_ = g.plasmid_dfire.to_numpy(), g.hek_dfire.to_numpy()
    rho, p = stats.spearmanr(x_, y_)
    rng = np.random.default_rng(1)
    boot = [stats.spearmanr(x_[i], y_[i])[0] for i in (rng.integers(0, len(x_), len(x_)) for _ in range(N_BOOT))]
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    S.add("d", f"{lab}: Spearman rho", f"ρ = {rho:.2f}", value=rho, n=len(g), test="Spearman")
    S.add("d", f"{lab}: n", f"n = {len(g)}")
    S.add("d", f"{lab}: rho 95% CI (legend)", f"[{lo:.3f}, {hi:.3f}]", test="10,000 locus bootstraps, seed 1")
c.to_csv(OUT / "hek293t_calls.tsv", sep="\t", float_format="%.6g")

# ---------------------------------------------------------------- f-g four-allele tests
f = fa[fa.plotted].copy()
n = {a: f[f"reads_{a}"] for a in ("driver_hap_plus", "driver_hap_minus", "nondriver_hap_plus", "nondriver_hap_minus")}
k = {a: f[f"fire_reads_{a}"] for a in n}
o = {a: k[a] / n[a] for a in n}
f["D1"], f["D2"] = o["driver_hap_plus"] - o["driver_hap_minus"], o["nondriver_hap_plus"] - o["nondriver_hap_minus"]
f["B1"], f["B2"] = o["driver_hap_plus"] - o["nondriver_hap_plus"], o["driver_hap_minus"] - o["nondriver_hap_minus"]
z_int = (f.B1 - f.B2) / np.sqrt(sum(o[a] * (1 - o[a]) / n[a] for a in n))
phi = round(max(1.0, stats.median_abs_deviation(z_int, scale="normal") ** 2), 2)   # used as reported: 1.68


def loglik(n_, k_):
    p_ = k_ / n_
    return np.where(k_ > 0, k_ * np.log(np.where(k_ > 0, p_, 1)), 0) + \
        np.where(n_ - k_ > 0, (n_ - k_) * np.log(np.where(n_ - k_ > 0, 1 - p_, 1)), 0)


def g_pair(a, b):
    """Likelihood-ratio statistic, two alleles with separate FIRE shares vs one shared share (1 df)."""
    return 2 * (loglik(n[a], k[a]) + loglik(n[b], k[b]) - loglik(n[a] + n[b], k[a] + k[b]))


for test, pairs in (("driver", (("driver_hap_plus", "driver_hap_minus"), ("nondriver_hap_plus", "nondriver_hap_minus"))),
                    ("background", (("driver_hap_plus", "nondriver_hap_plus"),
                                    ("driver_hap_minus", "nondriver_hap_minus")))):
    G = g_pair(*pairs[0]) + g_pair(*pairs[1])
    f[f"q_{test}"] = bh(stats.chi2.sf(G / phi, 2))
f["driver_effect"] = f.q_driver < Q
f["background_effect"] = (f.q_background < Q) | (f.index == XL9)
f["wrong_driver"] = f.background_effect & (~f.driver_effect |
                                           ((f.D1.abs() + f.D2.abs()) / 2 < 0.5 * (f.B1.abs() + f.B2.abs()) / 2))
S.add("f", "overdispersion phi (legend)", f"{phi:.2f}", value=phi, n=len(f))
S.add("f", "Pearson r, driver effect", f"r = {stats.pearsonr(f.D1, f.D2)[0]:.2f}", n=len(f), test="Pearson")
S.add("f", "n", f"n = {len(f)}")
S.add("f", "driver test q < 0.05", f"q < 0.05 ({int(f.driver_effect.sum())})",
      test="LRT 2 df, G / phi, BH over 170")
S.add("f", "driver test q >= 0.05", f"q ≥ 0.05 ({int((~f.driver_effect).sum())})")
S.add("g", "Pearson r, haplotype effect", f"r = {stats.pearsonr(f.B1, f.B2)[0]:.2f}", n=len(f), test="Pearson")
S.add("g", "n", f"n = {len(f)}")
S.add("g", "background effect (legend)", int(f.background_effect.sum()),
      test="LRT 2 df, G / phi, BH over 170, q < 0.05; + XL9")
S.add("g", "wrong driver", f"Wrong driver ({int(f.wrong_driver.sum())})")
S.add("g", "driver + background", f"Driver + background ({int((f.background_effect & ~f.wrong_driver).sum())})")
f.to_csv(OUT / "four_allele_tests.tsv", sep="\t", float_format="%.6g")

# ---------------------------------------------------------------- h-i motif change x TF footprint
m = pd.read_csv(DATA / "motif_footprint_peaks.tsv", sep="\t")
m["d_occupancy"] = m.footprint_reads_with_variant / m.reads_with_variant \
    - m.footprint_reads_without_variant / m.reads_without_variant
m["q_occupancy"] = bh([stats.fisher_exact([[a, n_ - a], [b, n2 - b]]).pvalue for a, n_, b, n2 in
                       zip(m.footprint_reads_with_variant, m.reads_with_variant,
                           m.footprint_reads_without_variant, m.reads_without_variant)])
m["occupancy_changed"] = m.q_occupancy < Q
m["plasmid_dfire"] = m.peak.map(pk.plasmid_dfire)
sign = np.where(m.motif_change == "gained", 1, -1)
m["footprint_follows"] = np.sign(m.d_occupancy) == sign
m["fire_follows"] = np.sign(m.plasmid_dfire) == sign
rng = np.random.default_rng(1)                                 # strip-plot jitter, uniform +/- 0.28
m["x_jitter"] = np.nan
for grp in ("CTCF", "non-CTCF"):
    for i, ch in enumerate(("gained", "lost")):
        sel = (m.motif_group == grp) & (m.motif_change == ch)
        m.loc[sel, "x_jitter"] = i + rng.uniform(-0.28, 0.28, int(sel.sum()))
for grp, panel in (("CTCF", "h"), ("non-CTCF", "i")):
    g = m[m.motif_group == grp]
    S.add(panel, f"{grp}: peaks", len(g))
    for ch in ("gained", "lost"):
        d = g[g.motif_change == ch]
        S.add(panel, f"{grp} {ch}: footprint up / down / n.s.",
              f"{int((d.occupancy_changed & (d.d_occupancy > 0)).sum())} / "
              f"{int((d.occupancy_changed & (d.d_occupancy < 0)).sum())} / {int((~d.occupancy_changed).sum())}")
        S.add(panel, f"{grp} {ch}: FIRE up / down", f"{int((d.plasmid_dfire > 0).sum())} / "
              f"{int((d.plasmid_dfire < 0).sum())}")
    ch_ = g[g.occupancy_changed]
    S.add(panel, f"{grp}: occupancy-changed peaks, quadrants ++ / -- / +- / -+",
          " / ".join(str(int(v.sum())) for v in ((ch_.d_occupancy > 0) & (ch_.plasmid_dfire > 0),
                                                 (ch_.d_occupancy < 0) & (ch_.plasmid_dfire < 0),
                                                 (ch_.d_occupancy > 0) & (ch_.plasmid_dfire < 0),
                                                 (ch_.d_occupancy < 0) & (ch_.plasmid_dfire > 0))))
    for lab, d, col in (("FIRE (all peaks)", g, "fire_follows"),
                        ("footprint occupancy (changed peaks)", ch_, "footprint_follows")):
        kk = int(d[col].sum())
        bt = stats.binomtest(kk, len(d), 0.5)
        S.add("i", f"{grp} {lab}: follows / opposes", f"{grp} ({len(d)}): {kk} / {len(d) - kk}", n=len(d))
        S.add("i", f"{grp} {lab}: binomial P", f"P = {fmt_p(bt.pvalue)}", value=bt.pvalue,
              test="two-sided exact binomial vs 50%")
m.to_csv(OUT / "motif_footprint_calls.tsv", sep="\t", index=False, float_format="%.6g")

S.write()
