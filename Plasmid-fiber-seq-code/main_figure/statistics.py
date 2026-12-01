"""Fig. 4 statistics, recomputed from the read counts in data/.

1. Accessible allele (panel a): for each natural allele, reads covering both the inserted peak and a length-matched
   backbone window (luciferase, tile L08) are tested with a one-sided exact McNemar test (FIRE on the insert only vs
   on the backbone only); Benjamini-Hochberg over the 4,358 natural alleles; accessible = q < 0.05.
   Informative peak = at least one of its two natural alleles accessible.
2. Allelic difference (panels a, b): two-sided Fisher exact test on FIRE / no-FIRE reads of the driver vs non-driver
   natural allele; Benjamini-Hochberg over all 2,179 peaks; significant = q < 0.05.
3. Panel b: Spearman correlation of genomic vs plasmid dFIRE over the informative peaks; 95% CI from 10,000 peak
   bootstraps (seed 1).
4. Panel c: four-allele peaks with >= 150 reads on all four alleles, restricted to informative peaks; dFIRE = effect
   of the driver variant on each haplotype; Pearson r with a 10,000-peak bootstrap CI (seed 1).
Inputs  data/peaks.tsv, data/four_allele_peaks.tsv
Outputs output/main_figure/statistics.tsv, peak_calls.tsv, four_allele_calls.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import OUTPUT, Stats, bh  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
Q, N_BOOT, MIN_READS = 0.05, 10_000, 150
S = Stats("main_figure")

# ---------------------------------------------------------------- design (panel a)
pk = pd.read_csv(DATA / "peaks.tsv", sep="\t")
n2, n4 = (pk.alleles_designed == 2).sum(), (pk.alleles_designed == 4).sum()
S.add("a", "consensus peaks", f"{len(pk):,}")
S.add("a", "plasmid alleles", f"{pk.alleles_designed.sum():,}")
S.add("a", "peaks differing only at the driver variant", f"{n2:,}")
S.add("a", "peaks differing at driver and 1+ variants", f"{n4:,}")

# ---------------------------------------------------------------- 1. accessible alleles, informative peaks
p_acc = {}
for hap in ("driver", "nondriver"):
    b, c = pk[f"{hap}_insert_only_fire"], pk[f"{hap}_backbone_only_fire"]
    p_acc[hap] = np.array([stats.binomtest(x, x + y, 0.5, alternative="greater").pvalue if x + y else 1.0
                           for x, y in zip(b, c)])
q_acc = bh(np.concatenate([p_acc["driver"], p_acc["nondriver"]]))
pk["accessible_driver"], pk["accessible_nondriver"] = q_acc[:len(pk)] < Q, q_acc[len(pk):] < Q
pk["informative"] = pk.accessible_driver | pk.accessible_nondriver
S.add("a", "informative peaks (>=1 allele accessible)", f"{pk.informative.sum():,}", n=2 * len(pk),
      test="one-sided exact McNemar vs backbone, BH over natural alleles, q < 0.05")
S.add("a", "non-informative peaks", f"{(~pk.informative).sum():,}")

# ---------------------------------------------------------------- 2. allelic difference
fd, rd = pk.plasmid_fire_reads_driver, pk.plasmid_reads_driver
fo, ro = pk.plasmid_fire_reads_nondriver, pk.plasmid_reads_nondriver
pk["fisher_p"] = [stats.fisher_exact([[a, b - a], [c, d - c]])[1] for a, b, c, d in zip(fd, rd, fo, ro)]
pk["fisher_q"] = bh(pk.fisher_p)
pk["significant"] = pk.fisher_q < Q
# rounded to the precision of the inputs (genomic shares have 4 decimals), so equal values rank as ties
pk["plasmid_dfire"] = (fd / rd - fo / ro).round(6)
pk["genomic_dfire"] = (pk.genomic_fire_driver - pk.genomic_fire_nondriver).round(4)
inf = pk[pk.informative]
test = "two-sided Fisher exact, BH over 2,179 peaks, q < 0.05"
S.add("a", "informative: increases FIRE", (inf.significant & (inf.plasmid_dfire > 0)).sum(), test=test)
S.add("a", "informative: no significant change", (~inf.significant).sum(), test=test)
S.add("a", "informative: decreases FIRE", (inf.significant & (inf.plasmid_dfire < 0)).sum(), test=test)

# ---------------------------------------------------------------- 3. panel b
x, y = inf.genomic_dfire.to_numpy(), inf.plasmid_dfire.to_numpy()
rho, p = stats.spearmanr(x, y)
rng = np.random.default_rng(1)
boot = [stats.spearmanr(x[i], y[i])[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(N_BOOT))]
lo, hi = np.percentile(boot, [2.5, 97.5])
S.add("b", "n peaks", len(inf))
S.add("b", "Spearman rho", f"{rho:.2f}", value=rho, n=len(inf), test="Spearman")
S.add("b", "Spearman rho 95% CI (legend)", f"[{lo:.3f}, {hi:.3f}]", test="10,000 peak bootstraps, seed 1")
S.add("b", "Spearman P (legend)", f"{p:.1e}", value=p)

# ---------------------------------------------------------------- 4. panel c
fa = pd.read_csv(DATA / "four_allele_peaks.tsv", sep="\t")
share = {c: fa[f"fire_reads_{c}"] / fa[f"reads_{c}"].replace(0, np.nan)
         for c in ("driver_hap_plus", "driver_hap_minus", "nondriver_hap_plus", "nondriver_hap_minus")}
fa["dfire_driver_hap"] = share["driver_hap_plus"] - share["driver_hap_minus"]
fa["dfire_nondriver_hap"] = share["nondriver_hap_plus"] - share["nondriver_hap_minus"]
fa["min_reads"] = fa.filter(regex="^reads_").min(axis=1)
fa["informative"] = fa.peak.map(pk.set_index("peak").informative)
fa["plotted"] = (fa.min_reads >= MIN_READS) & fa.informative
c = fa[fa.plotted]
S.add("c", "four-allele peaks designed", len(fa))
S.add("c", f"with >= {MIN_READS} reads on all four alleles", (fa.min_reads >= MIN_READS).sum())
S.add("c", "n peaks (informative)", len(c))
x, y = c.dfire_driver_hap.to_numpy(), c.dfire_nondriver_hap.to_numpy()
r, p = stats.pearsonr(x, y)
idx = np.random.default_rng(1).integers(0, len(x), (N_BOOT, len(x)))
lo, hi = np.percentile([np.corrcoef(x[i], y[i])[0, 1] for i in idx], [2.5, 97.5])
S.add("c", "Pearson r", f"{r:.2f}", value=r, n=len(c), test="Pearson")
S.add("c", "Pearson r 95% CI (legend)", f"[{lo:.3f}, {hi:.3f}]", test="10,000 peak bootstraps, seed 1")
S.add("c", "Pearson P (legend)", f"{p:.1e}", value=p)

S.write()
pk.to_csv(OUTPUT / "main_figure/peak_calls.tsv", sep="\t", index=False, float_format="%.6g")
fa.to_csv(OUTPUT / "main_figure/four_allele_calls.tsv", sep="\t", index=False, float_format="%.6g")
