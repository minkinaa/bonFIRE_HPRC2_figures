#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 1.2: the HPRC design table, restricted to the loci in the plasmid library.

Inputs  plasmid_constructs_ge50bp.tsv (HPRC side), output/realign/refs/allele_index.tsv (library alleles)
Outputs output/figA/stage1/1_2_design_table.tsv   (every number quoted in the log for step 1.2)
        output/figA/stage1/1_2_design_loci.tsv    (one row per library locus: beta, clade activities, haplotypes)
        output/walkthrough/08_figA_hprc_effects.png (slide)
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/figA/stage1"
D, O = "driver_bg_with", "outgroup_bg_without"
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#6B6A66"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"]})

t = pd.read_csv(ROOT / "plasmid_constructs_ge50bp.tsv", sep="\t")
ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
res = [("table rows", len(t)), ("table loci", t.peak_id.nunique()), ("library alleles", len(ix)),
       ("library loci", ix.peak_id.nunique()), ("library loci found in table", len(set(ix.peak_id) & set(t.peak_id)))]
n_ol = ix.groupby("peak_id").size()
res += [(f"library loci with {k} oligos", int(v)) for k, v in n_ol.value_counts().sort_index().items()]
has_nat = ix[ix.role.isin([D, O])].groupby("peak_id").role.nunique() == 2
nat = has_nat[has_nat].index
res += [("library loci with both natural alleles", len(nat)),
        ("library loci missing a natural allele", int((~ix.peak_id.drop_duplicates().isin(nat)).sum()))]

L = t[t.peak_id.isin(nat)]
g = lambda c: L.pivot(index="peak_id", columns="role", values=c)
act, nh = g("source_act_mean"), g("source_n_haps")
loc = pd.DataFrame({"driver_beta": L.drop_duplicates("peak_id").set_index("peak_id").driver_beta,
                    "act_driver": act[D], "act_outgroup": act[O], "nhap_driver": nh[D], "nhap_outgroup": nh[O]})
loc["hprc_dfire"] = loc.act_driver - loc.act_outgroup      # HPRC ΔFIRE (Figure A x axis; user 2026-09-30)
loc["beta_minus_dfire"] = loc.driver_beta - loc.hprc_dfire
loc["n_oligos"] = n_ol.reindex(loc.index)
loc["blocklisted"] = ix.groupby("peak_id").blocklisted.any().reindex(loc.index)
loc.round(5).to_csv(OUT / "1_2_design_loci.tsv", sep="\t")

b, da = loc.driver_beta, loc.hprc_dfire
res += [("beta > 0", int((b > 0).sum())), ("beta < 0", int((b < 0).sum())),
        ("min |beta|", round(b.abs().min(), 4)), ("median |beta|", round(b.abs().median(), 4)),
        ("loci |beta| < 0.05", int((b.abs() < 0.05).sum())),
        ("Pearson beta vs HPRC dFIRE", round(np.corrcoef(b, da)[0, 1], 4)),
        ("SD of beta - HPRC dFIRE", round(loc.beta_minus_dfire.std(), 4)),
        ("loci |beta - HPRC dFIRE| > 0.05", int((loc.beta_minus_dfire.abs() > 0.05).sum())),
        ("loci sign(beta) != sign(HPRC dFIRE)", int((np.sign(b) != np.sign(da)).sum())),
        ("min |HPRC dFIRE|", round(da.abs().min(), 4)), ("loci |HPRC dFIRE| < 0.04", int((da.abs() < 0.04).sum())),
        ("HPRC dFIRE > 0", int((da > 0).sum())), ("HPRC dFIRE < 0", int((da < 0).sum())),
        ("median |HPRC dFIRE|", round(da.abs().median(), 4)),
        ("HPRC dFIRE 5th / 95th percentile", f"{da.quantile(.05):.4f} / {da.quantile(.95):.4f}"),
        ("median driver-clade haplotypes", float(loc.nhap_driver.median())),
        ("median outgroup-clade haplotypes", float(loc.nhap_outgroup.median())),
        ("loci with < 3 driver-clade haplotypes", int((loc.nhap_driver < 3).sum())),
        ("loci driver act == 0", int((loc.act_driver == 0).sum())),
        ("loci outgroup act == 0", int((loc.act_outgroup == 0).sum()))]
for k, a in [("driver", loc.act_driver), ("outgroup", loc.act_outgroup)]:
    res += [(f"act_{k} median", round(a.median(), 4)), (f"act_{k} max", round(a.max(), 4))]
big = loc.beta_minus_dfire.abs() > 0.05
res += [("median driver haplotypes, loci |beta - HPRC dFIRE| > 0.05", float(loc.nhap_driver[big].median()))]
pd.DataFrame(res, columns=["quantity", "value"]).to_csv(OUT / "1_2_design_table.tsv", sep="\t", index=False)
print(pd.DataFrame(res, columns=["quantity", "value"]).to_string(index=False))

# ---------------------------------------------------------------- slide (a: HPRC ΔFIRE; b: driver_beta vs HPRC ΔFIRE)
pos, neg = da > 0, da < 0
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.33, 6.8), dpi=300)
bins = np.arange(-0.8, 0.81, 0.02)
a1.hist(da[pos], bins=bins, color=BLUE, label=f"driver more open (n = {pos.sum():,})")
a1.hist(da[neg], bins=bins, color=ORANGE, label=f"driver more closed (n = {neg.sum():,})")
small = (da.abs() < 0.04).sum()
a1.annotate(f"{small} loci with\n|ΔFIRE| < 0.04", xy=(0, 5), xytext=(-0.78, 120),
            fontsize=13, color=GREY, arrowprops=dict(arrowstyle="->", color=GREY))
a1.set_xlabel("HPRC ΔFIRE", fontsize=15); a1.set_ylabel("Loci", fontsize=15)
a1.set_title(f"a  HPRC ΔFIRE ({len(loc):,} loci)", loc="left", fontsize=16)
a1.legend(frameon=False, fontsize=12, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
a2.scatter(da[~big], b[~big], s=5, color=GREY, alpha=0.5, lw=0, label=f"|β − ΔFIRE| ≤ 0.05 (n = {(~big).sum():,})")
sc = a2.scatter(da[big], b[big], s=28, c=np.minimum(loc.nhap_driver[big], 10), cmap="viridis", vmin=1, vmax=10,
                edgecolor="k", lw=0.4, label=f"|β − ΔFIRE| > 0.05 (n = {big.sum()})")
lim = [-0.8, 0.8]
a2.plot(lim, lim, color="k", lw=0.8, ls="--"); a2.set_xlim(lim); a2.set_ylim(lim)
a2.set_xlabel("HPRC ΔFIRE", fontsize=15); a2.set_ylabel("driver_beta", fontsize=15)
a2.set_title(f"b  driver_beta vs HPRC ΔFIRE (r = {np.corrcoef(b, da)[0, 1]:.3f})", loc="left", fontsize=16)
cb = fig.colorbar(sc, ax=a2, pad=0.01); cb.set_label("Driver-clade haplotypes (≥ 10 capped)", fontsize=12)
a2.legend(frameon=False, fontsize=12, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, markerscale=1.5)
for a in (a1, a2):
    a.tick_params(labelsize=12); a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(ROOT / "output/walkthrough/08_figA_hprc_effects.png", facecolor="white")
