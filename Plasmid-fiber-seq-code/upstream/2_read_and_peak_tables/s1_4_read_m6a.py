#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 1.4: the per-read m6A table (read filters come from here).

Input   output/qc/m6a/plasmid.reads.tsv.gz (scripts/qc/per_read_m6a.py: one row per primary or unmapped record of
        output/realign/plasmid.alleles.fire.bam; m6A = jasmine calls with ML >= 125 on A+T)
Checks  row count vs the realignment ledger (7,411,532 plasmid reads - 317 dropped), duplicate names, status and
        structure counts vs ANALYSIS_LOG Foundation, m6A/AT range; share of reads each core read filter keeps.
Outputs output/figA/stage1/1_4_read_m6a.tsv, output/walkthrough/09_figA_read_m6a.png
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
LO, HI = 0.02, 0.3
KEEP_XS = ["full_intact", "full_defect", "partial_insert"]
BLUE, GREY = "#0072B2", "#6B6A66"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"]})

r = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                usecols=["read_name", "read_len", "n_at", "n_m6a", "n_m6a_any_ml", "structure", "status", "allele"])
res = [("rows", len(r)), ("expected rows (7,411,532 - 317 dropped)", 7_411_532 - 317),
       ("duplicate read names", int(r.read_name.duplicated().sum())),
       ("reads n_m6a != n_m6a_any_ml (calls below ML 125)", int((r.n_m6a != r.n_m6a_any_ml).sum())),
       ("reads with n_at == 0", int((r.n_at == 0).sum()))]
res += [(f"status {k}", int(v)) for k, v in r.status.replace("", "(none)").value_counts().items()]
a = r[r.status == "assigned"]
res += [(f"assigned, structure {k}", int(v)) for k, v in a.structure.value_counts().items()]
res += [("assigned reads with empty allele", int((a.allele == "").sum()))]

k = a[a.structure.isin(KEEP_XS)].copy()
k["m6a"] = k.n_m6a / k.n_at
res += [("assigned, insert-covering structures (core)", len(k)),
        ("m6A/AT min / median / max", f"{k.m6a.min():.4f} / {k.m6a.median():.4f} / {k.m6a.max():.4f}"),
        ("m6A/AT == 0", int((k.m6a == 0).sum())),
        ("m6A/AT < 0.02 (removed)", int((k.m6a < LO).sum())),
        ("m6A/AT > 0.3 (removed)", int((k.m6a > HI).sum())),
        ("m6A/AT in 0.02-0.3 (kept)", int(k.m6a.between(LO, HI).sum())),
        ("share kept", round(k.m6a.between(LO, HI).mean(), 4))]
for s in KEEP_XS:
    x = k[k.structure == s]
    res += [(f"share kept, {s}", round(x.m6a.between(LO, HI).mean(), 4)),
            (f"median m6A/AT, {s}", round(x.m6a.median(), 4))]
tab = pd.DataFrame(res, columns=["quantity", "value"])
tab.to_csv(OUT / "1_4_read_m6a.tsv", sep="\t", index=False)
print(tab.to_string(index=False))

# ---------------------------------------------------------------- slide
fig, ax = plt.subplots(figsize=(13.33, 6.4), dpi=300)
bins = np.linspace(0, 0.84, 169)
kept = k.m6a.between(LO, HI)
ax.hist(k.m6a[kept], bins=bins, color=BLUE, label=f"kept, m6A/AT 0.02–0.3 (n = {kept.sum():,})")
ax.hist(k.m6a[~kept], bins=bins, color=GREY, label=f"removed (n = {(~kept).sum():,})")
for v in (LO, HI):
    ax.axvline(v, color="k", lw=0.8, ls="--")
ax.set_yscale("log")
ax.set_xlabel("m6A per A/T", fontsize=15); ax.set_ylabel("Reads (log scale)", fontsize=15)
ax.set_title(f"Assigned plasmid reads covering the insert (n = {len(k):,})", loc="left", fontsize=16)
ax.legend(frameon=False, fontsize=13, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
ax.tick_params(labelsize=12); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(ROOT / "output/walkthrough/09_figA_read_m6a.png", facecolor="white")
