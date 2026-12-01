"""Supplementary Fig. 4 e: reads with FIRE (%) on the less and the more accessible HPRC allele of each peak, in HPRC
(genomic), on the plasmid and at the endogenous locus in HEK293T, for the HEK293T-comparable peaks (top: informative,
n = 134; bottom: non-informative, n = 252). Thin lines, one peak (raster); vertical bars, interquartile range;
thick lines join the medians. The more accessible allele is the one with the higher HPRC FIRE share.
Run statistics.py first.
Inputs  output/supplementary_figure/hek293t_calls.tsv, main_figure/data/peaks.tsv
Output  output/supplementary_figure/suppe.pdf / .png
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, key_box, open_axes, overlay, save  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK = COLORS["ink"]
ASSAYS = {"hprc": (COLORS["hprc"], -0.09, "HPRC"), "plasmid": (COLORS["plasmid"], 0.09, "Plasmid"),
          "hek293t": (COLORS["hek293t"], 0.0, "HEK293T (endogenous)")}

c = pd.read_csv(OUTPUT / "supplementary_figure/hek293t_calls.tsv", sep="\t").set_index("peak")
pk = pd.read_csv(ROOT / "main_figure/data/peaks.tsv", sep="\t").set_index("peak").loc[c.index]
share = {"hprc": (pk.genomic_fire_driver, pk.genomic_fire_nondriver),
         "plasmid": (pk.plasmid_fire_reads_driver / pk.plasmid_reads_driver,
                     pk.plasmid_fire_reads_nondriver / pk.plasmid_reads_nondriver),
         "hek293t": (c.hek293t_fire_reads_driver / c.hek293t_reads_driver,
                     c.hek293t_fire_reads_nondriver / c.hek293t_reads_nondriver)}
driver_more = pk.genomic_fire_driver > pk.genomic_fire_nondriver
for a, (d, o) in share.items():
    c[f"{a}_more"] = 100 * np.where(driver_more, d, o)
    c[f"{a}_less"] = 100 * np.where(driver_more, o, d)

X0, Y0 = 300, 200
fig = figure(132, 272)
ov = overlay(fig, X0, Y0)
T = lambda x, y, s, size=5.5, **kw: ov.text(x, y, s, fontsize=size, color=INK, va="baseline", **kw)
for k, (inf, title, sub) in enumerate(((True, "Informative", "≥1 allele accessible"),
                                       (False, "Non-informative", "All alleles inaccessible"))):
    g = c[c.informative == inf]
    top = 223.35 + 136.9 * k
    ax = axes_at(fig, 333.83 - X0, top - Y0, 92, 92)
    alpha = float(np.clip(12 / len(g), 0.05, 0.4))
    for a, (col, dx, _) in ASSAYS.items():
        ax.add_collection(LineCollection([[(0, lo), (1, hi)] for lo, hi in zip(g[f"{a}_less"], g[f"{a}_more"])],
                                         colors=col, linewidths=0.3, alpha=alpha, zorder=1, rasterized=True))
    for a, (col, dx, _) in ASSAYS.items():
        q = {e: g[f"{a}_{e}"].quantile([0.25, 0.5, 0.75]).to_numpy() for e in ("less", "more")}
        for x, e in ((0, "less"), (1, "more")):
            ax.plot([x + dx] * 2, [q[e][0], q[e][2]], color=col, lw=0.75, zorder=3, solid_capstyle="butt")
        ax.plot([dx, 1 + dx], [q["less"][1], q["more"][1]], color=col, lw=1.5, zorder=4, solid_capstyle="round")
    ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 50, 100])
    ax.set_xticks([0, 1], ["Less", "More"])
    open_axes(ax, xlabel="Allele accessibility in HPRC" if k else None, ylabel="Reads with FIRE (%)")
    T(379.83, top - 9.25, title, ha="center", fontweight="bold")
    T(379.83, top - 3.0, f"{sub}, n = {len(g)} loci", ha="center")
key_box(ov, 346.23, 329.0, 412.69, 343.85)
for (a, (col, _, lab)), (x, y) in zip(ASSAYS.items(), ((348.98, 332.85), (375.44, 332.85), (348.98, 339.05))):
    ov.plot([x, x + 6], [y, y], color=col, lw=1.5)
    T(x + 7.8, y + 1.75, lab, 5)

save(fig, "supplementary_figure", "suppe")
