"""Supplementary Fig. 4 a: plasmid Fiber-seq library optimisation.

Left: +SV40 / -SV40 full-length read ratio per construct before and after transfection into HEK293T (lines join one
construct; bars, medians). Middle: nucleosomes per read on +SV40 and -SV40 constructs after transfection (1-nucleosome
bins; each group sums to 100%). Right: share of aligned reads on the plasmids vs the host genome after a short (2 h)
and a long (5 day) PlasmidSafe digest (two different libraries). Run statistics.py first.
Inputs  output/supplementary_figure/library_sv40_yield.tsv, data/library_nucleosomes.tsv, data/library_plasmidsafe.tsv,
        output/supplementary_figure/statistics.tsv
Output  output/supplementary_figure/suppa.pdf / .png
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, key_box, open_axes, overlay, save  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
C, INK = COLORS, COLORS["ink"]
st = pd.read_csv(OUTPUT / "supplementary_figure/statistics.tsv", sep="\t").set_index("key").printed
X0, Y0 = 66, 80                               # top-left of this file on the final page, in points
fig = figure(350, 116)
ov = overlay(fig, X0, Y0)
T = lambda x, y, s, size=5.5, **kw: ov.text(x, y, s, fontsize=size, color=INK, va="baseline", **kw)
T(76.0, 90.1, "Plasmid Fiber-seq library optimization", fontweight="bold")

# left: SV40 increases plasmid yield
y = pd.read_csv(OUTPUT / "supplementary_figure/library_sv40_yield.tsv", sep="\t")
ax = axes_at(fig, 92 - X0, 119.37 - Y0, 92, 58)
for r in y.itertuples():
    ax.plot([0, 1], [r.ratio_before, r.ratio_after], color="#bdbdbd", lw=0.4, zorder=1)
ax.scatter(np.repeat([0, 1], len(y)), np.r_[y.ratio_before, y.ratio_after], s=2.23 ** 2, color=C["four_allele"],
           lw=0, zorder=3)
for x, v in ((0, y.ratio_before.median()), (1, y.ratio_after.median())):
    ax.plot([x - 0.18, x + 0.18], [v, v], color=INK, lw=0.9, zorder=2)
ax.set_yscale("log")
ax.set_ylim(0.8, 24.1)
ax.set_xlim(-0.5, 1.5)
ax.set_yticks([1, 2, 5, 10, 20], ["1", "2", "5", "10", "20"])
ax.minorticks_off()
ax.set_xticks([0, 1], ["Before\ntransfection", "After\ntransfection"])
open_axes(ax, ylabel="+SV40 / −SV40 reads")
T(95.7, 125.1, st["constructs"], 5)
T(95.7, 130.7, st["SV40 yield Wilcoxon P"], 5)
T(138.0, 101.2, "SV40 origin/early promoter", ha="center")
T(138.0, 108.2, "increases plasmid yield", ha="center")

# middle: SV40 increases chromatinisation
nuc = pd.read_csv(DATA / "library_nucleosomes.tsv", sep="\t")
ax = axes_at(fig, 214 - X0, 119.37 - Y0, 92, 58)
for sv, col in (("minus", C["minus_sv40"]), ("plus", C["plus_sv40"])):
    g = nuc[nuc.sv40 == sv]
    ax.bar(g.nucleosomes_per_read, 100 * g.reads / g.reads.sum(), width=1, color=col, alpha=0.75, lw=0)
ax.set_xlim(-1, 47)
ax.set_ylim(0, 14.02)
ax.set_xticks([0, 10, 20, 30, 40])
ax.set_yticks([0, 5, 10])
open_axes(ax, xlabel="Nucleosomes per read", ylabel="Reads (%)")
key_box(ov, 228.64, 117.05, 307.84, 130.87, lw=0.4)
for k, (sv, col) in enumerate((("minus", C["minus_sv40"]), ("plus", C["plus_sv40"]))):
    yk = 118.9 + 6.2 * k
    ov.add_patch(Rectangle((230.6, yk), 5, 3.5, fc=col, alpha=0.75, ec="none"))
    T(237.1, yk + 3.1, f"{'−' if sv == 'minus' else '+'}SV40 ({st[f'{sv} SV40 reads with < 3 nucleosomes']} < 3 "
      "nucleosomes)", 5)
T(260.0, 101.2, "SV40 origin/early promoter", ha="center")
T(260.0, 108.2, "increases chromatinization", ha="center")

# right: a longer PlasmidSafe digest removes genomic DNA
ps = pd.read_csv(DATA / "library_plasmidsafe.tsv", sep="\t")
ax = axes_at(fig, 336 - X0, 119.37 - Y0, 76, 58)
for x0, r in zip((8.64, 43.18), ps.itertuples()):
    tot = r.plasmid_reads + r.genomic_reads
    for dx, v, col in ((0, r.plasmid_reads, C["plasmid"]), (12.43, r.genomic_reads, C["hprc"])):
        pct = 100 * v / tot
        ax.add_patch(Rectangle((x0 + dx, 0), 11.74, pct, fc=col, ec="none"))
        ax.text(x0 + dx + 5.87, pct + 2, f"{pct:.0f}", ha="center", va="bottom", fontsize=5, color=INK)
ax.set_xlim(0, 76)
ax.set_ylim(0, 118)
ax.set_xticks([20.75, 55.27], ["Short digest\n(2 h)", "Long digest\n(5 days)"])
ax.set_yticks([0, 50, 100])
open_axes(ax, ylabel="Reads (%)")
key_box(ov, 344.61, 110.09, 403.39, 117.75, lw=0.4)
for x, lab, col in ((346.11, "Plasmid", C["plasmid"]), (374.89, "Genomic", C["hprc"])):
    ov.add_patch(Rectangle((x, 111.71), 5, 3.5, fc=col, ec="none"))
    T(x + 7, 115.1, lab, 5)
T(374.0, 101.2, "Longer PlasmidSafe digest", ha="center")
T(374.0, 108.2, "removes genomic DNA", ha="center")

save(fig, "supplementary_figure", "suppa")
