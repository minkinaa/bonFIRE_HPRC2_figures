"""Fig. 4c: effect of the driver variant (with - without) on the driver vs the non-driver haplotype, at the 170
informative four-allele peaks (>= 150 reads on all four alleles). Dashed line, identity. Run statistics.py first.
Inputs  output/main_figure/four_allele_calls.tsv, output/main_figure/statistics.tsv
Output  output/main_figure/fig4c.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, overlay, pill, save  # noqa: E402

fa = pd.read_csv(OUTPUT / "main_figure/four_allele_calls.tsv", sep="\t")
st = pd.read_csv(OUTPUT / "main_figure/statistics.tsv", sep="\t").set_index("key")
c = fa[fa.plotted]

X0, Y0 = 323, 230                     # top-left corner of this panel's file, in final-page points
fig = figure(192, 196)
ax = axes_at(fig, 357.95 - X0, 247.48 - Y0, 150, 150)
ov = overlay(fig, X0, Y0)

ax.axhline(0, color=COLORS["zero"], lw=0.4, zorder=0)
ax.axvline(0, color=COLORS["zero"], lw=0.4, zorder=0)
ax.plot([-0.7, 0.7], [-0.7, 0.7], color=COLORS["ink"], lw=0.5, dashes=(1.5, 1), zorder=1)
ax.scatter(c.dfire_driver_hap, c.dfire_nondriver_hap, s=2.12 ** 2, fc=COLORS["four_allele"], ec="none", zorder=2)
for v in ("x", "y"):
    getattr(ax, f"set_{v}lim")(-0.7, 0.7)
    getattr(ax, f"set_{v}ticks")([-0.6, -0.3, 0, 0.3, 0.6], ["−0.6", "−0.3", "0.0", "0.3", "0.6"])

ov.text(432.95, 414.4, "Plasmid ΔFIRE, driver haplotype", ha="center", va="baseline")
ov.text(432.95, 420.6, "(with − without driver variant)", ha="center", va="baseline")
for x, s in ((333.0, "Plasmid ΔFIRE, non-driver haplotype"), (339.2, "(with − without driver variant)")):
    ov.text(x, 322.48, s, rotation=90, rotation_mode="anchor", ha="center", va="baseline")
ov.text(363.3, 259.3, f"Pearson r = {st.at['Pearson r', 'printed']}", va="baseline")
pill(ov, 365.59, 234.75, 500.31, 244.22,
     f"Informative, differ at driver & 1+ variants ({int(st.at['n peaks (informative)', 'printed'])})",
     COLORS["informative"])

save(fig, "main_figure", "fig4c")
