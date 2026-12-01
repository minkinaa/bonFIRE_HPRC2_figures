"""Fig. 4b: genomic vs plasmid dFIRE (driver - non-driver haplotype) at the 718 informative peaks.

Filled = significant allelic difference on the plasmid (Fisher, BH q < 0.05), open = not significant. The two
peaks shown in panels d and e are outlined in orange. Run statistics.py first.
Inputs  output/main_figure/peak_calls.tsv, output/main_figure/statistics.tsv
Output  output/main_figure/fig4b.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, overlay, pill, save  # noqa: E402

EXAMPLES = {"d": "chr2_130366087_130366267", "e": "chr12_9266379_9266604"}
TEAL, INK = COLORS["informative"], COLORS["ink"]

pk = pd.read_csv(OUTPUT / "main_figure/peak_calls.tsv", sep="\t").set_index("peak")
st = pd.read_csv(OUTPUT / "main_figure/statistics.tsv", sep="\t").set_index("key")
inf = pk[pk.informative]

# page geometry of the final figure, in points from the top-left of the page
X0, Y0 = 94, 230                      # top-left corner of this panel's file
fig = figure(192, 196)
ax = axes_at(fig, 128.92 - X0, 247.48 - Y0, 150, 150)
ov = overlay(fig, X0, Y0)

ax.axhline(0, color=COLORS["zero"], lw=0.4, zorder=0)
ax.axvline(0, color=COLORS["zero"], lw=0.4, zorder=0)
ns, sig = inf[~inf.significant], inf[inf.significant]
ax.scatter(ns.genomic_dfire, ns.plasmid_dfire, s=2.12 ** 2, fc="none", ec=TEAL, lw=0.4, zorder=2)
ax.scatter(sig.genomic_dfire, sig.plasmid_dfire, s=2.12 ** 2, fc=TEAL, ec="none", zorder=3)
ex = pk.loc[list(EXAMPLES.values())]
ax.scatter(ex.genomic_dfire, ex.plasmid_dfire, s=3.0 ** 2, fc=COLORS["driver"], ec=INK, lw=0.5, zorder=4)
for v in ("x", "y"):
    getattr(ax, f"set_{v}lim")(-0.7, 0.7)
    getattr(ax, f"set_{v}ticks")([-0.6, -0.3, 0, 0.3, 0.6], ["−0.6", "−0.3", "0.0", "0.3", "0.6"])

# labels, key and header as placed in the final figure
ov.text(203.92, 415.0, "Genomic ΔFIRE", ha="center", va="baseline")
ov.text(203.92, 420.6, "(driver − non-driver haplotype)", ha="center", va="baseline")
for x, s in ((104.5, "Plasmid ΔFIRE"), (110.2, "(driver − non-driver haplotype)")):
    ov.text(x, 322.48, s, rotation=90, rotation_mode="anchor", ha="center", va="baseline")
ov.text(134.3, 259.3, f"Spearman ρ = {st.at['Spearman rho', 'printed']}", va="baseline")
for lab, (tx, ty, line) in {"d": (259.3, 281.5, ((261.63, 281.17), (263.81, 289.32))),
                            "e": (133.9, 370.8, ((136.65, 366.74), (141.09, 359.06)))}.items():
    ov.text(tx, ty, lab, va="baseline")
    ov.plot(*zip(*line), color=INK, lw=0.4)

from matplotlib.patches import FancyBboxPatch  # noqa: E402
ov.add_patch(FancyBboxPatch((221.92, 362.88), 49.5, 29.6, boxstyle="round,pad=0,rounding_size=2",
                            fc="#f8fafc", ec="#cbd5e1", lw=0.5))
ov.text(246.67, 371.0, "Plasmid ΔFIRE", ha="center", va="baseline", fontsize=5.5, fontweight="bold", color="#13293d")
ov.plot([225.12, 268.22], [372.88, 372.88], color="#cbd5e1", lw=0.45)
ov.scatter([227.72], [378.6], s=2.12 ** 2, fc=TEAL, ec="none")
ov.scatter([227.72], [386.28], s=2.12 ** 2, fc="white", ec=TEAL, lw=0.4)
ov.text(232.1, 380.9, "Significant", va="baseline", fontsize=5, color="#1e293b")
ov.text(232.1, 388.6, "Not significant", va="baseline", fontsize=5, color="#1e293b")
pill(ov, 178.0, 234.74, 229.85, 244.22, f"Informative ({int(st.at['n peaks', 'printed']):,})", TEAL)

save(fig, "main_figure", "fig4b")
