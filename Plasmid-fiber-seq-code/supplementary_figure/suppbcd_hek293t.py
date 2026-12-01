"""Supplementary Fig. X b-d: allelic differences at the endogenous loci in HEK293T.

b  Share of informative and non-informative peaks that can be compared in HEK293T (both natural alleles present,
   >= 10 reads each).
c  Informative peaks: does HEK293T dFIRE have the plasmid's sign? Non-informative peaks: no effect in either
   (effect = BH q < 0.05 and |dFIRE| >= 0.05).
d  Plasmid vs HEK293T dFIRE (driver - non-driver allele); coloured as in c (grey = no); dotted line, identity.
Run statistics.py first.
Inputs  output/supplementary_figure/hek293t_calls.tsv, statistics.tsv
Output  output/supplementary_figure/suppbcd.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Polygon, Rectangle, Wedge

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, open_axes, overlay, save  # noqa: E402

INK, HEK, NO = COLORS["ink"], COLORS["hek293t"], "#a6a6a6"
c = pd.read_csv(OUTPUT / "supplementary_figure/hek293t_calls.tsv", sep="\t")
st = pd.read_csv(OUTPUT / "supplementary_figure/statistics.tsv", sep="\t").set_index("key").printed

X0, Y0 = 60, 200
fig = figure(252, 272)
ov = overlay(fig, X0, Y0)
T = lambda x, y, s, size=5, **kw: ov.text(x, y, s, fontsize=size, va="baseline", **{"color": INK, **kw})


def arrow(x, y0, y1, lw, head):
    ov.plot([x, x], [y0, y1 - head], color=HEK, lw=lw)
    ov.add_patch(Polygon([(x - head / 2, y1 - head), (x + head / 2, y1 - head), (x, y1)], fc=HEK, ec=HEK, lw=lw))


for k, (lab, inf, title, sub, question) in enumerate(
        (("informative", True, "Informative", "≥1 allele accessible", "Same ΔFIRE direction?"),
         ("non-informative", False, "Non-informative", "All alleles inaccessible", "No ΔFIRE effect in either?"))):
    xc = 137.83 + 122 * k
    g = c[c.informative == inf]
    n_comp, n_tot = (int(v.replace(",", "")) for v in st[f"{lab}: comparable in HEK293T"].split(" / "))
    # b: donut
    T(xc, 214.1, title, 5.5, ha="center", fontweight="bold")
    T(xc, 220.3, sub, 5.5, ha="center")
    ov.add_patch(Wedge((xc, 243.96), 21.62, 0, 360, width=21.62 * 0.34, fc="white", ec="#bdbdbd", lw=0.4))
    ov.add_patch(Wedge((xc, 243.96), 21.62, -90, -90 + 360 * n_comp / n_tot, width=21.62 * 0.34, fc=HEK,
                       ec="#bdbdbd", lw=0.4))
    T(xc, 243.6, st[f"{lab}: comparable %"], 6, ha="center", fontweight="bold", color=HEK)
    T(xc, 249.9, st[f"{lab}: comparable in HEK293T"], ha="center")
    T(xc, 274.6, "comparable in HEK293T", ha="center", color=HEK)
    arrow(xc, 279.07, 286.87, 0.6, 1.6)
    # c: stacked bar
    x0, w = 91.83 + 122 * k, 92.0
    yes = int(g.agree.sum())
    T(x0 + w / 2, 296.7, f"{question} {len(g)} loci", ha="center")
    ov.add_patch(Rectangle((x0, 300.62), w * yes / len(g), 14.74, fc=HEK, ec="white", lw=0.4))
    ov.add_patch(Rectangle((x0 + w * yes / len(g), 300.62), w * (1 - yes / len(g)), 14.74, fc="#e3e3e3", ec="white",
                           lw=0.4))
    xm = x0 + w * yes / len(g) / 2
    T(xm, 307.0, "Yes", ha="center", color="white")
    T(xm, 312.8, st[f"{lab}: yes"], ha="center", color="white")
    T(x0 + w, 321.3, f"No: {st[f'{lab}: no']}", ha="right")
    arrow(xc, 329.55, 351.55, 0.7, 2.16)
    # d: scatter
    ax = axes_at(fig, x0 - X0, 360.25 - Y0, w, 92)
    ax.axhline(0, color="#bdbdbd", lw=0.4, zorder=0)
    ax.axvline(0, color="#bdbdbd", lw=0.4, zorder=0)
    ax.plot([-0.5, 0.55], [-0.5, 0.55], color="#bdbdbd", lw=0.4, dashes=(0.8, 0.8), zorder=0)
    for agree, col in ((True, HEK), (False, NO)):          # the smaller group on top
        d = g[g.agree == agree]
        ax.scatter(d.plasmid_dfire, d.hek_dfire, s=1.87 ** 2, color=col, lw=0, zorder=2 if agree else 3)
    ax.set_xlim(-0.5, 0.55)
    ax.set_ylim(-0.95, 0.95)
    ax.set_xticks([-0.4, 0, 0.4], ["−0.4", "0.0", "0.4"])
    ax.set_yticks([-0.8, -0.4, 0, 0.4, 0.8], ["−0.8", "−0.4", "0.0", "0.4", "0.8"] if k == 0 else [])
    open_axes(ax, xlabel="Plasmid ΔFIRE", ylabel="HEK293T ΔFIRE" if k == 0 else None)
    T(x0 + w - 1.5, 442.2, st[f"{lab}: Spearman rho"], ha="right")
    T(x0 + w - 1.5, 448.0, st[f"{lab}: n"], ha="right")

save(fig, "supplementary_figure", "suppbcd")
