"""Supplementary Fig. X f, g: the 170 informative four-allele peaks of Fig. 4c.

f  Driver-variant effect on the driver vs the non-driver haplotype (as Fig. 4c); dark = driver test q < 0.05.
g  Haplotype effect (driver - non-driver haplotype) with vs without the driver variant; coloured are the peaks with a
   background effect: "wrong driver" (no driver effect, or one smaller than half the background effect) vs
   "driver + background". Dashed line, identity. Run statistics.py first.
Inputs  output/supplementary_figure/four_allele_tests.tsv, statistics.tsv
Output  output/supplementary_figure/suppfg.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, key_box, open_axes, overlay, save  # noqa: E402

C, INK = COLORS, COLORS["ink"]
f = pd.read_csv(OUTPUT / "supplementary_figure/four_allele_tests.tsv", sep="\t")
st = pd.read_csv(OUTPUT / "supplementary_figure/statistics.tsv", sep="\t").set_index(["panel", "key"]).printed
groups = {
    "f": [(~f.driver_effect, C["not_significant"], st["f", "driver test q >= 0.05"]),
          (f.driver_effect, C["four_allele"], st["f", "driver test q < 0.05"])],
    "g": [(~f.background_effect, C["not_significant"], None),
          (f.wrong_driver, C["wrong_driver"], st["g", "wrong driver"]),
          (f.background_effect & ~f.wrong_driver, C["driver_background"], st["g", "driver + background"])]}
AXES = {"f": ("D1", "D2", "Driver variant effect", "ΔFIRE, driver haplotype (+ vs −)",
              "ΔFIRE, non-driver haplotype (+ vs −)", "Pearson r, driver effect"),
        "g": ("B1", "B2", "Haplotype effect", "ΔFIRE, driver vs non-driver haplotype (+)",
              "ΔFIRE, driver vs non-driver haplotype (−)", "Pearson r, haplotype effect")}
KEY = {"f": ((496.46, 293.91, 543.43, 312.96), 505.4, 299.1), "g": ((476.93, 436.39, 543.43, 449.84), 481.4, 441.55)}

X0, Y0 = 420, 200
fig = figure(134, 272)
ov = overlay(fig, X0, Y0)
T = lambda x, y, s, size=5, **kw: ov.text(x, y, s, fontsize=size, color=INK, va="baseline", **kw)
for k, panel in enumerate("fg"):
    xcol, ycol, title, xlab, ylab, rkey = AXES[panel]
    top = 223.35 + 136.9 * k
    ax = axes_at(fig, 453.83 - X0, top - Y0, 92, 92)
    ax.axhline(0, color="#bdbdbd", lw=0.4, zorder=0)
    ax.axvline(0, color="#bdbdbd", lw=0.4, zorder=0)
    ax.plot([-0.7, 0.7], [-0.7, 0.7], color=INK, lw=0.5, dashes=(1.5, 1), zorder=1)
    for sel, col, _ in groups[panel]:
        ax.scatter(f[xcol][sel], f[ycol][sel], s=2.0 ** 2, color=col, lw=0, zorder=2)
    ticks = [-0.6, -0.3, 0, 0.3, 0.6]
    for v in "xy":
        getattr(ax, f"set_{v}lim")(-0.7, 0.7)
        getattr(ax, f"set_{v}ticks")(ticks, ["−0.6", "−0.3", "0.0", "0.3", "0.6"])
    open_axes(ax, xlabel=xlab, ylabel=ylab)
    T(499.83, top - 9.25, title, 5.5, ha="center", fontweight="bold")
    key_box(ov, 455.42, top + 2.11, 476.9, top + 15.59)
    T(457.0, top + 7.3, st[panel, rkey])
    T(457.0, top + 13.0, st[panel, "n"])
    (bx0, by0, bx1, by1), mx, my = KEY[panel]
    key_box(ov, bx0, by0, bx1, by1)
    rows = [(col, lab) for _, col, lab in groups[panel][::-1] if lab] if panel == "f" else \
        [(col, lab) for _, col, lab in groups[panel][1:]]
    for j, (col, lab) in enumerate(rows):
        ov.scatter([mx], [my + 5.6 * j], s=2.0 ** 2, color=col, lw=0)
        T(mx + 4.9, my + 1.4 + 5.6 * j, lab)
    if panel == "f":
        ov.plot([mx - 3, mx + 2], [my + 11.2] * 2, color=INK, lw=0.5, dashes=(1.5, 1))
        T(mx + 4.9, my + 12.6, "y = x")

save(fig, "supplementary_figure", "suppfg")
