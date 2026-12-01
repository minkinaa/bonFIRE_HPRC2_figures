"""Supplementary Fig. X i: the 239 FIRE-significant informative peaks whose strongest motif change is not CTCF.

Left: change in TF-footprint occupancy vs FIRE (open = footprint change not significant; numbers = occupancy-changed
peaks per quadrant). Right: share of peaks whose FIRE change (all peaks) or footprint change (occupancy-changed peaks)
follows the motif change (gained and up, or lost and down), CTCF vs non-CTCF; two-sided exact binomial test against
50% (dotted line). Run statistics.py first.
Inputs  output/supplementary_figure/motif_footprint_calls.tsv, statistics.tsv
Output  output/supplementary_figure/suppi.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, key_box, open_axes, overlay, save, sup  # noqa: E402

INK = COLORS["ink"]
COL = {"gained": COLORS["motif_gained"], "lost": COLORS["motif_lost"]}
m = pd.read_csv(OUTPUT / "supplementary_figure/motif_footprint_calls.tsv", sep="\t")
st = pd.read_csv(OUTPUT / "supplementary_figure/statistics.tsv", sep="\t").set_index("key").printed
d = m[m.motif_group == "non-CTCF"]

X0, Y0 = 60, 600
fig = figure(495, 135)
ov = overlay(fig, X0, Y0)
T = lambda x, y, s, size=5, **kw: ov.text(x, y, s, fontsize=size, va="baseline", **{"color": INK, **kw})
T(75.8, 610.9, f"Non-CTCF motif altered (n = {len(d)} peaks)", 5.5, fontweight="bold")
key_box(ov, 418.95, 604.97, 549.83, 613.95)
for x, lab, col in ((420.87, "Follows motif change", COLORS["follows"]),
                    (485.18, "Opposes motif change", COLORS["opposes"])):
    ov.add_patch(Rectangle((x, 607.03), 5.5, 3.85, fc=col, ec=col, lw=1.0))
    T(x + 7.7, 610.8, lab, 5.5)

# left: occupancy vs FIRE
T(137.83, 626.1, "Occupancy and FIRE change together", 5.5, ha="center")
ax = axes_at(fig, 91.83 - X0, 634.17 - Y0, 92, 79.36)
for ch in ("gained", "lost"):
    s = d.motif_change == ch
    ax.scatter(d.d_occupancy[s & d.occupancy_changed], d.plasmid_dfire[s & d.occupancy_changed], s=4,
               color=COL[ch], alpha=0.75, lw=0, zorder=3, clip_on=False)
    ax.scatter(d.d_occupancy[s & ~d.occupancy_changed], d.plasmid_dfire[s & ~d.occupancy_changed], s=4,
               fc="white", ec=COL[ch], lw=0.5, zorder=3, clip_on=False)
ax.axhline(0, color="#999999", lw=0.4, dashes=(0.8, 0.8), zorder=0)
ax.axvline(0, color="#999999", lw=0.4, dashes=(0.8, 0.8), zorder=0)
ax.set_xlim(-0.72, 0.72)
ax.set_ylim(-0.78, 0.78)
for v in "xy":
    getattr(ax, f"set_{v}ticks")([-0.5, 0, 0.5], ["−0.5", "0", "0.5"])
open_axes(ax, xlabel="Δ footprint occupancy", ylabel="ΔFIRE")
quad = st["non-CTCF: occupancy-changed peaks, quadrants ++ / -- / +- / -+"].split(" / ")
for (x, y, ha, va), q in zip(((0.97, 0.97, "right", "top"), (0.03, 0.03, "left", "bottom"),
                              (0.97, 0.03, "right", "bottom"), (0.03, 0.97, "left", "top")), quad):
    ax.text(x, y, q, transform=ax.transAxes, ha=ha, va=va, fontsize=5.5, fontweight="bold", color=INK)

# right: follows vs opposes the motif change
T(370.83, 626.1, "Motif gain or loss does not predict the direction", 5.5, ha="center")
ab = axes_at(fig, 267.83 - X0, 634.17 - Y0, 206, 79.37)
rows = [("FIRE (all peaks)", "CTCF", 645.84), ("FIRE (all peaks)", "non-CTCF", 661.4),
        ("footprint occupancy (changed peaks)", "CTCF", 686.3), ("footprint occupancy (changed peaks)", "non-CTCF", 701.87)]
for meas, grp, yc in rows:
    lab = st[f"{grp} {meas}: follows / opposes"]                 # e.g. "CTCF (200): 198 / 2"
    head, counts = lab.split(": ")
    k, o = (int(v) for v in counts.split(" / "))
    pct = 100 * k / (k + o)
    y = 634.17 + 79.37 - yc                                      # page y -> axes y (points from the bottom)
    ab.barh(y, pct, 11.21, color=COLORS["follows"], lw=0)
    ab.barh(y, 100 - pct, 11.21, left=pct, color=COLORS["opposes"], lw=0)
    ab.text(2, y, k, ha="left", va="center", fontsize=5, color="white")
    ab.text(98 if 100 - pct > 8 else 101.5, y, o, ha="right" if 100 - pct > 8 else "left", va="center", fontsize=5,
            color=INK)
    ab.text(109, y, sup(st[f"{grp} {meas}: binomial P"]), ha="left", va="center", fontsize=5, color=INK)
    T(265.8, yc + 1.85, head.replace("non-CTCF", "Non-CTCF"), ha="right")
for y0, y1 in ((639.3, 667.94), (679.77, 708.4)):
    ov.plot([370.83, 370.83], [y0, y1], color=INK, lw=0.5, dashes=(1, 0.75))
T(267.83, 635.0, "FIRE (all peaks)", 5.5, fontweight="bold")
T(267.83, 675.4, "Footprint occupancy (changed peaks)", 5.5, fontweight="bold")
ab.set_xlim(0, 100)
ab.set_ylim(0, 79.37)
ab.set_xticks([0, 50, 100])
ab.set_yticks([])
ab.spines["left"].set_visible(False)
open_axes(ab, xlabel="Peaks (%)")
ab.spines["left"].set_visible(False)

save(fig, "supplementary_figure", "suppi")
