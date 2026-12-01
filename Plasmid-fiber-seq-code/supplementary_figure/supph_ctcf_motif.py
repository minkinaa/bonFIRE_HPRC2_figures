"""Supplementary Fig. X h: the 200 FIRE-significant informative peaks where the driver variant gains or loses a CTCF
motif. Change in TF-footprint occupancy over the motif (left) and in FIRE (middle) between the alleles with and
without the driver variant, and the two against each other (right). Open circles: footprint change not significant
(BH q >= 0.05). Numbers: peaks above / below zero. Horizontal jitter: uniform +/- 0.28, seed 1.
Run statistics.py first.
Inputs  output/supplementary_figure/motif_footprint_calls.tsv
Output  output/supplementary_figure/supph.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, key_box, open_axes, overlay, save  # noqa: E402

INK = COLORS["ink"]
COL = {"gained": COLORS["motif_gained"], "lost": COLORS["motif_lost"]}
LIM = 0.72
m = pd.read_csv(OUTPUT / "supplementary_figure/motif_footprint_calls.tsv", sep="\t")
d = m[m.motif_group == "CTCF"]

X0, Y0 = 60, 476
fig = figure(495, 120)
ov = overlay(fig, X0, Y0)
T = lambda x, y, s, size=5, **kw: ov.text(x, y, s, fontsize=size, color=INK, va="baseline", **kw)
T(75.8, 486.9, f"CTCF motif altered (n = {len(d)} peaks)", 5.5, fontweight="bold")
key_box(ov, 401.66, 481.35, 549.83, 490.0)
for x, lab, col, filled in ((405.11, "Motif gained", COL["gained"], True), (443.35, "Motif lost", COL["lost"], True),
                            (474.35, "Footprint change not significant", "#555555", False)):
    ov.scatter([x], [485.15], s=2.8 ** 2, fc=col if filled else "none", ec=col, lw=0.5 if not filled else 0)
    T(x + 4.0, 486.9, lab)


def dots(ax, x, y, g):
    sig = g.occupancy_changed
    for ch in ("gained", "lost"):
        s = g.motif_change == ch
        ax.scatter(x[s & ~sig], y[s & ~sig], s=4, fc="none", ec=COL[ch], lw=0.4, alpha=0.9, zorder=2)
        ax.scatter(x[s & sig], y[s & sig], s=4, color=COL[ch], alpha=0.75, lw=0, zorder=3)


n = d.motif_change.value_counts()
for x0, col, ylab in ((91.83, "d_occupancy", "Δ footprint occupancy"), (274.83, "plasmid_dfire", "ΔFIRE")):
    ax = axes_at(fig, x0 - X0, 495.45 - Y0, 153, 79.37)
    dots(ax, d.x_jitter, d[col], d)
    ax.axhline(0, color="#999999", lw=0.4, dashes=(0.8, 0.8), zorder=0)
    for i, ch in enumerate(("gained", "lost")):
        g = d[d.motif_change == ch]
        up = int(((g.d_occupancy > 0) & g.occupancy_changed).sum()) if col == "d_occupancy" else int((g[col] > 0).sum())
        dn = int(((g.d_occupancy < 0) & g.occupancy_changed).sum()) if col == "d_occupancy" else int((g[col] < 0).sum())
        ax.text(i, 0.98, up, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.5,
                fontweight="bold", color=INK)
        ax.text(i, 0.02, dn, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.5,
                fontweight="bold", color=INK)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(-LIM, LIM)
    ax.set_xticks([0, 1], [f"Gained\n(n = {n['gained']})", f"Lost\n(n = {n['lost']})"])
    ax.set_yticks([-0.5, 0, 0.5], ["−0.5", "0", "0.5"])
    open_axes(ax, ylabel=ylab)
    ax.tick_params(axis="x", length=0, pad=2)

ax = axes_at(fig, 457.83 - X0, 495.45 - Y0, 92, 79.37)
dots(ax, d.d_occupancy, d.plasmid_dfire, d)
ax.axhline(0, color="#999999", lw=0.4, dashes=(0.8, 0.8), zorder=0)
ax.axvline(0, color="#999999", lw=0.4, dashes=(0.8, 0.8), zorder=0)
for v in "xy":
    getattr(ax, f"set_{v}lim")(-LIM, LIM)
    getattr(ax, f"set_{v}ticks")([-0.5, 0, 0.5], ["−0.5", "0", "0.5"])
open_axes(ax, xlabel="Δ footprint occupancy", ylabel="ΔFIRE")

save(fig, "supplementary_figure", "supph")
