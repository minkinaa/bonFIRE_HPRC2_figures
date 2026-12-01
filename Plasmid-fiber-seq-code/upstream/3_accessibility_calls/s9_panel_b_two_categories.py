#!/usr/bin/env python3
"""Panel b, two-category version (copy of s9_panel_b_resized.py; earlier scripts untouched; user, 2026-10-08).

Bar: all 2,179 Figure A loci in two groups by the plasmid state of their two HPRC alleles (s5_accessibility_calls.py,
  L08 reference, McNemar BH q < 0.05): "at least one allele open" (A_only + both + B_only) in #882255 and
  "both alleles closed" (neither) in #E3E3E3.
Scatter: every "at least one allele open" locus. x = HPRC dFIRE, y = plasmid dFIRE (driver - outgroup; Figure A
  columns), one colour; filled = Figure A Fisher exact test BH q < 0.05 (driver vs outgroup on the plasmid),
  hollow = not. Same scale on both axes; zero lines. Spearman rho, two-sided p, locus bootstrap 95% CI
  (10,000, seed 1).
Geometry in points: 89 mm column, square 140 pt scatter at x = 66.1 pt, bar on the same x-range.
Inputs  output/plasmid_background/locus_calls.tsv, output/figA/stats/panel_b_loci.tsv
Outputs output/plasmid_background/panel_b_two_categories/panel_b.svg, panel_b_stats.tsv, panel_b_source.tsv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Patch
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/plasmid_background/panel_b_two_categories"
MM = 1 / 25.4
N_BOOT, SEED = 10_000, 1
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "xtick.major.size": 2, "ytick.major.size": 2, "svg.fonttype": "none", "pdf.fonttype": 42})
# candidate palettes (A_only, both, reversed); closed / closed is always light grey (#E3E3E3, lighter than the teal under deuteranopia). None uses the Figure A driver blue
# (#0072B2) or outgroup orange (#E69F00).
PALETTES = {"1": ("#D55E00", "#56B4E9", "#000000"),   # Okabe-Ito vermillion / sky blue; reversed black
            "2": ("#332288", "#DDCC77", "#CC6677"),   # Tol muted indigo / sand; reversed rose
            "3": ("#882255", "#44AA99", "#DDCC77"),   # Tol muted wine / teal; reversed sand
            "4": ("#CC3311", "#33BBEE", "#000000"),   # Tol vibrant red / cyan; reversed black
            "5": ("#882255", "#77CCBB", "#000000")}   # chosen (user, 2026-10-07): Tol wine / teal lightened from
                                                      # #44AA99 so the pair differs in lightness under deuteranopia
PAL = sys.argv[1] if len(sys.argv) > 1 else "5"
c1, c2, c4 = PALETTES[PAL]
CATS = [("A_only", "HPRC-open open, HPRC-closed closed", c1),
        ("both", "Both alleles open", c2),
        ("neither", "Both alleles closed", "#E3E3E3"),
        ("B_only", "HPRC-open closed, HPRC-closed open", c4)]
COL = {k: c for k, _, c in CATS}

b = pd.read_csv(ROOT / "output/figA/stats/panel_b_loci.tsv", sep="\t").set_index("locus")
d = pd.read_csv(ROOT / "output/plasmid_background/locus_calls.tsv", sep="\t").set_index("locus").join(b)
n = len(d)
vc = d.case_L08.value_counts()
OPEN = ["A_only", "both", "B_only"]              # at least one allele open on the plasmid
s = d[d.case_L08.isin(OPEN)].copy()
x, y = s.hprc_dfire.to_numpy(), s.plasmid_dfire.to_numpy()
rho, p = stats.spearmanr(x, y)
rng = np.random.default_rng(SEED)
bs = [stats.spearmanr(x[i], y[i])[0] for i in (rng.integers(0, len(s), len(s)) for _ in range(N_BOOT))]
lo, hi = np.percentile(bs, [2.5, 97.5])
st = [("loci, all bins", n)] + [(f"bin {k}", int(vc.get(k, 0))) for k, _, _ in CATS] + [
    ("scatter loci (A_only + both + B_only)", len(s)), ("Spearman rho", round(rho, 3)), ("two-sided p", f"{p:.2g}"),
    ("bootstrap 95% CI (10,000, seed 1)", f"[{lo:.3f}, {hi:.3f}]"),
    ("Fisher BH q < 0.05 in scatter", int(s.significant.sum()))]
for k in OPEN:
    m = s.case_L08 == k
    r_, p_ = stats.spearmanr(x[m], y[m])
    st += [(f"{k}: n / rho / p / Fisher sig", f"{int(m.sum())} / {r_:.3f} / {p_:.2g} / {int(s.significant[m].sum())}")]
pd.DataFrame(st, columns=["quantity", "value"]).to_csv(OUT / "panel_b_stats.tsv", sep="\t", index=False)
d[["case_L08", "hprc_open_d", "hprc_open_o", "hprc_dfire", "open_d", "open_o", "plasmid_dfire", "fisher_q",
   "significant"]].rename(columns={"case_L08": "bin", "open_d": "plasmid_open_d", "open_o": "plasmid_open_o"}) \
    .assign(in_scatter=lambda t: t.bin.isin(OPEN)).to_csv(OUT / "panel_b_source.tsv", sep="\t")
print(pd.DataFrame(st).to_string(index=False, header=False))

# ---------------------------------------------------------------- figure, geometry in points
FIG_W = 89 / 25.4 * 72                  # 252.28
S_PT = 140.0
AX_X0 = 66.1
AX_X1 = AX_X0 + S_PT
TOP, BAR_H_PT, GAP = 19.8, 14.6, 24.8
BOTTOM = 24.9                           # x tick labels + "HPRC dFIRE" label only
FIG_H_PT = TOP + BAR_H_PT + GAP + S_PT + BOTTOM   # 224.1
WINE, GREY, DARK = "#882255", "#E3E3E3", "#2e2e2e"
fig = plt.figure(figsize=(FIG_W / 72, FIG_H_PT / 72))
fx = lambda pt: pt / FIG_W                       # pt from the left -> figure fraction
fy = lambda pt: 1 - pt / FIG_H_PT                # pt from the top  -> figure fraction


def place(y_top, h):
    return [AX_X0 / FIG_W, 1 - (y_top + h) / FIG_H_PT, (AX_X1 - AX_X0) / FIG_W, h / FIG_H_PT]


n_open, n_closed = len(s), int(vc.get("neither", 0))
assert n_open + n_closed == n

# --- stacked bar: two segments
axb = fig.add_axes(place(TOP, BAR_H_PT))
axb.barh(0, n_open, left=0, height=1, color=WINE, edgecolor="white", linewidth=0.4)
axb.barh(0, n_closed, left=n_open, height=1, color=GREY, edgecolor="white", linewidth=0.4)
axb.text(n_open / 2, 0, f"{n_open:,}", ha="center", va="center", fontsize=6, color="white")
axb.text(n_open + n_closed / 2, 0, f"{n_closed:,}", ha="center", va="center", fontsize=6, color=DARK)
axb.text(0, 0.62, "\u22651 allele open", ha="left", va="bottom", fontsize=6)
axb.text(n, 0.62, "Both alleles closed", ha="right", va="bottom", fontsize=6)
axb.set_xlim(0, n); axb.set_ylim(-.5, .5); axb.axis("off")

# --- scatter: every locus with at least one allele open, one colour
axs = fig.add_axes(place(TOP + BAR_H_PT + GAP, S_PT))
lim = np.ceil(max(np.abs(x).max(), np.abs(y).max()) * 10) / 10
sig = s.significant.to_numpy()
axs.scatter(x[~sig], y[~sig], s=5, facecolor="none", edgecolor=WINE, linewidth=0.45, alpha=.85)
axs.scatter(x[sig], y[sig], s=5, facecolor=WINE, edgecolor="none", alpha=.85)
axs.axhline(0, color="#999999", lw=0.4, zorder=0); axs.axvline(0, color="#999999", lw=0.4, zorder=0)
axs.set_xlim(-lim, lim); axs.set_ylim(-lim, lim); axs.set_aspect("equal")
axs.set_xlabel("HPRC \u0394FIRE"); axs.set_ylabel("Plasmid \u0394FIRE")
axs.spines[["top", "right"]].set_visible(False)
axs.text(-lim * .95, lim * .95, f"Spearman \u03c1 = {rho:.2f}", ha="left", va="top", fontsize=6)
axs.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, mfc=WINE, mec="none", label="Alleles differ"),
                    Line2D([], [], ls="", marker="o", ms=3, mfc="none", mec=WINE, mew=0.5, label="No difference")],
           loc="lower right", frameon=False, ncol=1, borderaxespad=0.6, handletextpad=0.4, labelspacing=0.3,
           fontsize=5.5)

# --- dotted zoom lines from the ends of the wine segment to the scatter's top corners
bar_bot, sc_top = TOP + BAR_H_PT, TOP + BAR_H_PT + GAP
xb = AX_X0 + S_PT * n_open / n
mid_pt = bar_bot + GAP / 2 - 2.92               # elbow height as in the previous versions
for xs_, ys_ in [([AX_X0, AX_X0], [bar_bot, sc_top]), ([xb, xb, AX_X1, AX_X1], [bar_bot, mid_pt, mid_pt, sc_top])]:
    fig.add_artist(Line2D([fx(v) for v in xs_], [fy(v) for v in ys_], transform=fig.transFigure, color="#777777",
                          lw=0.5, ls=(0, (2, 1.5))))
fig.text(fx(2.52), fy(2.92), "b", fontsize=8, fontweight="bold", va="top")   # baseline ~9.0 pt from the top
fig.savefig(OUT / "panel_b.svg", facecolor="white")
