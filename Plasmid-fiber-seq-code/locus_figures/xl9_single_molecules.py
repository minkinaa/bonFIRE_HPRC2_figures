"""XL9 (chr6_32451902_32452150): CTCF and NFI on single plasmid molecules.

a  One stack per allele (natural G haplotype first), one row per open molecule (no nucleosome-sized footprint over
   either motif core), grouped by binding state and sorted inside each group by the start of the footprint over the
   cores (ties in the published order, column `row` of xl9_molecules.tsv). Drawn window: contig 3640-3790. Boxes above each stack: motif intact (filled) or disrupted (dashed).
b  Co-binding odds ratio of CTCF and NFI on the natural G haplotype, with its exact 95% CI and Fisher P.
Run statistics.py first.
Inputs  data/xl9_molecules.tsv, xl9_molecule_features.tsv, xl9_alleles.tsv, xl9_motif_cores.tsv;
        output/locus_figures/xl9_molecule_calls.tsv, statistics.tsv
Outputs output/locus_figures/xl9_molecules.pdf (a), xl9_cobinding.pdf (b) (+ .png)
"""
import sys
from pathlib import Path

import matplotlib.ticker
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, OUTPUT, axes_at, figure, open_axes, overlay, save  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
INK, MUTED = COLORS["ink"], "#6b6b6b"
COL = {"msp": "#E58E96", "small": "#c9c9c9", "nuc": "#a3a3a3", "tf": "#0072B2", "pair": "#E69F00"}
FR = {"span": 0.15, "msp": 0.35, "small": 0.5, "nuc": 0.8, "tf": 0.8, "pair": 0.8}    # share of the row height
W = (3640, 3790)                               # drawn window, contig coordinates
STATES = [("both", "Both bound"), ("ctcf", "CTCF only"), ("nfi", "NFI only"), ("neither", "Neither")]
GAP = 2.5                                      # % of the stack height between state groups
ORDER = ["nondriver_minus", "driver_minus", "nondriver_plus", "driver_plus"]
COLW, SW, STOP, SH = 94.0, 50.0, 152.0, 210.0  # page geometry of the final figure (pt from the page's top-left)

mol = pd.read_csv(DATA / "xl9_molecules.tsv", sep="\t").set_index(["allele", "read"])
feat = pd.read_csv(DATA / "xl9_molecule_features.tsv", sep="\t")
al = pd.read_csv(DATA / "xl9_alleles.tsv", sep="\t").set_index("allele")
cores = pd.read_csv(DATA / "xl9_motif_cores.tsv", sep="\t").set_index("site")
CTCF, NFI = tuple(cores.loc["CTCF"]), tuple(cores.loc["NFI"])
calls = pd.read_csv(OUTPUT / "locus_figures/xl9_molecule_calls.tsv", sep="\t", keep_default_na=False)
st = pd.read_csv(OUTPUT / "locus_figures/statistics.tsv", sep="\t").set_index("key").printed
ovl = lambda a, b, site: max(0, min(b, site[1]) - max(a, site[0]))


def kind(r):
    """Drawing class of a footprint: merged (61-90 bp over both cores), nucleosome-sized, TF (20-60 bp) or short."""
    if 61 <= r.length <= 90 and ovl(r.start, r.end, CTCF) and ovl(r.start, r.end, NFI):
        return "pair"
    return "nuc" if r.length > 60 else "tf" if r.length >= 20 else "small"


feat["kind"] = [kind(r) if r.feature == "footprint" else "msp" for r in feat.itertuples()]
by = {k: g for k, g in feat.groupby(["allele", "read"])}


def repel(mids, heights, lo, hi):
    """Label centres (top-down) at least (h_i + h_j) / 2 apart, kept inside [lo, hi]."""
    y = list(mids)
    y[0] = max(y[0], lo + heights[0] / 2)
    for i in range(1, len(y)):
        y[i] = max(y[i], y[i - 1] + (heights[i - 1] + heights[i]) / 2)
    over = y[-1] + heights[-1] / 2 - hi
    if over > 0:
        y[-1] -= over
        for i in range(len(y) - 2, -1, -1):
            y[i] = min(y[i], y[i + 1] - (heights[i] + heights[i + 1]) / 2)
    return y


# ---------------------------------------------------------------- a: single-molecule stacks
X0, Y0 = 60, 80
fig = figure(390, 300)
ov = overlay(fig, X0, Y0)
ov.text(76, 92, "Single molecules at the CTCF and NFI motifs", fontsize=5.5, fontweight="bold", va="baseline",
        color=INK)
fig.legend(handles=[Patch(facecolor=COL["tf"], label="TF footprint"),
                    Patch(facecolor=COL["pair"], label="Merged CTCF + NFI footprint"),
                    Patch(facecolor=COL["nuc"], label="Nucleosome-sized footprint"),
                    Patch(facecolor=COL["small"], label="Short footprint (< 20 bp)"),
                    Line2D([], [], color=COL["msp"], lw=1.2, solid_capstyle="butt", label="Accessible DNA"),
                    Patch(alpha=0, label=" "),
                    Patch(facecolor=INK, edgecolor=INK, lw=0.5, label="Motif intact"),
                    Patch(facecolor="white", edgecolor=INK, lw=0.5, ls=(0, (1, 0.75)), label="Motif disrupted")],
           loc="upper left", bbox_to_anchor=((62 - X0) / 390, 1 - (92 + 7 - Y0) / 300), ncol=4, columnspacing=0.9,
           frameon=True, fancybox=True, framealpha=1, facecolor="#f4f4f4", edgecolor="#bdbdbd", borderpad=0.3,
           fontsize=5, handletextpad=0.4, handlelength=1.0, borderaxespad=0, labelspacing=0.3)
u = SH / 100                                   # pt per stack unit (each stack is 100 units tall)
for jx, a in enumerate(ORDER):
    x0 = 62 + jx * COLW + 2
    m = calls[(calls.allele == a) & (calls.excluded == "")].copy()
    m["row"] = [mol.at[(a, r), "row"] for r in m.read]
    m = m.sort_values(["sort_merged", "sort_core_start", "sort_read_start", "row"])
    ov.text(x0, STOP - 26, f"{al.at[a, 'haplotype']} haplotype, rs9271562 {al.at[a, 'rs9271562']}", fontsize=5.5,
            va="baseline", color=INK)
    ov.text(x0, STOP - 19, f"{al.at[a, 'kind'].capitalize()} · n = {len(m)}", fontsize=5, va="baseline", color=MUTED)
    ax = axes_at(fig, x0 - X0, STOP - Y0, SW, SH)
    cnt = m.state.value_counts().reindex([s for s, _ in STATES], fill_value=0)
    h = (100 - GAP * (sum(cnt > 0) - 1)) / len(m)
    y, groups = 0.0, []
    for s, lab in STATES:
        g = m[m.state == s]
        if not len(g):                         # empty state: labelled at the preceding gap
            ym = max(y - GAP / 2, 0)
            groups.append((lab, ym, ym, 0))
            continue
        y0 = y
        for read in g.read:
            r0 = mol.loc[(a, read)]
            lo, hi = max(r0.read_start, W[0]), min(r0.read_end, W[1])
            ax.add_patch(Rectangle((lo, y + h * (1 - FR["span"]) / 2), hi - lo, h * FR["span"], color="#c9c9c9",
                                   lw=0))
            iv = by.get((a, read), feat.iloc[:0])
            for k in ("msp", "small", "nuc", "tf", "pair"):
                for r in iv[iv.kind == k].itertuples():
                    lo, hi = max(r.start, W[0]), min(r.end, W[1])
                    if hi > lo:
                        ax.add_patch(Rectangle((lo, y + h * (1 - FR[k]) / 2), hi - lo, h * FR[k], facecolor=COL[k],
                                               lw=0))
            y += h
        groups.append((lab, y0, y, len(g)))
        y += GAP
    for site, name, ha, xt in ((CTCF, "CTCF", "right", CTCF[1]), (NFI, "NFI", "left", NFI[0])):
        has = al.at[a, f"{name.lower()}_motif"] == "intact"
        ax.add_patch(Rectangle((site[0], -5.0 / u), site[1] - site[0], 3.5 / u, clip_on=False, zorder=6,
                               facecolor=INK if has else "white", edgecolor=INK, lw=0.5,
                               ls="-" if has else (0, (1, 0.75))))
        ax.text(xt, -6.0 / u, name, ha=ha, va="bottom", fontsize=5, color=INK if has else MUTED)
    ys = repel([(g[1] + g[2]) / 2 for g in groups], [6.5 / u] * len(groups), 0, 100)
    tr = ax.get_yaxis_transform()
    for (lab, y0, y1, k), yl in zip(groups, ys):
        if k:
            ax.plot([1.04, 1.09, 1.09, 1.04], [y0 + 0.2, y0 + 0.2, y1 - 0.2, y1 - 0.2], transform=tr, color=INK,
                    lw=0.5, clip_on=False)
        else:
            ax.plot([1.0, 1.09], [y0, y0], transform=tr, color=INK, lw=0.4, ls=(0, (0.8, 0.6)), clip_on=False)
        ax.plot([1.09, 1.15], [(y0 + y1) / 2, yl], transform=tr, color=INK, lw=0.4, clip_on=False)
        ax.text(1.18, yl, f"{lab} {k}", transform=tr, va="center", ha="left", fontsize=5, color=INK)
    ax.set(xlim=W, ylim=(100, 0), xticks=[], yticks=[])
    for sp in ax.spines.values():
        sp.set_visible(False)
    if jx == 0:                                # 50 bp scale bar
        ax.plot([W[1] - 50, W[1]], [100 + 3 / u] * 2, color=INK, lw=0.8, clip_on=False, solid_capstyle="butt")
        ax.text(W[1] - 25, 100 + 4.5 / u, "50 bp", ha="center", va="top", fontsize=5, color=MUTED)
save(fig, "locus_figures", "xl9_molecules")

# ---------------------------------------------------------------- b: co-binding odds ratio, natural G haplotype
XB, TB, WB, HB = 480.0, 152.0, 70.0, 130.0
X0, Y0 = 440, 80
fig = figure(130, 240)
ov = overlay(fig, X0, Y0)
ov.text(XB - 18, 92, "Co-binding of CTCF and NFI", fontsize=5.5, fontweight="bold", va="baseline", color=INK)
ov.text(XB + WB / 2, 103.2, "NFI binds more often", fontsize=5.5, ha="center", va="baseline", color=INK)
ov.text(XB + WB / 2, 110.2, "when CTCF is bound", fontsize=5.5, ha="center", va="baseline", color=INK)
lab = "G haplotype, rs9271562 G"
t = pd.read_csv(OUTPUT / "locus_figures/statistics.tsv", sep="\t").set_index("key")
orr = float(t.at[f"{lab}: co-binding odds ratio", "value"])
lo, hi = (float(v) for v in st[f"{lab}: 95% CI"].split("CI ")[1].split("–"))
ax = axes_at(fig, XB - X0, TB - Y0, WB, HB)
ax.set_yscale("log")
ax.axhline(1, color=INK, ls=(0, (1.5, 1)), lw=0.5, zorder=1)
ax.text(-0.47, 0.93, "OR = 1 (independent)", ha="left", va="top", fontsize=5, color=MUTED)
ax.errorbar(0, orr, yerr=[[orr - lo], [hi - orr]], fmt="o", ms=3.2, color=COLORS["four_allele"], lw=0.7,
            capsize=1.8, capthick=0.7, mew=0, zorder=3)
ax.text(0.12, orr, f"{st[f'{lab}: co-binding odds ratio']}\n{st[f'{lab}: 95% CI']}\n{st[f'{lab}: P']}", ha="left",
        va="center", fontsize=5, linespacing=1.25, color=INK)
ax.set(xlim=(-0.5, 1.0), ylim=(0.3, 30), xticks=[0])
ax.set_xticklabels(["G haplotype,\nrs9271562 G"], linespacing=1.2)
ax.set_yticks([0.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"])
ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
open_axes(ax, ylabel="Co-binding odds ratio")
ax.tick_params(axis="x", length=0, pad=3)
save(fig, "locus_figures", "xl9_cobinding")
