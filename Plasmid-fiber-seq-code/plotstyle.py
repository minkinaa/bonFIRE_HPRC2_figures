"""Shared figure style for every panel script: print sizes (Arial 5-7 pt, 0.5 pt lines), the figure palette,
the statistics table and save helpers.

Panels are written at print size into output/<figure>/ as PDF (editable text) and PNG (preview).
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "output"
PT = 1 / 72                      # inches per point; figure sizes below are given in points

COLORS = {
    # Fig. 4
    "driver": "#d97836",         # driver haplotype (+)
    "nondriver": "#56b4e9",      # non-driver haplotype (-)
    "variant": "#7f3f98",        # driver variant (filled = carried, open = absent)
    "informative": "#1f6f8b",    # Fig. 4b points
    "four_allele": "#4d4d4d",    # Fig. 4c and Supp f points
    "fire": "#de645c",           # reads with FIRE
    "footprint": "#3a789a",      # reads with a TF footprint (20-60 bp)
    "base": {"A": "#2e9e44", "C": "#1f6fb5", "G": "#f2a100", "T": "#d62728"},
    # Supplementary Fig. 4
    "plus_sv40": "#bc966b", "minus_sv40": "#7d9fbd",
    "hprc": "#7d9fbd", "plasmid": "#bc966b", "hek293t": "#a35d72",
    "not_significant": "#c4c4c4",
    "wrong_driver": "#0072b2", "driver_background": "#e69f00",
    "motif_gained": "#6f9b7c", "motif_lost": "#b8674f",
    "follows": "#7d6b91", "opposes": "#d9d2e3",
    # shared
    "ink": "#2e2e2e", "zero": "#999999", "grey": "#999999",
}

# Arimo (fonts/, SIL Open Font License) has Arial's metrics; it is used when Arial is not installed, so text
# widths, and therefore keys and labels, come out the same on every machine.
for _f in (ROOT / "fonts").glob("*.ttf"):
    font_manager.fontManager.addfont(str(_f))
FONT = "Arial" if any(f.name == "Arial" for f in font_manager.fontManager.ttflist) else "Arimo"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [FONT, "DejaVu Sans"],
    "font.size": 6, "axes.titlesize": 6, "axes.labelsize": 6, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "legend.fontsize": 5.5, "axes.linewidth": 0.5, "lines.linewidth": 0.5, "patch.linewidth": 0.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.major.pad": 0.6, "ytick.major.pad": 1.5, "axes.labelpad": 2, "lines.scale_dashes": False,
    "axes.spines.top": True, "axes.spines.right": True, "axes.unicode_minus": True,
    "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 300,
})


def figure(width_pt, height_pt):
    """A figure of the given size in points (1 pt = 1/72 inch)."""
    return plt.figure(figsize=(width_pt * PT, height_pt * PT))


def axes_at(fig, x0, y0, w, h):
    """Axes placed in points from the figure's top-left corner, so geometry can be read off the final PDF."""
    W, H = fig.get_size_inches() / PT
    return fig.add_axes([x0 / W, 1 - (y0 + h) / H, w / W, h / H])


def save(fig, figure_folder, name):
    out = OUTPUT / figure_folder
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{name}.pdf", transparent=True)          # transparent, so panels can overlap on a page
    fig.savefig(out / f"{name}.png", facecolor="white")
    plt.close(fig)
    print(f"wrote {out / name}.pdf")


def bh(p):
    """Benjamini-Hochberg q-values."""
    from scipy import stats
    return stats.false_discovery_control(p, method="bh")


class Stats:
    """Collects every number a figure shows, formatted as in the figure, with its unrounded value, n and test.

    write() saves output/<figure>/statistics.tsv, the table to compare with the figure panels and legends.
    """

    def __init__(self, figure_folder):
        self.folder, self.rows = figure_folder, []

    def add(self, panel, key, printed, value="", n="", test=""):
        self.rows.append(dict(panel=panel, key=key, printed=str(printed), value=value, n=n, test=test))
        print(f"  {panel:>3}  {key:<45} {printed}")

    def write(self):
        out = OUTPUT / self.folder
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(self.rows).to_csv(out / "statistics.tsv", sep="\t", index=False)


def fmt_p(p):
    """P values as printed in the figures: 0.016, 0.8, 1.0, 5 x 10^-58."""
    if p >= 0.01:
        return f"{p:.2g}" if p < 0.995 else "1.0"
    m, e = f"{p:.0e}".split("e")
    return f"{m} × 10^{int(e)}"


def overlay(fig, x0, y0):
    """Full-figure axes in page points (origin top-left at page point x0, y0), for labels, keys and pills placed as in
    the final figure. Text baselines are given as the PDF text box bottom minus the Arial descent (0.212 x size)."""
    W, H = fig.get_size_inches() / PT
    ov = fig.add_axes([0, 0, 1, 1], zorder=10)
    ov.set_xlim(x0, x0 + W)
    ov.set_ylim(y0 + H, y0)
    ov.axis("off")
    ov.patch.set_alpha(0)
    return ov


def pill(ov, x0, y0, x1, y1, text, color, size=6, text_color="white", weight="bold"):
    """Rounded label box ('pill') with centred text, in overlay coordinates."""
    from matplotlib.patches import FancyBboxPatch
    r = (y1 - y0) / 2
    ov.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle=f"round,pad=0,rounding_size={r}",
                                mutation_aspect=1, fc=color, ec="none", lw=0))
    ov.text((x0 + x1) / 2, (y0 + y1) / 2, text, ha="center", va="center_baseline", fontsize=size,
            color=text_color, fontweight=weight)


def open_axes(ax, xlabel=None, ylabel=None, size=5):
    """Supplementary-figure axes: left and bottom spines only, ink colour, 5 pt ticks, 5.5 pt axis labels."""
    ink = COLORS["ink"]
    ax.spines[["top", "right"]].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(ink)
    ax.tick_params(colors=ink, labelsize=size, length=2, width=0.5, pad=1.5)
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=5.5, color=ink, labelpad=1.5)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=5.5, color=ink, labelpad=1.5)


def key_box(ax, x0, y0, x1, y1, lw=0.4):
    """Light grey rounded box behind a hand-placed key (overlay coordinates)."""
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=1.5",
                                fc="#f4f4f4", ec="#bdbdbd", lw=lw))


def sup(p):
    """'5 × 10^-58' -> mathtext with a superscript exponent."""
    if "^" not in p:
        return p
    head, e = p.split("^")
    return f"{head}$^{{{e.replace('-', '−')}}}$"
