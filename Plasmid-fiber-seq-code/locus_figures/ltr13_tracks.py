"""LTR13: FIRE and TF-footprint profiles at a non-reference LTR13 insertion (chr6, HLA region), in the genome and on the
plasmid.

Genomic: HPRC reads from the carriers of the LTR13 allele identical to the plasmid insert, re-aligned to an assembly
contig holding the insertion; the lines are a 3-bp running median (removes single-base steps where one read's element
ends on the base where another's begins). Plasmid: the LTR13 construct; dotted grey line = FIRE in a plasmid backbone
window. Grey band: the CTCF motif, shown below as a JASPAR logo (MA0139.2) over the LTR13 sequence. The LTR13 lies on
the minus strand of the construct: it is drawn 5' -> 3' from right to left, and the axis is bp from its 5' end.
Inputs  data/ltr13_locus.tsv, data/ltr13_tracks.tsv, ../main_figure/data/MA0139.2.meme
Output  output/locus_figures/ltr13_tracks.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import locus_tracks as lt  # noqa: E402
from plotstyle import figure, overlay, save  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
TX0, TX1, FR_R = 101.75, 288.95, 291.91        # page geometry as Fig. 4d; here the LTR13 spans the full track width
G_TOP = 574.36                                 # top of the genomic track

loc = pd.read_csv(DATA / "ltr13_locus.tsv", sep="\t").iloc[0]
t = pd.read_csv(DATA / "ltr13_tracks.tsv", sep="\t").sort_values("ltr13_bp_from_5prime", ascending=False)
n = int(loc.insert_length_bp)
idx = n - 1 - t.ltr13_bp_from_5prime.to_numpy()          # construct order, left to right
sc = (TX1 - TX0) / n
X = lambda i: TX0 + i * sc                               # left edge of construct base i
m0, m1 = n - int(loc.motif_end_bp_from_5prime), n - int(loc.motif_start_bp_from_5prime)
band = (X(m0), X(m1))
med3 = lambda v: pd.Series(v).rolling(3, center=True, min_periods=1).median().to_numpy()

fig = figure(234, 128)
ov = overlay(fig, 76, 556)
lt.track(ov, G_TOP, TX0, TX1, X(idx + 0.5), med3(t.genomic_fire_pct), med3(t.genomic_footprint_pct),
         loc.y_max_pct, [band])
g_bot = G_TOP + lt.TRACK_H
lt.frame(ov, "Genomic", TX0, FR_R, G_TOP - lt.FR_TOP, g_bot + lt.FR_BOT_G)
lt.key(ov, 160.25, 187.75, G_TOP - lt.FR_TOP)
a = g_bot + lt.FR_BOT_G + 2
lt.arrow(ov, TX0, TX1, a, "LTR13")
p_top = a + 8 + 4.7 + lt.FR_TOP
lt.track(ov, p_top, TX0, TX1, X(idx + 0.5), t.plasmid_fire_pct, t.plasmid_footprint_pct, loc.y_max_pct, [band],
         backbone=loc.plasmid_backbone_fire_pct)
p_bot = p_top + lt.TRACK_H
lt.frame(ov, "Plasmid", TX0, FR_R, p_top - lt.FR_TOP, p_bot + lt.FR_BOT_P)
ov.text(90.17, (G_TOP + p_bot) / 2, "Reads (%)", fontsize=5.5, rotation=90, rotation_mode="anchor", ha="center",
        va="baseline")
ay = p_bot + lt.FR_BOT_P + 3.0
lt.axis(ov, ay, TX0, TX1, [(X(n - v), v) for v in range(0, n + 1, 200)])

# CTCF logo over the LTR13 sequence (construct plus strand, left to right as the tracks), motif +/- 3 bp
m = lt.read_meme(ROOT / "main_figure/data/MA0139.2.meme")
if loc.motif_strand == "-":
    m = m[::-1, ::-1]
base = dict(zip(idx, t.base))
row = "".join(base[i] for i in range(m0 - 3, m1 + 3))
w = lt.box_width(len(row), labels=["LTR13"])
top = ay + 14
xr, _ = lt.motif_box(ov, top, (TX0 + FR_R) / 2 - w / 2, [row], m, list(range(3, 3 + len(m))), "CTCF",
                     labels=["LTR13"], pill_x=sum(band) / 2)
lt.wedge(ov, band, p_bot, xr, top)
save(fig, "locus_figures", "ltr13_tracks")
