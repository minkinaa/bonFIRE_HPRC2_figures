"""XL9 (chr6_32451902_32452150): FIRE and TF-footprint profiles in the genome and on the four plasmid alleles.

Layout as Fig. 4d, e. Genomic tracks: HPRC reads carrying the exact driver (+) or non-driver (-) haplotype sequence.
Plasmid tracks: the four alleles; dotted grey line = FIRE in a plasmid backbone window. Dotted vertical lines: the
positions where that allele differs from the consensus of the HPRC haplotypes at this peak, coloured by the allele's
base. Grey bands: the CTCF motif (destroyed by the driver variant) and the NFI motif (created by the non-driver
haplotype's background variants), shown below as JASPAR logos (MA0139.2, MA1527.2) over the natural driver (+) and
non-driver (-) sequences. x axis: bp from the driver variant. The haplotype tree, alignment and %FIRE heatmap drawn
above these tracks in the figure come from the HPRC haplotype analysis and are not drawn here.
Inputs  data/xl9_locus.tsv, xl9_tracks.tsv, xl9_variants.tsv, xl9_motifs.tsv, MA1527.2.meme,
        ../main_figure/data/MA0139.2.meme
Output  output/locus_figures/xl9_tracks.pdf / .png
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import locus_tracks as lt  # noqa: E402
from plotstyle import figure, overlay, save  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
GENOMIC = {"genomic_driver": "driver_plus", "genomic_nondriver": "nondriver_minus"}
PLASMID = {f"plasmid_{a}": a for a in ("driver_plus", "driver_minus", "nondriver_plus", "nondriver_minus")}
TX0, TX1, FR_R = 101.75, 288.95, 291.91        # page geometry of Fig. 4d (track x range, frame right edge)
INS0, INS1 = 128.92, 278.92                    # the inserted peak sequence spans this x range
TOP = 523.46

loc = pd.read_csv(DATA / "xl9_locus.tsv", sep="\t").iloc[0]
tracks = pd.read_csv(DATA / "xl9_tracks.tsv", sep="\t")
var = pd.read_csv(DATA / "xl9_variants.tsv", sep="\t")
motifs = pd.read_csv(DATA / "xl9_motifs.tsv", sep="\t").set_index("motif")
sc = (INS1 - INS0) / loc.insert_length_bp
X = lambda bp: INS0 + (loc.driver_index + bp) * sc      # left edge of the base bp from the driver variant
bands = [(X(r.start_bp), X(r.end_bp)) for r in motifs.itertuples()]

fig = figure(234, 228)
ov = overlay(fig, 76, 504)


def draw(top, name, allele):
    t = tracks[tracks.track == name]
    lines = [(X(v.bp + 0.5), lt.BASE[v.base]) for v in var[var.allele == allele].itertuples()]
    lt.track(ov, top, TX0, TX1, X(t.bp + 0.5), t.fire_pct, t.footprint_pct, loc.y_max_pct, bands, lines,
             t.backbone_fire_pct.iloc[0] if name.startswith("plasmid") else None, allele)


for k, (name, allele) in enumerate(GENOMIC.items()):
    draw(TOP + k * lt.TRACK_DY, name, allele)
g_bot = TOP + lt.TRACK_DY + lt.TRACK_H
lt.frame(ov, "Genomic", TX0, FR_R, TOP - lt.FR_TOP, g_bot + lt.FR_BOT_G)
lt.key(ov, 160.25, 187.75, TOP - lt.FR_TOP)
a = g_bot + lt.FR_BOT_G + 2
lt.arrow(ov, INS0, INS1 + 4, a, "Inserted FIRE peak sequence")
p_top = a + 8 + 4.7 + lt.FR_TOP
for k, (name, allele) in enumerate(PLASMID.items()):
    draw(p_top + k * lt.TRACK_DY, name, allele)
p_bot = p_top + 3 * lt.TRACK_DY + lt.TRACK_H
lt.frame(ov, "Plasmid", TX0, FR_R, p_top - lt.FR_TOP, p_bot + lt.FR_BOT_P)
ov.text(86.17, (TOP + p_bot) / 2, "Reads with FIRE / TF footprint (%)", fontsize=5.5, rotation=90,
        rotation_mode="anchor", ha="center", va="baseline")
ay = p_bot + lt.FR_BOT_P + 3.0
lt.axis(ov, ay, TX0, TX1, [(X(v), v) for v in (-100, 0, 100)])

# CTCF (left, with the driver column boxed) and NFI (right, with the allele icons) logos, side by side
BW, GAP = 5.0, 5.0
boxes = []
for name, bits, icons in (("CTCF", True, None), ("NFI", False, ["driver_plus", "nondriver_minus"])):
    r = motifs.loc[name]
    m = lt.read_meme((ROOT / "main_figure/data" if name == "CTCF" else DATA) / f"{r.jaspar_id}.meme")
    if r.strand == "-":
        m = m[::-1, ::-1]                      # reverse complement
    rows = [r.driver_plus_seq, r.nondriver_minus_seq]
    boxes.append((name, bits, icons, rows, m, lt.box_width(len(rows[0]), BW, bits, bool(icons))))
fx = (TX0 + FR_R) / 2 - (sum(b[-1] for b in boxes) + GAP) / 2
top = ay + 14
for (name, bits, icons, rows, m, w), band in zip(boxes, bands):
    r = motifs.loc[name]
    vbox = [-r.start_bp + 1] if name == "CTCF" else []          # the driver variant's column (window starts 1 bp early)
    xr, _ = lt.motif_box(ov, top, fx, rows, m, list(range(1, 1 + len(m))), name, BW, bits, icons, vbox=vbox)
    lt.wedge(ov, band, p_bot, xr, top)
    fx += w + GAP
save(fig, "locus_figures", "xl9_tracks")
