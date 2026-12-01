"""Fig. 4d, e: FIRE and TF-footprint profiles at two example peaks, in the genome and on the plasmid.

Genomic tracks: HPRC reads carrying the exact driver (+) or non-driver (-) haplotype sequence of the peak.
Plasmid tracks: the four alleles (driver / non-driver haplotype, with / without the driver variant); dotted grey line
= FIRE in a length-matched plasmid backbone window. Each track shows the percentage of reads with a FIRE element
(red) or a 20-60 bp TF footprint (blue) over each base. Dotted vertical lines: sequence differences between the two
haplotypes, drawn in the tracks that carry the allele rarer among HPRC haplotypes (driver variant: the tracks that
carry it), coloured by that allele's base (grey = deletion). Grey band: the motif shown below as a JASPAR logo.
The haplotype tree, alignment and %FIRE heatmap above the tracks come from the HPRC haplotype analysis and are not
drawn here.
Inputs  data/example_loci.tsv, data/example_loci_tracks.tsv, data/example_loci_variants.tsv, data/MA*.meme
Outputs output/main_figure/fig4d.pdf, fig4e.pdf (+ .png)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MPath
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import COLORS, FONT, figure, overlay, save  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
C = COLORS
BASE = {**C["base"], "-": "#545454"}
BAND, BOX, INK = "#e4e4e4", "#a3a3a3", C["ink"]
PILLS = {"Genomic": ("#e5eff7", "#7d9fbd", "#1e3a52"), "Plasmid": ("#f6ede2", "#bc966b", "#4a351c")}
ICONS = {  # allele icon: haplotype colour, driver variant present, non-driver background
    "genomic_driver": ("driver", True, False), "genomic_nondriver": ("nondriver", False, True),
    "plasmid_driver_plus": ("driver", True, False), "plasmid_driver_minus": ("driver", False, False),
    "plasmid_nondriver_plus": ("nondriver", True, True), "plasmid_nondriver_minus": ("nondriver", False, True)}
GENOMIC, PLASMID = list(ICONS)[:2], list(ICONS)[2:]
BOLD = FontProperties(family=FONT, weight="bold")
CAP = 0.716                                    # Arial cap height / font size, to centre text on a y

# panel d geometry in page points (from the final figure); panel e is the same, 229.03 pt to the right
TX0, TX1, FR_R = 101.75, 288.95, 291.91        # track x range, right edge of the frames
INS0, INS1 = 128.92, 278.92                    # the inserted peak sequence spans this x range
TRACK_H, TRACK_DY, TOP = 20.425, 23.28, 523.46


def read_meme(path):
    rows = [list(map(float, l.split())) for l in path.read_text().splitlines()
            if l.strip() and l.strip()[0] in "0123456789" and len(l.split()) == 4]
    return np.array(rows)


def icon(ov, x0, y, track):
    hap, plus, background = ICONS[track]
    ov.plot([x0, x0 + 14], [y, y], color=C[hap], lw=1.6, solid_capstyle="butt")
    if background:                             # black bar = other variant(s) of the non-driver haplotype
        ov.add_patch(Rectangle((x0 + 10.8, y - 0.8), 2.2, 1.6, fc=INK, ec="none"))
    ov.add_patch(Circle((x0 + 7, y), 1.25, fc=C["variant"] if plus else "white", ec=C["variant"], lw=0.6, zorder=5))


def text(ov, x, y, s, size=5, ha="left", **kw):
    ov.text(x, y, s, fontsize=size, ha=ha, va="baseline", **kw)


def rrect(ov, x, y, w, h, r, fc="none", ec=BOX, lw=0.5):
    ov.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


def glyph(ov, ch, x0, y_base, w, h, col):
    """Logo letter scaled into the box [x0, x0 + w] x [y_base - h, y_base] (y runs down the page)."""
    tp = TextPath((0, 0), ch, size=1, prop=BOLD)
    bb = tp.get_extents()
    tf = Affine2D().translate(-bb.x0, -bb.y0).scale(w / bb.width, -h / bb.height).translate(x0, y_base)
    ov.add_patch(PathPatch(tf.transform_path(tp), fc=col, ec="none", lw=0))


def panel(locus, tracks, variants):
    dx = 0 if locus.panel == "d" else 229.03
    X0 = 76 + dx
    fig = figure(234, 228)
    ov = overlay(fig, X0, 504)
    tx0, tx1, fr_r, ins0, ins1 = TX0 + dx, TX1 + dx, FR_R + dx, INS0 + dx, INS1 + dx
    sc = (ins1 - ins0) / locus.insert_length_bp
    X = lambda bp: (ins0 + ins1) / 2 + np.asarray(bp) * sc       # bp from the insert centre -> page x
    ymax = locus.y_max_pct

    def track(top, name):
        bot = top + TRACK_H
        Y = lambda v: bot - np.asarray(v) / ymax * TRACK_H
        t = tracks[tracks.track == name]
        ov.add_patch(Rectangle((X(locus.band_from_bp), top), X(locus.band_to_bp) - X(locus.band_from_bp), TRACK_H,
                               fc=BAND, ec="none"))
        hap = "driver" if "_driver" in name else "nondriver"
        plus = name in ("genomic_driver", "plasmid_driver_plus", "plasmid_nondriver_plus")
        for v in variants.itertuples():
            if v.driver_variant:
                show, base = plus, v.driver_hap_allele
            else:
                show = v.rarer_on == hap
                base = v.driver_hap_allele if hap == "driver" else v.nondriver_hap_allele
            if show:
                ov.plot([X(v.bp)] * 2, [top, bot], color=BASE[base], lw=0.9, dashes=(1.2, 1.0))
        if name.startswith("plasmid"):
            ov.plot([tx0, tx1], [Y(t.backbone_fire_pct.iloc[0])] * 2, color=C["grey"], lw=0.5, dashes=(0.5, 0.6))
        ov.plot(X(t.bp), Y(t.footprint_pct), color=C["footprint"], lw=0.6)
        ov.plot(X(t.bp), Y(t.fire_pct), color=C["fire"], lw=0.6)
        ov.plot([tx0, tx0], [top, bot], color="black", lw=0.5)
        for v in (0, 50):
            ov.plot([tx0 - 2, tx0], [Y(v)] * 2, color="black", lw=0.5)
            text(ov, tx0 - 3.5, Y(v) + CAP / 2 * 5, str(v), ha="right")
        icon(ov, tx0 + 2.5, top + 3.42, name)

    def frame(name, top, bot):
        fill, stroke, tcol = PILLS[name]
        rrect(ov, tx0, top, fr_r - tx0, bot - top, 2.4)
        pw = TextPath((0, 0), name, size=5.5, prop=BOLD).get_extents().width + 6
        rrect(ov, tx0 + 6, top - 3.8, pw, 7.6, 3.8, fc=fill, ec=stroke)
        text(ov, tx0 + 6 + pw / 2, top + CAP / 2 * 5.5, name, 5.5, "center", fontweight="bold", color=tcol)

    # genomic frame, key, insert arrow, plasmid frame
    for k, name in enumerate(GENOMIC):
        track(TOP + k * TRACK_DY, name)
    g_bot = TOP + TRACK_DY + TRACK_H
    frame("Genomic", TOP - 4.27, g_bot + 1.42)
    for x_t, lab, col in ((160.25, "FIRE", C["fire"]), (187.75, "TF footprint (20–60 bp)", C["footprint"])):
        ov.plot([x_t + dx - 9, x_t + dx - 2], [TOP - 4.27 - 4.1] * 2, color=col, lw=0.8)
        text(ov, x_t + dx, TOP - 4.27 - 2.3, lab, fontweight="bold", color="#13293d")
    a = g_bot + 1.42 + 2                       # "Inserted FIRE peak sequence" arrow
    ov.add_patch(Polygon([(ins0, a + 1), (ins1 - 4, a + 1), (ins1 - 4, a), (ins1, a + 4), (ins1 - 4, a + 8),
                          (ins1 - 4, a + 7), (ins0, a + 7)], fc=C["driver"], ec="none"))
    text(ov, (ins0 + ins1 - 4) / 2, a + 5.75, "Inserted FIRE peak sequence", ha="center", fontweight="bold",
         color="white")
    p_top = a + 8 + 4.7 + 4.27
    for k, name in enumerate(PLASMID):
        track(p_top + k * TRACK_DY, name)
    p_bot = p_top + 3 * TRACK_DY + TRACK_H
    frame("Plasmid", p_top - 4.27, p_bot + 0.94)
    ov.text(86.17 + dx, (TOP + p_bot) / 2, "Reads with FIRE / TF footprint (%)", fontsize=5.5, rotation=90,
            rotation_mode="anchor", ha="center", va="baseline")

    # bp axis (0 = centre of the inserted peak sequence)
    ay = p_bot + 0.94 + 3.0
    ov.plot([tx0, tx1], [ay, ay], color="black", lw=0.5)
    for v in (-100, 0, 100):
        ov.plot([X(v)] * 2, [ay, ay + 2], color="black", lw=0.5)
        text(ov, X(v), ay + 7.2, f"{v}".replace("-", "−"), ha="center")
    text(ov, tx1 + 6, ay + 7.2, "(bp)")

    # motif logo (JASPAR) over the driver (+) and non-driver (-) sequences
    m = read_meme(DATA / f"{locus.jaspar_id}.meme")
    if locus.motif_strand == "-":
        m = m[::-1, ::-1]                      # reverse complement: ACGT columns reversed = TGCA
    rows = [locus.logo_driver_plus, locus.logo_nondriver_minus]
    n, bw = len(rows[0]), 6.5
    motif_cols = [c for c in range(locus.logo_first_motif_column, n) if rows[0][c] != "-"][:len(m)]
    fw = 15 + bw * n + 3 + 14 + 3.5
    top = ay + 14
    fx0 = (tx0 + fr_r) / 2 - fw / 2
    lx0 = fx0 + 15
    lb = top + 5 + 9                           # logo baseline; 9 pt = 2 bits
    seq_y = lb + 1.5
    rrect(ov, fx0, top, fw, seq_y + 12 + 0.72 + 1.5 - top, 2.4, fc="white")
    ic = 2 + np.sum(np.where(m > 0, m * np.log2(np.where(m > 0, m, 1)), 0), axis=1)
    for col, prob, h in zip(motif_cols, m, ic):
        yb = lb
        for k in np.argsort(prob):
            if prob[k] * h > 0.02:
                glyph(ov, "ACGT"[k], lx0 + (col + 0.5) * bw - 0.44 * bw, yb, 0.88 * bw, prob[k] * h / 2 * 9,
                      BASE["ACGT"[k]])
                yb -= prob[k] * h / 2 * 9
    ov.plot([lx0, lx0], [top + 5, lb], color="black", lw=0.5)
    for v, yy in (("0", lb), ("2", top + 5)):
        ov.plot([lx0 - 2, lx0], [yy, yy], color="black", lw=0.5)
        text(ov, lx0 - 3.5, yy + CAP / 2 * 5, v, ha="right")
    ov.text(lx0 - 8.3, (top + 5 + lb) / 2, "Bits", fontsize=5, rotation=90, rotation_mode="anchor", ha="center",
            va="baseline")
    m0, m1 = motif_cols[0], motif_cols[-1] + 1
    diff = [c for c in range(n) if rows[0][c] != rows[1][c]]
    for r, (seq, track_name) in enumerate(zip(rows, ("plasmid_driver_plus", "plasmid_nondriver_minus"))):
        yc = seq_y + 3 + 6 * r
        for c, ch in enumerate(seq):
            var = c in diff
            col = BASE.get(ch, "#777777") if var and ch != "-" else "#777777" if var else INK if m0 <= c < m1 \
                else "#aaaaaa"
            text(ov, lx0 + (c + 0.5) * bw, yc + CAP / 2 * 5, "–" if ch == "-" else ch, ha="center", color=col,
                 fontweight="bold" if var else "normal")
        icon(ov, lx0 + bw * n + 3, yc, track_name)
    for c in diff:
        ov.add_patch(Rectangle((lx0 + c * bw, seq_y - 0.72), bw, 13.44, fc="none", ec=INK, lw=0.4))
    pw = TextPath((0, 0), locus.motif, size=5.5, prop=FontProperties(family=FONT)).get_extents().width + 6
    pcx = lx0 + (m0 + m1) / 2 * bw
    rrect(ov, pcx - pw / 2, top - 3.8, pw, 7.6, 3.8, fc="white")
    text(ov, pcx, top + CAP / 2 * 5.5, locus.motif, 5.5, "center")
    ov.add_patch(Polygon([(X(locus.band_from_bp), p_bot), (X(locus.band_to_bp), p_bot), (lx0 + m1 * bw, top),
                          (lx0 + m0 * bw, top)], fc=BAND, alpha=0.6, ec="none", zorder=0))
    save(fig, "main_figure", f"fig4{locus.panel}")


loci = pd.read_csv(DATA / "example_loci.tsv", sep="\t")
tr = pd.read_csv(DATA / "example_loci_tracks.tsv", sep="\t")
va = pd.read_csv(DATA / "example_loci_variants.tsv", sep="\t")
for locus in loci.itertuples():
    panel(locus, tr[tr.panel == locus.panel], va[va.panel == locus.panel])
