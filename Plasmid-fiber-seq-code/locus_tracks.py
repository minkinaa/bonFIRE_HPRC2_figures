"""Drawing pieces shared by the locus-track figures (Fig. 4d, e and the XL9 and LTR13 track figures).

Everything is drawn on a full-figure overlay whose units are points with y running down the page (plotstyle.overlay),
so positions can be read off the final figures. Track values are percentages of reads.
"""
import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

from plotstyle import COLORS, FONT

C = COLORS
BASE = {**C["base"], "-": "#545454"}
BAND, BOX, INK = "#e4e4e4", "#a3a3a3", C["ink"]
PILLS = {"Genomic": ("#e5eff7", "#7d9fbd", "#1e3a52"), "Plasmid": ("#f6ede2", "#bc966b", "#4a351c")}
ICONS = {  # allele icon: haplotype colour, driver variant present, non-driver background (black bar)
    "driver_plus": ("driver", True, False), "driver_minus": ("driver", False, False),
    "nondriver_plus": ("nondriver", True, True), "nondriver_minus": ("nondriver", False, True)}
REGULAR, BOLD = FontProperties(family=FONT), FontProperties(family=FONT, weight="bold")
CAP = 0.716                                    # Arial cap height / font size, to centre text on a y
TRACK_H, TRACK_DY = 20.425, 23.28              # track height and pitch
FR_TOP, FR_BOT_G, FR_BOT_P = 4.27, 1.42, 0.94  # frame margins above / below the genomic and plasmid tracks


def read_meme(path):
    rows = [list(map(float, l.split())) for l in path.read_text().splitlines()
            if l.strip() and l.strip()[0] in "0123456789" and len(l.split()) == 4]
    return np.array(rows)


def width(s, size, bold=False):
    return TextPath((0, 0), s, size=size, prop=BOLD if bold else REGULAR).get_extents().width


def text(ov, x, y, s, size=5, ha="left", **kw):
    ov.text(x, y, s, fontsize=size, ha=ha, va="baseline", **kw)


def rrect(ov, x, y, w, h, r, fc="none", ec=BOX, lw=0.5):
    ov.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


def icon(ov, x0, y, allele):
    hap, plus, background = ICONS[allele]
    ov.plot([x0, x0 + 14], [y, y], color=C[hap], lw=1.6, solid_capstyle="butt")
    if background:                             # black bar = other variant(s) of the non-driver haplotype
        ov.add_patch(Rectangle((x0 + 10.8, y - 0.8), 2.2, 1.6, fc=INK, ec="none"))
    ov.add_patch(Circle((x0 + 7, y), 1.25, fc=C["variant"] if plus else "white", ec=C["variant"], lw=0.6, zorder=5))


def glyph(ov, ch, x0, y_base, w, h, col):
    """Logo letter scaled into the box [x0, x0 + w] x [y_base - h, y_base] (y runs down the page)."""
    tp = TextPath((0, 0), ch, size=1, prop=BOLD)
    bb = tp.get_extents()
    tf = Affine2D().translate(-bb.x0, -bb.y0).scale(w / bb.width, -h / bb.height).translate(x0, y_base)
    ov.add_patch(PathPatch(tf.transform_path(tp), fc=col, ec="none", lw=0))


def track(ov, top, tx0, tx1, x, fire, footprint, ymax, bands=(), vlines=(), backbone=None, allele=None):
    """One track: grey motif bands, dotted variant lines (x, colour), backbone FIRE level, footprint and FIRE lines,
    y axis with 0 and 50 ticks, and the allele icon."""
    bot = top + TRACK_H
    Y = lambda v: bot - np.asarray(v) / ymax * TRACK_H
    for a, b in bands:
        ov.add_patch(Rectangle((a, top), b - a, TRACK_H, fc=BAND, ec="none"))
    for xv, col in vlines:
        ov.plot([xv, xv], [top, bot], color=col, lw=0.9, dashes=(1.2, 1.0))
    if backbone is not None:
        ov.plot([tx0, tx1], [Y(backbone)] * 2, color=C["grey"], lw=0.5, dashes=(0.5, 0.6))
    ov.plot(x, Y(footprint), color=C["footprint"], lw=0.6)
    ov.plot(x, Y(fire), color=C["fire"], lw=0.6)
    ov.plot([tx0, tx0], [top, bot], color="black", lw=0.5)
    for v in (0, 50):
        ov.plot([tx0 - 2, tx0], [Y(v)] * 2, color="black", lw=0.5)
        text(ov, tx0 - 3.5, Y(v) + CAP / 2 * 5, str(v), ha="right")
    if allele:
        icon(ov, tx0 + 2.5, top + 3.42, allele)


def frame(ov, name, tx0, fr_r, top, bot):
    fill, stroke, tcol = PILLS[name]
    rrect(ov, tx0, top, fr_r - tx0, bot - top, 2.4)
    pw = width(name, 5.5, bold=True) + 6
    rrect(ov, tx0 + 6, top - 3.8, pw, 7.6, 3.8, fc=fill, ec=stroke)
    text(ov, tx0 + 6 + pw / 2, top + CAP / 2 * 5.5, name, 5.5, "center", fontweight="bold", color=tcol)


def key(ov, x_fire, x_footprint, frame_top):
    """'FIRE' and 'TF footprint (20-60 bp)' line key above the first frame."""
    for x_t, lab, col in ((x_fire, "FIRE", C["fire"]), (x_footprint, "TF footprint (20–60 bp)", C["footprint"])):
        ov.plot([x_t - 9, x_t - 2], [frame_top - 4.1] * 2, color=col, lw=0.8)
        text(ov, x_t, frame_top - 2.3, lab, fontweight="bold", color="#13293d")


def arrow(ov, xa, xb, top, label):
    """Orange arrow under the genomic frame marking the inserted sequence."""
    ov.add_patch(Polygon([(xa, top + 1), (xb - 4, top + 1), (xb - 4, top), (xb, top + 4), (xb - 4, top + 8),
                          (xb - 4, top + 7), (xa, top + 7)], fc=C["driver"], ec="none"))
    text(ov, (xa + xb - 4) / 2, top + 5.75, label, ha="center", fontweight="bold", color="white")


def axis(ov, y, tx0, tx1, ticks, unit_x=None):
    """bp axis: ticks = [(x, value)]; '(bp)' after the last label."""
    ov.plot([tx0, tx1], [y, y], color="black", lw=0.5)
    last = tx1
    for xv, v in ticks:
        ov.plot([xv, xv], [y, y + 2], color="black", lw=0.5)
        lab = f"{v:,}".replace("-", "−")
        text(ov, xv, y + 7.2, lab, ha="center")
        last = max(last, xv + width(lab, 5) / 2)
    text(ov, unit_x if unit_x is not None else max(tx1 + 6, last + 3), y + 7.2, "(bp)")


def motif_box(ov, top, fx0, rows, m, motif_cols, name, bw=6.5, bits=True, icons=None, labels=None, vbox=(),
              pill_x=None):
    """Motif logo over aligned sequence rows. motif_cols = the row columns the matrix columns sit on, in order; m is
    in display orientation. Columns where the rows differ are bold in base colour. Returns the x range of the motif
    columns and the box bottom."""
    n = len(rows[0])
    lab_w = max(width(s, 5.5) for s in labels) if labels else 14 if icons else 0
    left = 15 if bits else 4
    fw = left + bw * n + (3 + lab_w + 3.5 if lab_w else 3)
    lx0 = fx0 + left
    lb = top + 5 + 9                           # logo baseline; 9 pt = 2 bits
    seq_y = lb + 1.5
    bot = seq_y + 6 * len(rows) + 0.72 + 1.5
    rrect(ov, fx0, top, fw, bot - top, 2.4, fc="white")
    ic = 2 + np.sum(np.where(m > 0, m * np.log2(np.where(m > 0, m, 1)), 0), axis=1)
    for col, prob, h in zip(motif_cols, m, ic):
        yb = lb
        for k in np.argsort(prob):
            if prob[k] * h > 0.02:
                glyph(ov, "ACGT"[k], lx0 + (col + 0.5) * bw - 0.44 * bw, yb, 0.88 * bw, prob[k] * h / 2 * 9,
                      BASE["ACGT"[k]])
                yb -= prob[k] * h / 2 * 9
    if bits:
        ov.plot([lx0, lx0], [top + 5, lb], color="black", lw=0.5)
        for v, yy in (("0", lb), ("2", top + 5)):
            ov.plot([lx0 - 2, lx0], [yy, yy], color="black", lw=0.5)
            text(ov, lx0 - 3.5, yy + CAP / 2 * 5, v, ha="right")
        ov.text(lx0 - 8.3, (top + 5 + lb) / 2, "Bits", fontsize=5, rotation=90, rotation_mode="anchor",
                ha="center", va="baseline")
    m0, m1 = motif_cols[0], motif_cols[-1] + 1
    diff = [c for c in range(n) if len({r[c] for r in rows}) > 1]
    for r, seq in enumerate(rows):
        yc = seq_y + 3 + 6 * r
        for c, ch in enumerate(seq):
            var = c in diff
            col = BASE.get(ch, "#777777") if var and ch != "-" else "#777777" if var else INK if m0 <= c < m1 \
                else "#aaaaaa"
            text(ov, lx0 + (c + 0.5) * bw, yc + CAP / 2 * 5, "–" if ch == "-" else ch, ha="center", color=col,
                 fontweight="bold" if var else "normal")
        if icons:
            icon(ov, lx0 + bw * n + 3, yc, icons[r])
        elif labels:
            text(ov, lx0 + bw * n + 3, yc + CAP / 2 * 5.5, labels[r], 5.5)
    for c in vbox:
        ov.add_patch(Rectangle((lx0 + c * bw, seq_y - 0.72), bw, 6 * len(rows) + 1.44, fc="none", ec=INK, lw=0.4))
    pw = width(name, 5.5) + 6
    pcx = lx0 + (m0 + m1) / 2 * bw if pill_x is None else pill_x
    pcx = min(max(pcx, fx0 + pw / 2 + 3), fx0 + fw - pw / 2 - 3)
    rrect(ov, pcx - pw / 2, top - 3.8, pw, 7.6, 3.8, fc="white")
    text(ov, pcx, top + CAP / 2 * 5.5, name, 5.5, "center")
    return (lx0 + m0 * bw, lx0 + m1 * bw), bot


def box_width(n, bw=6.5, bits=True, icons=False, labels=None):
    lab_w = max(width(s, 5.5) for s in labels) if labels else 14 if icons else 0
    return (15 if bits else 4) + bw * n + (3 + lab_w + 3.5 if lab_w else 3)


def wedge(ov, band, y0, cols, y1):
    """Grey wedge from a motif band in the tracks (x range at y0) down to its logo columns (x range at y1)."""
    ov.add_patch(Polygon([(band[0], y0), (band[1], y0), (cols[1], y1), (cols[0], y1)], fc=BAND, alpha=0.6,
                         ec="none", zorder=0))
