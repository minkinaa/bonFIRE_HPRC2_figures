#!/usr/bin/env python3
"""XL9 and LTR13 locus panels in the CURRENT style of main-figure panels d / e (user 2026-11-23: "match the most recent
main figure colors, with FIRE being red and TF's being blue"; XL9 "exact layout as panels d and e" plus a second
version with "the driver and non-driver haplotypes in the same plot"; LTR13 "cropped to only encompass the LTR13
region").

Reference = Writing/plasmid_fiberseq_main_figure_edited_2026-11-16.svg (the Illustrator master's d / e after the s100
edits). Every position below was measured there, in panel d's layer coordinates (page = layer + (14.721, 153.75)), so
the SVGs written here paste in place over panel d of the master (translate by (229.03, 0) for panel e):
  left block   haplotype tree x 87.0-111.4, leaders to 112.7, MSA x 114.2-264.2, 78 rows from y 300.76 at a 0.71923 pt
               pitch (row bands 0.588 pt), % FIRE column x 267.2-277.2 (Reds bins), "Driver variant" arrow above the
               MSA, "% FIRE" above and the 0-100 colour bar below the column. Data from the user's web-tool PDF
               (drivers.zip) read by s53_c_left_from_tool_pdf.read_tool (tree, carriers, MSA variant cells, % FIRE).
  tracks       x 87.03-274.23; 20.425 pt tall, 23.28 pt apart; genomic tops 369.71 / 392.99, plasmid tops 433.81 ...
               503.65; FIRE #de645c, TF footprint #3a789a (0.6 pt; TF under FIRE), background FIRE (plasmid) #999999
               0.5 pt dashed 0.5 / 0.6; grey band #e4e4e4 over the motif shown; dotted variant lines (0.9 pt, dash
               1.2 / 1.0) where the track's allele differs from the MSA consensus, coloured by that allele's base
               (A #2e9e44, C #1f6fb5, G #f2a100, T #d62728, gap #545454), as the master's d / e.
               x scale: the insert spans the MSA's x range (114.2-264.2), as in the master; axis in bp from the
               driver variant.
  frames       rounded 2.4, #a3a3a3 0.5 pt; pills tinted (Genomic #e5eff7 / #7d9fbd / bold #1e3a52; Plasmid #f6ede2 /
               #bc966b / bold #4a351c); key "FIRE / TF footprint (20-60 bp)" above the first frame (bold 5 pt #13293d);
               allele icons 14 pt (edit 1 rule); orange "Inserted FIRE peak sequence" arrow between the frames.
  motif        frame under the tracks, logo (9 pt) + allele rows (6 pt each) with icons on the right, the TF in a
               white pill on the frame's top edge, a grey wedge (#e4e4e4, 60%) from the band to the motif columns.
Versions:
  xl9_v1  exact d / e layout: genomic Driver + / Non-driver -, plasmid Driver + / Driver - / Non-driver + / Non-driver -
  xl9_v2  haplotypes overlaid: genomic one track (Driver + solid, Non-driver - dashed); plasmid "+" track (Driver +
          solid, Non-driver + dashed) and "-" track (Driver - solid, Non-driver - dashed). Dotted line: the driver
          variant only (base colour), in tracks whose alleles carry it (user 2026-11-23: "remove all variants in the
          plot other than the driver variant"). Legend in each track's top-right corner (user: "move them back
          there and shift the legends to the top right of the boxes so they don't overlap the data"): allele icon +
          its line style (solid / dashed); the script asserts the legend clears the data under it.
  ltr13   one plasmid track (PS01779 construct HERV, no SV40 enhancer; s109), window = the 1,004 bp insert only,
          in construct orientation (LTR13 on the minus strand; element arrow still points right, user; axis = bp from its 5' end); no genomic tracks or left
          block (not placed in the genome; single allele); motif = the CTCF match under its one TF footprint (s110).
Data: XL9 plasmid = s13 output (examples/XL9/plasmid_full_profiles.tsv.gz; Figure A core filter; counts asserted against
  Figure BG loci.tsv by s13); XL9 genomic = s57 --m6a-window output (reads carrying the exact driver / non-driver insert,
  m6A / AT 0.02-0.3; the source of the master's d / e genomic tracks); motif = JASPAR MA0139.2 (CTCF; as panel d),
  p from examples_v14/motif_changes.tsv (s11, v14 databases).
Y scale: 0-70% as d / e, raised to 0-80% for XL9 (its non-driver genomic track reaches 77% inside the window); ticks 0 / 50.
Outputs output/locus_views/<XL9|LTR13>/figure/<version>.{svg,png} + <version>_source.tsv
Usage: s112_locus_panels_master_style.py      (general env; PyMuPDF on PYTHONPATH; rsvg-convert from fiberseq-qc)
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from matplotlib import font_manager
from matplotlib.path import Path as MPath
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import motif_db as mdb  # noqa: E402
from s16_panels_cd import matrix  # noqa: E402

RSVG = "/mmfs1/home/bmallo/miniconda3/envs/fiberseq-qc/bin/rsvg-convert"
FONT = font_manager.FontProperties(fname=str(ROOT / "scripts/fonts/Arimo-Regular.ttf"))
FONT_B = font_manager.FontProperties(fname=str(ROOT / "scripts/fonts/Arimo-Bold.ttf"))
FAM = 'font-family="Arial, Helvetica, sans-serif"'
CAP = 0.716
# colours (master after s100)
FIRE_C, TF_C, BG_C, BAND_C, BOX_C, INK, TXT_K = "#de645c", "#3a789a", "#999999", "#e4e4e4", "#a3a3a3", "#2e2e2e", "#13293d"
PILL = {"Genomic": ("#e5eff7", "#7d9fbd", "#1e3a52"), "Plasmid": ("#f6ede2", "#bc966b", "#4a351c")}
BASE_C = {"A": "#2e9e44", "C": "#1f6fb5", "G": "#f2a100", "T": "#d62728", "-": "#545454"}
REDS = ["#ffffff", "#fff5f0", "#fee0d2", "#fcbba1", "#fc9272", "#fb6a4a", "#ef3b2c", "#cb181d", "#a50f15", "#67000d"]
DRV, NDR, VAR = "#D97836", "#56B4E9", "#7F3F98"
ICON = {"dbw": (DRV, True, False), "dbo": (DRV, False, False), "obw": (NDR, True, True), "obo": (NDR, False, True)}
# geometry (panel d layer coordinates, measured in the master)
TX0, TX1 = 87.03, 274.23
MSA_X0, MSA_X1 = 114.2, 264.2
TRACK_H, TRACK_DY = 20.425, 23.28
GEN_TOP = 369.71
FR_TOP, FR_BOT_G, FR_BOT_P, FR_R = 4.27, 1.42, 0.94, 277.19
ROW0, PITCH, ROWH = 300.76, 0.71923, 0.588
TREE_X0, TREE_X1, LEAD_X1 = 87.0, 111.4, 112.7
HEAT_X0, HEAT_X1 = 267.2, 277.2
T_MSA = (1073.5, 2255.5)
YT_X = 71.45
INS0_MAIN = 3617
DASH_ND = "1.6,0.9"                     # non-driver haplotype line in the overlay version


def tw(s: str, size: float, bold: bool = False) -> float:
    return TextPath((0, 0), s, size=size, prop=FONT_B if bold else FONT).get_extents().width


def text(x, y, s, size=5.0, anchor="start", bold=False, fill="#000000", extra=""):
    w = ' font-weight="bold"' if bold else ""
    s = s.replace("&", "&amp;").replace("<", "&lt;")
    return (f'<text x="{x:.3f}" y="{y:.3f}" font-size="{size}" {FAM}{w} fill="{fill}" text-anchor="{anchor}"'
            f'{extra}>{s}</text>')


def rrect(x, y, w, h, r, fill="none", stroke=BOX_C, sw=0.5, gid=""):
    return (f'<rect id="{gid}" x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" rx="{r}" ry="{r}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{sw}"/>')


def polyline(xs, ys, col, sw=0.6, dash=None, gid=""):
    """Polyline(s) through finite points; NaN breaks the line."""
    out, seg = [], []
    for x, y in zip(xs, ys):
        if np.isfinite(y):
            seg.append(f"{x:.3f},{y:.3f}")
        elif seg:
            out.append(seg); seg = []
    if seg:
        out.append(seg)
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return "".join(f'<polyline id="{gid}-{i}" points="{" ".join(s)}" fill="none" stroke="{col}" stroke-width="{sw}" '
                   f'stroke-linejoin="miter"{d}/>' for i, s in enumerate(out) if len(s) > 1)


def glyph(ch: str, x0: float, y_base: float, w: float, h: float, col: str, gid: str) -> str:
    """Logo letter scaled into the box [x0, x0 + w] x [y_base - h, y_base] (y down)."""
    tp = TextPath((0, 0), ch, size=1, prop=FONT_B)
    bb = tp.get_extents()
    tf = Affine2D().translate(-bb.x0, -bb.y0).scale(w / bb.width, -h / bb.height).translate(x0, y_base)
    p = tf.transform_path(tp)
    d, i = [], 0
    verts, codes = p.vertices, p.codes
    while i < len(verts):
        c = codes[i]
        if c == MPath.MOVETO:
            d.append(f"M{verts[i][0]:.3f} {verts[i][1]:.3f}"); i += 1
        elif c == MPath.LINETO:
            d.append(f"L{verts[i][0]:.3f} {verts[i][1]:.3f}"); i += 1
        elif c == MPath.CURVE3:
            d.append(f"Q{verts[i][0]:.3f} {verts[i][1]:.3f} {verts[i + 1][0]:.3f} {verts[i + 1][1]:.3f}"); i += 2
        elif c == MPath.CURVE4:
            d.append(f"C{verts[i][0]:.3f} {verts[i][1]:.3f} {verts[i + 1][0]:.3f} {verts[i + 1][1]:.3f} "
                     f"{verts[i + 2][0]:.3f} {verts[i + 2][1]:.3f}"); i += 3
        else:
            d.append("Z"); i += 1
    return f'<path id="{gid}" d="{" ".join(d)}" fill="{col}"/>'


def icon(x0, y, code, gid):
    """Allele icon (master edit 1): 14 pt haplotype line, purple driver dot (filled = +), 2.2 pt ink bar on non-driver."""
    col, plus, bg = ICON[code]
    s = f'<g id="{gid}"><line x1="{x0:.3f}" y1="{y:.3f}" x2="{x0 + 14:.3f}" y2="{y:.3f}" stroke="{col}" stroke-width="1.6"/>'
    if bg:
        s += f'<rect x="{x0 + 10.8:.3f}" y="{y - 0.8:.3f}" width="2.2" height="1.6" fill="{INK}"/>'
    s += (f'<circle cx="{x0 + 7:.3f}" cy="{y:.3f}" r="1.25" fill="{VAR if plus else "#ffffff"}" stroke="{VAR}" '
          f'stroke-width="0.6"/></g>')
    return s


class Locus:
    """Sequences, profiles and per-allele variant lines of one locus, in contig coordinates (0-based)."""


def xl9_locus() -> Locus:
    import s53_c_left_from_tool_pdf as s53
    L = Locus()
    L.key, L.peak = "XL9", "chr6_32451902_32452150"
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    al = ix[ix.peak_id == L.peak].set_index("role")
    code = {"driver_bg_with": "dbw", "driver_bg_without": "dbo", "outgroup_bg_with": "obw", "outgroup_bg_without": "obo"}
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as fa:
        L.ins = {code[r]: fa.fetch(al.loc[r, "contig"]).upper()[al.loc[r, "insert_start"]:al.loc[r, "insert_end"]]
                 for r in al.index}
        L.full_dbw = fa.fetch(al.loc["driver_bg_with", "contig"]).upper()
    assert set(al.insert_start) == {INS0_MAIN} and len({len(s) for s in L.ins.values()}) == 1   # SNV locus
    L.ins0, L.n = INS0_MAIN, len(L.ins["dbw"])
    diff = lambda a, b: [i for i in range(L.n) if L.ins[a][i] != L.ins[b][i]]
    assert len(diff("dbw", "dbo")) == 1 and diff("dbw", "dbo") == diff("obw", "obo")
    L.snv = diff("dbw", "dbo")[0]
    L.bgdiff = [i for i in diff("dbw", "obw")]
    # left block + consensus from the tool PDF: the source haplotype rows of the driver / non-driver alleles
    pdf = ROOT / f"output/plasmid_background/examples/search_c2/driver_pdfs/{L.peak}.pdf"
    L.tool = t = s53.read_tool(pdf)
    src = {c: al.loc[r, "contig"].split("_", 4)[-1] for r, c in code.items()}          # e.g. HG02572_1
    rows = {c: t["names"].index(src[c]) for c in ("dbw", "obo")}
    assert rows["dbw"] in t["carriers"] and rows["obo"] not in t["carriers"]
    dcol = int(round(t["drv_pos"]))
    cons = {}                                          # insert position -> MSA consensus base (positions that differ)
    for c in ("dbw", "obo"):
        cells = sorted((p, b) for k, p, _, b in t["var"] if k == rows[c])
        gaps = [p for p, b in cells if b == "-"]
        for p, b in cells:
            if b == "-":
                continue
            sh = (p - dcol) - (sum(1 for g in gaps if dcol < g < p) if p > dcol else -sum(1 for g in gaps if p < g < dcol))
            pos = L.snv + sh
            assert L.ins[c][pos] == b, (c, p, pos, L.ins[c][pos], b)          # the coloured cell is this allele's base
            cons.setdefault(pos, set()).add(c)
    L.nonconsensus = cons                              # positions where that natural haplotype differs from consensus
    allpos = sorted(set(L.bgdiff) | {L.snv})
    for i in allpos:
        assert i in cons, f"no MSA cell for a differing position {i}"      # every allele difference is placed
    # consensus base at each differing position: the natural haplotype not coloured there
    L.cons = {i: (L.ins["obo"][i] if "obo" not in cons[i] else L.ins["dbw"][i] if "dbw" not in cons[i] else None)
              for i in allpos}
    L.lines = {c: [(L.ins0 + i, L.ins[c][i]) for i in allpos if L.cons[i] is None or L.ins[c][i] != L.cons[i]]
               for c in L.ins}
    # profiles
    pf = pd.read_csv(ROOT / "output/plasmid_background/examples/XL9/plasmid_full_profiles.tsv.gz", sep="\t")
    L.plasmid = {c: g.sort_values("pos1").set_index("pos1") for c, g in pf.groupby("allele")}
    gp = pd.read_csv(ROOT / "output/plasmid_background/examples/genomic_exact_haplotype_m6a/profiles_xl9.tsv", sep="\t")
    el = gp[gp.in_element]
    assert el.plasmid_equiv_pos1.min() == L.ins0 + 1 and abs(len(el) - L.n) <= 5
    L.genomic = {"dbw": gp.rename(columns={"plus_fire_share": "fire_share", "plus_tf_share": "tf_share",
                                           "plus_coverage": "coverage"}).set_index("plasmid_equiv_pos1"),
                 "obo": gp.rename(columns={"minus_fire_share": "fire_share", "minus_tf_share": "tf_share",
                                           "minus_coverage": "coverage"}).set_index("plasmid_equiv_pos1")}
    L.gsum = pd.read_csv(ROOT / "output/plasmid_background/examples/genomic_exact_haplotype_m6a/summary_xl9.tsv",
                         sep="\t").set_index("group")
    L.L08 = (2081, 2273)
    # motif: JASPAR MA0139.2 (CTCF) from the v14 scan, driver background
    mc = pd.read_csv(mdb.EXAMPLES / "motif_changes.tsv", sep="\t")
    row = mc[(mc.locus == L.peak) & (mc.bg == "driver") & (mc.db == "JASPAR") & (mc.motif_id == "MA0139.2")].iloc[0]
    L.motif_row = row
    carrier = L.ins["dbw"] if row.p_with <= row.p_without else L.ins["dbo"]
    site = row.hit_seq if row.strand == "+" else rc(row.hit_seq)
    hits = [k.start() for k in re.finditer(f"(?={site})", carrier)]
    assert len(hits) == 1
    m = matrix(mdb.DBS["JASPAR"], "MA0139.2")
    if row.strand == "-":
        m = m[::-1, ::-1]
    L.m, L.m0, L.m1 = m, L.ins0 + hits[0], L.ins0 + hits[0] + len(site)
    assert L.m0 <= L.ins0 + L.snv < L.m1
    L.motif_name = "CTCF"
    # NFI: the motif the non-driver background variants create under the non-driver-only footprint (s113; JASPAR, as
    # the CTCF logo; MA1527.2 = NFIC, the best JASPAR NFI hit)
    g = pd.read_csv(ROOT / "output/locus_views/XL9/nondriver_motif_gain_v14/gained.tsv", sep="\t")
    L.nfi_row = n_ = g[(g.db == "JASPAR") & (g.motif_id == "MA1527.2")].sort_values("obo").iloc[0]
    site = n_.obw_seq if n_.strand == "+" else rc(n_.obw_seq)
    hits = [k.start() for k in re.finditer(f"(?={site})", L.ins["obo"])]
    assert len(hits) == 1 and site not in L.ins["dbw"]
    nm = matrix(mdb.DBS["JASPAR"], "MA1527.2")
    L.nm = nm[::-1, ::-1] if n_.strand == "-" else nm
    L.n0, L.n1 = L.ins0 + hits[0], L.ins0 + hits[0] + len(site)
    assert L.m1 <= L.n0
    L.ymax = 0.8
    L.chm13 = "chr6:32,451,903–32,452,150"
    return L


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# ---------------------------------------------------------------- drawing
class Fig:
    def __init__(self):
        self.g = []

    def add(self, gid, body):
        self.g.append(f'<g id="{gid}">{body}</g>')

    def write(self, path: Path, box):
        x0, y0, x1, y1 = box
        w, h = x1 - x0, y1 - y0
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f'<?xml version="1.0" encoding="utf-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" '
                        f'width="{w:.2f}pt" height="{h:.2f}pt" viewBox="{x0:.2f} {y0:.2f} {w:.2f} {h:.2f}">\n'
                        f'<rect id="background" x="{x0}" y="{y0}" width="{w}" height="{h}" fill="#ffffff"/>\n'
                        + "\n".join(self.g) + "\n</svg>\n")
        render(path)


def render(svg: Path) -> None:
    tmp = Path(tempfile.mkdtemp(prefix="s112_fc_"))
    (tmp / "fonts.conf").write_text(
        '<?xml version="1.0"?><!DOCTYPE fontconfig SYSTEM "fonts.dtd"><fontconfig>'
        '<include ignore_missing="yes">/etc/fonts/fonts.conf</include>'
        f'<dir>{ROOT / "scripts/fonts"}</dir><cachedir>{tmp / "cache"}</cachedir>'
        '<alias><family>Arial</family><prefer><family>Arimo</family></prefer></alias></fontconfig>')
    env = dict(os.environ, FONTCONFIG_FILE=str(tmp / "fonts.conf"))
    subprocess.run([RSVG, "-z", "8", "-b", "white", str(svg), "-o", str(svg.with_suffix(".png"))], check=True, env=env)
    import xml.etree.ElementTree as ET
    ET.parse(svg)                                      # parses as XML


def left_block(F: Fig, L: Locus) -> float:
    """Tree, MSA, % FIRE column, colour bar, driver arrow (master geometry). Returns the driver column x."""
    t = L.tool
    mx = lambda x: MSA_X0 + (x - T_MSA[0]) * (MSA_X1 - MSA_X0) / (T_MSA[1] - T_MSA[0])
    tx = lambda x: TREE_X0 + (x - t["root"]) * (TREE_X1 - TREE_X0) / (t["deep"] - t["root"])
    yc0, yc1 = t["yc"][0], t["yc"][-1]
    my = lambda y: ROW0 + ROWH / 2 + (y - yc0) * 77 * PITCH / (yc1 - yc0)
    ry = lambda k: ROW0 + k * PITCH
    seg = []
    for x1, y1, x2, y2, drv in sorted(t["seg"], key=lambda s: s[4]):
        seg.append(f'<line x1="{tx(x1):.3f}" y1="{my(y1):.3f}" x2="{tx(x2):.3f}" y2="{my(y2):.3f}" '
                   + ('stroke="#d62728" stroke-width="0.6"/>' if drv else 'stroke="#000000" stroke-width="0.3"/>'))
    F.add("tree", "".join(seg))
    lead, rows, heat, ticks = [], [], [], []
    for k in range(78):
        car = k in t["carriers"]
        y = ry(k) + ROWH / 2
        lead.append(f'<line x1="{tx(t["tips"][k]):.3f}" y1="{y:.3f}" x2="{LEAD_X1}" y2="{y:.3f}" '
                    f'stroke="{"#d62728" if car else "#9e9e9e"}" stroke-width="0.2"/>')
        rows.append(f'<rect x="{MSA_X0}" y="{ry(k):.3f}" width="{MSA_X1 - MSA_X0}" height="{ROWH}" fill="#ededed"/>')
        heat.append(f'<rect x="{HEAT_X0}" y="{300.7 + k * PITCH:.4f}" width="{HEAT_X1 - HEAT_X0}" height="{PITCH:.4f}" '
                    f'fill="{t["heat"][k]}"/>')
    cw = t["col_w"] * (MSA_X1 - MSA_X0) / (T_MSA[1] - T_MSA[0])
    for k, p, x, b in t["var"]:
        ticks.append(f'<rect x="{mx(x) - cw / 2:.3f}" y="{ry(k):.3f}" width="{cw:.4f}" height="{ROWH}" fill="{BASE_C[b]}"/>')
    F.add("leaders", "".join(lead))
    F.add("msa-rows", "".join(rows))
    F.add("msa-variants", "".join(ticks))
    F.add("heatmap", "".join(heat) + f'<rect x="{HEAT_X0}" y="300.7" width="{HEAT_X1 - HEAT_X0}" height="{78 * PITCH:.3f}" '
          f'fill="none" stroke="{INK}" stroke-width="0.4"/>')
    dx = mx(t["drv_x"])
    F.add("driver-arrow-top", f'<line x1="{dx:.3f}" y1="294.2" x2="{dx:.3f}" y2="298.1" stroke="{INK}" stroke-width="0.6"/>'
          f'<path d="M{dx - 1:.3f} 297.9 L{dx:.3f} 300.1 L{dx + 1:.3f} 297.9 Z" fill="{INK}"/>'
          + text(dx, 292.7, "Driver variant", 5.5, "middle"))
    hc = (HEAT_X0 + HEAT_X1) / 2
    F.add("fire-column-label", text(hc, 290.99, "%", 5.5, "middle") + text(hc, 295.48, "FIRE", 5.5, "middle"))
    cb = "".join(f'<rect x="{267.4 + 0.96 * i:.2f}" y="359.6" width="0.96" height="1.8" fill="{h}"/>' for i, h in enumerate(REDS))
    F.add("fire-scale", cb + f'<rect x="267.4" y="359.6" width="9.6" height="1.8" fill="none" stroke="{INK}" '
          f'stroke-width="0.3"/>' + text(266.4, 361.4, "0", 5, "end") + text(278.0, 361.4, "100", 5))
    return dx


def frame(F: Fig, name: str, top: float, bot: float):
    fill, stroke, tcol = PILL[name]
    pw = tw(name, 5.5, True) + 6
    F.add(f"frame-{name.lower()}", rrect(TX0, top, FR_R - TX0, bot - top, 2.4, gid=f"frame-{name.lower()}-box")
          + rrect(93.03, top - 3.8, pw, 7.6, 3.8, fill=fill, stroke=stroke, gid=f"pill-{name.lower()}")
          + text(93.03 + pw / 2, top + CAP / 2 * 5.5, name, 5.5, "middle", True, tcol))


def key(F: Fig, top: float):
    ly, ty = top - 4.1, top - 2.3
    s = ""
    for x_t, lab, col in ((145.53, "FIRE", FIRE_C), (173.03, "TF footprint (20–60 bp)", TF_C)):
        s += f'<line x1="{x_t - 9:.2f}" y1="{ly:.3f}" x2="{x_t - 2:.2f}" y2="{ly:.3f}" stroke="{col}" stroke-width="0.8"/>'
        s += text(x_t, ty, lab, 5, "start", True, TXT_K)
    F.add("line-key", s)


def track(F, gid, top, X, lo, hi, series, ymax, band=None, vlines=(), bb=None, icons=(), label=None, icons_right=False):
    """series: (positions 1-based, fire, tf, dash); X(p0) = x of contig base p0's left edge (window lo..hi, 0-based)."""
    bot = top + TRACK_H
    Y = lambda v: bot - v / ymax * TRACK_H
    s = ""
    for b_ in ([] if not band else band if isinstance(band[0], tuple) else [band]):
        xa, xb = sorted((X(b_[0]), X(b_[1])))
        s += f'<rect x="{xa:.3f}" y="{top:.3f}" width="{xb - xa:.3f}" height="{TRACK_H}" fill="{BAND_C}"/>'
    for p0, col in vlines:
        xv = (X(p0) + X(p0 + 1)) / 2
        s += (f'<line x1="{xv:.3f}" y1="{top:.3f}" x2="{xv:.3f}" y2="{bot:.3f}" stroke="{col}" stroke-width="0.9" '
              f'stroke-dasharray="1.2,1.0"/>')
    if bb is not None:
        s += (f'<line x1="{TX0}" y1="{Y(bb):.3f}" x2="{TX1}" y2="{Y(bb):.3f}" stroke="{BG_C}" stroke-width="0.5" '
              f'stroke-dasharray="0.5,0.6"/>')
    for j, (pos1, fire, tf, dash) in enumerate(series):
        keep = (pos1 - 1 >= lo) & (pos1 - 1 < hi)
        xs = [(X(p - 1) + X(p)) / 2 for p in pos1[keep]]
        assert np.nanmax(fire[keep]) <= ymax and np.nanmax(tf[keep]) <= ymax, (gid, np.nanmax(fire[keep]), np.nanmax(tf[keep]))
        s += polyline(xs, [Y(v) for v in tf[keep]], TF_C, dash=dash, gid=f"{gid}-tf-{j}")
    for j, (pos1, fire, tf, dash) in enumerate(series):
        keep = (pos1 - 1 >= lo) & (pos1 - 1 < hi)
        xs = [(X(p - 1) + X(p)) / 2 for p in pos1[keep]]
        s += polyline(xs, [Y(v) for v in fire[keep]], FIRE_C, dash=dash, gid=f"{gid}-fire-{j}")
    s += f'<line x1="{TX0}" y1="{top:.3f}" x2="{TX0}" y2="{bot:.3f}" stroke="#000000" stroke-width="0.5"/>'
    for v, lab in ((0, "0"), (0.5, "50")):
        s += f'<line x1="{TX0 - 2}" y1="{Y(v):.3f}" x2="{TX0}" y2="{Y(v):.3f}" stroke="#000000" stroke-width="0.5"/>'
        s += text(TX0 - 3.5, Y(v) + CAP / 2 * 5, lab, 5, "end")
    swatch = any(dash is not False for _, dash in icons)
    ix0 = TX1 - 1.5 - (16.47 + 7.5 if swatch else 14) if icons_right else 89.53
    y_first, pitch = (2.8, 3.8) if icons_right else (3.42, 4.6)   # top-right legend: tighter, clears the data
    for k, (code, dash) in enumerate(icons):
        y_ = top + y_first + pitch * k
        s += icon(ix0, y_, code, f"{gid}-icon-{k}")
        if dash is not False:                         # overlay version: line-style swatch after the icon
            d = f' stroke-dasharray="{dash}"' if dash else ""
            s += (f'<line x1="{ix0 + 16.47:.3f}" y1="{y_:.3f}" x2="{ix0 + 23.97:.3f}" y2="{y_:.3f}" stroke="{INK}" '
                  f'stroke-width="0.6"{d}/>')
    if icons and icons_right:                         # the legend must not overlap the data under it
        ix1 = ix0 + (23.97 if swatch else 14)
        y_leg = top + y_first + pitch * (len(icons) - 1) + 1.6
        vmax = max(np.nanmax(np.r_[f, t][np.isfinite(np.r_[f, t])]) for pos1, fire, tf, _ in series
                   for xs_ in [np.array([(X(p - 1) + X(p)) / 2 for p in pos1])]
                   for sel in [(xs_ >= ix0 - 1) & (xs_ <= ix1 + 1)]
                   for f, t in [(fire[sel], tf[sel])])
        print(f"  {gid}: legend bottom y {y_leg:.2f}, highest data under it y {Y(vmax):.2f} ({vmax:.0%})")
        assert Y(vmax) > y_leg + 0.5, (gid, "legend overlaps the data")
    if label:                                         # after the left icon when there is one (s117 0-read tracks)
        s += text(89.53 + (17 if icons and not icons_right else 0), top + 3.42 + CAP / 2 * 5, label, 5)
    F.add(gid, s)


def insert_arrow(F, y_top, xa, xb, label, right=True):
    y0, ym, y1 = y_top + 1, y_top + 4, y_top + 7
    if right:
        d = f"M{xa:.3f} {y0} L{xb - 4:.3f} {y0} L{xb - 4:.3f} {y_top} L{xb:.3f} {ym} L{xb - 4:.3f} {y_top + 8} L{xb - 4:.3f} {y1} L{xa:.3f} {y1} Z"
        xc = (xa + xb - 4) / 2
    else:                                              # head on the left (element on the minus strand of the plot)
        d = f"M{xb:.3f} {y0} L{xa + 4:.3f} {y0} L{xa + 4:.3f} {y_top} L{xa:.3f} {ym} L{xa + 4:.3f} {y_top + 8} L{xa + 4:.3f} {y1} L{xb:.3f} {y1} Z"
        xc = (xa + 4 + xb) / 2
    F.add("insert-arrow", f'<path d="{d}" fill="{DRV}"/>' + text(xc, y_top + 5.75, label, 5, "middle", True, "#ffffff"))


def bp_axis(F, y, X, zero, lo, hi, step, unit="(bp)", sign=1):
    s = f'<line x1="{TX0}" y1="{y:.3f}" x2="{TX1}" y2="{y:.3f}" stroke="#000000" stroke-width="0.5"/>'
    first = int(np.ceil((min(sign * (lo - zero), sign * (hi - zero))) / step) * step)
    for v in range(first, int(max(sign * (lo - zero), sign * (hi - zero))) + 1, step):
        p = zero + sign * v
        xv = X(p)
        if TX0 - 0.01 <= xv <= TX1 + 0.01:
            s += f'<line x1="{xv:.3f}" y1="{y:.3f}" x2="{xv:.3f}" y2="{y + 2:.3f}" stroke="#000000" stroke-width="0.5"/>'
            s += text(xv, y + 7.2, f"{v:,}".replace("-", "−"), 5, "middle")
    last = max([TX1] + [float(x_) + tw(l_, 5) / 2 for x_, l_ in
                        re.findall(r'x="([0-9.]+)" y="[0-9.]+" font-size="5" [^>]*text-anchor="middle">([^<]+)<', s)])
    s += text(max(TX1 + 6, last + 3), y + 7.2, unit, 5)          # clear of the last tick label
    F.add("bp-axis", s)


def motif_block(F, top, cols, rows, m, mcols, pill, pill_x, band_x, icons, row_labels=None, vbox=(), bw=6.5, fx0=None,
                bits=True, gid="motif"):
    """cols: list of (contig pos, ...) for the logo window; rows: list of row sequences over the window (strings);
    mcols: (first, last+1) column indices of the motif in the window; m: matrix in display orientation."""
    n = len(cols)
    lab_w = max((tw(r, 5.5) for r in row_labels), default=0) if row_labels else 14 if icons else 0
    left = 15 if bits else 4
    fw = left + bw * n + (3 + lab_w + 3.5 if lab_w else 3)
    if fx0 is None:
        fx0 = (TX0 + FR_R) / 2 - fw / 2
    lx0 = fx0 + left
    logo_y, seq_y = top + 5, top + 5 + 9 + 1.5
    nrow = len(rows)
    fy1 = seq_y + 6 * nrow + 0.72 + 1.5
    s = rrect(fx0, top, fw, fy1 - top, 2.4, gid=f"{gid}-frame")
    # logo
    ic = 2 + np.sum(np.where(m > 0, m * np.log2(np.where(m > 0, m, 1)), 0), axis=1)
    lb = logo_y + 9
    for j, (prob, h) in enumerate(zip(m, ic)):
        yb = lb
        cx = lx0 + (mcols[0] + j + 0.5) * bw
        for k in np.argsort(prob):
            hh = prob[k] * h / 2 * 9
            if prob[k] * h > 0.02:
                s += glyph("ACGT"[k], cx - 0.44 * bw, yb, 0.88 * bw, hh, BASE_C["ACGT"[k]],
                           f"{gid}-logo-{j}-{'ACGT'[k]}")
                yb -= hh
    if bits:
        s += f'<line x1="{lx0:.3f}" y1="{logo_y:.3f}" x2="{lx0:.3f}" y2="{lb:.3f}" stroke="#000000" stroke-width="0.5"/>'
        for v, yy in (("0", lb), ("2", logo_y)):
            s += f'<line x1="{lx0 - 2:.3f}" y1="{yy:.3f}" x2="{lx0:.3f}" y2="{yy:.3f}" stroke="#000000" stroke-width="0.5"/>'
            s += text(lx0 - 3.5, yy + CAP / 2 * 5, v, 5, "end")
        s += text(lx0 - 9.5, (logo_y + lb) / 2, "Bits", 5, "middle",
                  extra=f' transform="rotate(-90 {lx0 - 9.5:.3f} {(logo_y + lb) / 2:.3f})"')
    # sequences
    diffcols = [c for c in range(n) if len({r[c] for r in rows}) > 1]
    for r_, seq in enumerate(rows):
        yc = seq_y + 3 + 6 * r_
        for c in range(n):
            ch = seq[c]
            var = c in diffcols
            col = BASE_C.get(ch, "#777777") if var else (INK if mcols[0] <= c < mcols[1] else "#AAAAAA")
            s += text(lx0 + (c + 0.5) * bw, yc + CAP / 2 * 5, "–" if ch == "-" else ch, 5, "middle", var, col)
        if icons:
            s += icon(lx0 + bw * n + 3, yc, icons[r_], f"{gid}-row-icon-{r_}")
        elif row_labels:
            s += text(lx0 + bw * n + 3, yc + CAP / 2 * 5.5, row_labels[r_], 5.5)
    for c in vbox:
        s += (f'<rect x="{lx0 + c * bw:.3f}" y="{seq_y - 0.72:.3f}" width="{bw:.3f}" height="{6 * nrow + 1.44:.3f}" '
              f'fill="none" stroke="{INK}" stroke-width="0.4"/>')
    pw = tw(pill, 5.5) + 6
    if pill_x is None:                                 # centred over the motif columns
        pill_x = lx0 + (mcols[0] + mcols[1]) / 2 * bw
    pcx = min(max(pill_x, fx0 + pw / 2 + 3), fx0 + fw - pw / 2 - 3)
    s += rrect(pcx - pw / 2, top - 3.8, pw, 7.6, 3.8, fill="#ffffff", gid=f"{gid}-pill")
    s += text(pcx, top + CAP / 2 * 5.5, pill, 5.5, "middle")
    F.add(gid, s)
    return (lx0 + mcols[0] * bw, lx0 + mcols[1] * bw), fy1


def wedge(F, y0, y1, xa, xb, la, lb, gid="motif-highlight"):
    F.g.insert(0, f'<g id="{gid}"><path d="M{xa:.3f} {y0:.3f} L{xb:.3f} {y0:.3f} L{lb:.3f} {y1:.3f} '
                  f'L{la:.3f} {y1:.3f} Z" fill="{BAND_C}" fill-opacity="0.6"/></g>')


# ---------------------------------------------------------------- panels
def xl9_panel(L: Locus, version: str) -> None:
    F = Fig()
    sc = (MSA_X1 - MSA_X0) / L.n
    X = lambda p0: MSA_X0 + (p0 - L.ins0) * sc                 # left edge of contig base p0
    lo = int(np.ceil(L.ins0 - (MSA_X0 - TX0) / sc))
    hi = int(np.floor(L.ins0 + (TX1 - MSA_X0) / sc))
    zero = L.ins0 + L.snv
    left_block(F, L)
    band = [(L.m0, L.m1), (L.n0, L.n1)]                 # CTCF; NFI created by the non-driver variants (s113)
    lines = lambda c: [(p, BASE_C[b]) for p, b in L.lines[c]]
    snv_line = lambda c: [(p, BASE_C[b]) for p, b in L.lines[c] if p == zero]
    bb = {c: float(L.plasmid[c].fire_share.loc[L.L08[0] + 1:L.L08[1]].mean()) for c in L.plasmid}
    ser = lambda d, c, dash=None: (d[c].index.to_numpy(), d[c].fire_share.to_numpy(), d[c].tf_share.to_numpy(), dash)
    src = []
    if version == "v1":
        gtracks = [("genomic-plus", "dbw"), ("genomic-minus", "obo")]
        ptracks = [("plasmid-dbw", "dbw"), ("plasmid-dbo", "dbo"), ("plasmid-obw", "obw"), ("plasmid-obo", "obo")]
    else:
        gtracks = [("genomic-overlay", ("dbw", "obo"))]
        ptracks = [("plasmid-plus", ("dbw", "obw")), ("plasmid-minus", ("dbo", "obo"))]
    y = GEN_TOP
    g_top = y
    for gid, c in gtracks:
        if version == "v1":
            track(F, f"track-{gid}", y, X, lo, hi, [ser(L.genomic, c)], L.ymax, band, lines(c), icons=[(c, False)])
        else:
            a, b = c
            vl = [(zero, BASE_C[L.ins[a][L.snv]])]         # driver variant only (user 2026-11-23)
            track(F, f"track-{gid}", y, X, lo, hi, [ser(L.genomic, a), ser(L.genomic, b, DASH_ND)], L.ymax, band, vl,
                  icons=[(a, None), (b, DASH_ND)], icons_right=True)
        y += TRACK_DY
    g_bot = y - TRACK_DY + TRACK_H
    frame(F, "Genomic", g_top - FR_TOP, g_bot + FR_BOT_G)
    key(F, g_top - FR_TOP)
    arrow_top = g_bot + FR_BOT_G + 2
    insert_arrow(F, arrow_top, MSA_X0, MSA_X1 + 4, "Inserted FIRE peak sequence")
    p_top = arrow_top + 8 + 4.7 + FR_TOP
    y = p_top
    for gid, c in ptracks:
        if version == "v1":
            track(F, f"track-{gid}", y, X, lo, hi, [ser(L.plasmid, c)], L.ymax, band, lines(c), bb[c], icons=[(c, False)])
        else:
            a, b = c
            vl = snv_line(a)                                 # driver variant only (user 2026-11-23)
            track(F, f"track-{gid}", y, X, lo, hi, [ser(L.plasmid, a), ser(L.plasmid, b, DASH_ND)], L.ymax, band, vl,
                  bb=float(np.mean([bb[a], bb[b]])), icons=[(a, None), (b, DASH_ND)], icons_right=True)
        y += TRACK_DY
    p_bot = y - TRACK_DY + TRACK_H
    frame(F, "Plasmid", p_top - FR_TOP, p_bot + FR_BOT_P)
    yt_c = (g_top + p_bot) / 2
    F.add("y-title", text(YT_X, yt_c, "Reads with FIRE / TF footprint (%)", 5.5, "middle",
                          extra=f' transform="rotate(-90 {YT_X} {yt_c:.3f})"'))
    ax_y = p_bot + FR_BOT_P + 3.0
    bp_axis(F, ax_y, X, zero, lo, hi, 100)
    # motifs: CTCF (left box) and NFI (right box, created by the non-driver variants; user 2026-11-24), side by
    # side; logo window = motif +/- FL; rows Driver + (dbw) and Non-driver - (obo), icons at the right of the NFI box
    FL, BW, GAP = 1, 5.0, 5.0
    seqrows = lambda a, b: [L.ins["dbw"][a - L.ins0:b - L.ins0], L.ins["obo"][a - L.ins0:b - L.ins0]]
    cw0, cw1, nw0, nw1 = L.m0 - FL, L.m1 + FL, L.n0 - FL, L.n1 + FL
    w_c = 15 + BW * (cw1 - cw0) + 3
    w_n = 4 + BW * (nw1 - nw0) + 3 + 14 + 3.5
    fx_c = (TX0 + FR_R) / 2 - (w_c + GAP + w_n) / 2
    mtop = ax_y + 14
    (la, lb_), fy1 = motif_block(F, mtop, list(range(cw0, cw1)), seqrows(cw0, cw1), L.m, (FL, FL + L.m1 - L.m0),
                                 L.motif_name, None, None, None, vbox=[zero - cw0], bw=BW,
                                 fx0=fx_c, gid="motif-ctcf")
    (na, nb), fy1n = motif_block(F, mtop, list(range(nw0, nw1)), seqrows(nw0, nw1), L.nm, (FL, FL + L.n1 - L.n0),
                                 "NFI", None, None, ["dbw", "obo"], bw=BW, fx0=fx_c + w_c + GAP, bits=False,
                                 gid="motif-nfi")
    assert abs(fy1 - fy1n) < 1e-6
    print(f"  motif boxes x {fx_c:.1f}-{fx_c + w_c + GAP + w_n:.1f} (canvas 62-293)")
    assert fx_c > 62 + 1 and fx_c + w_c + GAP + w_n < 293 - 1
    wedge(F, p_bot, mtop, X(L.m0), X(L.m1), la, lb_, "motif-ctcf-highlight")
    wedge(F, p_bot, mtop, X(L.n0), X(L.n1), na, nb, "motif-nfi-highlight")
    r = L.motif_row
    out = ROOT / "output/locus_views/XL9/figure" / f"XL9_{version}.svg"
    F.write(out, (62, 285, 293, fy1 + 4))       # no title (user 2026-11-23); top = "% FIRE" / "Driver variant"
    # source table: the plotted values
    for c in L.plasmid:
        d = L.plasmid[c].loc[lo + 1:hi]
        src.append(pd.DataFrame({"track": f"plasmid_{c}", "pos1": d.index, "bp_from_driver": d.index - 1 - zero,
                                 "fire_share": d.fire_share, "tf_share": d.tf_share, "backbone_L08_mean": bb[c]}))
    for c, g in (("dbw", "genomic_driver_plus"), ("obo", "genomic_nondriver_minus")):
        d = L.genomic[c].loc[lo + 1:hi]
        src.append(pd.DataFrame({"track": g, "pos1": d.index, "bp_from_driver": d.index - 1 - zero,
                                 "fire_share": d.fire_share, "tf_share": d.tf_share, "coverage": d.coverage,
                                 "hg38_pos1": d.hg38_pos1}))
    src.append(pd.DataFrame({"track": ["motif_CTCF_JASPAR_MA0139.2"], "p_with_driver_variant": [r.p_with],
                             "p_without_driver_variant": [r.p_without], "motif_start0": [L.m0], "motif_end0": [L.m1]}))
    n_ = L.nfi_row
    src.append(pd.DataFrame({"track": [f"motif_NFI_JASPAR_{n_.motif_id}"], "motif_start0": [L.n0], "motif_end0": [L.n1],
                             "p_dbw": [n_.dbw], "p_dbo": [n_.dbo], "p_obw": [n_.obw], "p_obo": [n_.obo]}))
    pd.concat(src).to_csv(out.with_name(f"XL9_{version}_source.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"XL9 {version}: window {lo}-{hi} ({lo - zero} to {hi - zero} bp from the driver), scale {sc:.4f} pt/bp; "
          f"lines {{c: n}} = { {c: len(v) for c, v in L.lines.items()} }; -> {out.relative_to(ROOT)}")


def ltr13_panel(genomic: bool = False) -> None:
    """genomic=True (user 2026-11-24): a Genomic frame above the plasmid, HPRC reads of the LTR13 allele identical to the
    plasmid insert, re-aligned to the insertion contig (s114, allele A); else the plasmid-only panel."""
    D = ROOT / "output/locus_views/LTR13"
    pr = pd.read_csv(D / "plasmid_profiles.tsv.gz", sep="\t").sort_values("pos1").set_index("pos1")
    summ = pd.read_csv(D / "summary.tsv", sep="\t", header=None, index_col=0)[1]
    sites = pd.read_csv(D / f"motifs{mdb.TAG}" / "sites.tsv", sep="\t")
    seq = "".join(pr.base)
    i0, i1 = int(summ.insert_start0), int(summ.insert_end0)
    n = i1 - i0
    sc = (TX1 - TX0) / n
    # construct orientation (user 2026-11-23: mirrored from the first layout): the LTR13 (construct minus strand) reads
    # 5' -> 3' right to left; axis = bp from the LTR13 5' end (1,000 at the left, 0 at the right)
    X = lambda p0: TX0 + (p0 - i0) * sc
    row = sites[(sites.db == "JASPAR") & (sites.motif_id == "MA0139.2") & sites.in_insert].sort_values("p").iloc[0]
    m0, m1 = int(row.start0), int(row.end0)
    assert seq[m0:m1] == (row.hit_seq if row.strand == "+" else rc(row.hit_seq))
    m = matrix(mdb.DBS["JASPAR"], "MA0139.2")
    if row.strand == "-":
        m = m[::-1, ::-1]
    tf5 = pr.tf_share.rolling(5, center=True).mean().to_numpy()
    pk = i0 + int(np.nanargmax(tf5[i0:i1]))
    assert m0 - 20 <= pk <= m1 + 20
    bb = float(pr.fire_share.iloc[int(summ.l08_start0):int(summ.l08_end0)].mean())
    F = Fig()
    ymax = 0.7
    if genomic:
        gp = pd.read_csv(D / "genomic/profiles.tsv", sep="\t")
        gp = gp[gp.allele == "A"].sort_values("plasmid_pos1").set_index("plasmid_pos1")
        gs = pd.read_csv(D / "genomic/summary.tsv", sep="\t").set_index("allele").loc["A"]
        gin = gp[(gp.index > i0) & (gp.index <= i1)]
        assert "".join(gin.base) == seq[i0:i1] and gin.coverage.min() >= 20
        ymax = 0.9
        g_top = 420.61
        # plotted lines: 3-bp running median (user 2026-11-24: remove single-base spikes = one read's element ending on
        # the base where another read's begins; a median of 3 leaves every step of >= 2 bp in place); raw in the table
        med3 = lambda v: pd.Series(v).rolling(3, center=True, min_periods=1).median().to_numpy()
        gf, gt = med3(gp.fire_share.to_numpy()), med3(gp.tf_share.to_numpy())
        track(F, "track-genomic-ltr13", g_top, X, i0, i1, [(gp.index.to_numpy(), gf, gt, None)], ymax, (m0, m1), ())
        g_bot = g_top + TRACK_H
        frame(F, "Genomic", g_top - FR_TOP, g_bot + FR_BOT_G)
        key(F, g_top - FR_TOP)
        arrow_top = g_bot + FR_BOT_G + 2
    else:
        arrow_top = 416.84
        key(F, arrow_top - 0.5)
    insert_arrow(F, arrow_top, TX0, TX1, "LTR13")                 # arrow points right (user 2026-11-23)
    p_top = arrow_top + 8 + 4.7 + FR_TOP
    track(F, "track-plasmid-ltr13", p_top, X, i0, i1, [(pr.index.to_numpy(), pr.fire_share.to_numpy(),
                                                       pr.tf_share.to_numpy(), None)], ymax, (m0, m1), (), bb,)                                 # no track label (user 2026-11-23)
    p_bot = p_top + TRACK_H
    frame(F, "Plasmid", p_top - FR_TOP, p_bot + FR_BOT_P)
    yc = ((g_top if genomic else p_top) + p_bot) / 2
    F.add("y-title", text(YT_X + 4, yc, "Reads (%)", 5.5, "middle",
                          extra=f' transform="rotate(-90 {YT_X + 4} {yc:.3f})"'))
    ax_y = p_bot + FR_BOT_P + 3.0
    # axis: bp from the LTR13 5' end (construct position i1 - 1 is LTR13 base 0)
    bp_axis(F, ax_y, X, i1, i0, i1, 200, sign=-1)
    w0, w1 = m0 - 3, m1 + 3
    disp = seq[w0:w1]                               # construct plus strand, left to right as the tracks
    mtop = ax_y + 14
    (la, lb_), fy1 = motif_block(F, mtop, list(range(w0, w1)), [disp], m, (3, 3 + m1 - m0), "CTCF",
                                 (X(m0) + X(m1)) / 2, None, None, row_labels=["LTR13"])
    wedge(F, p_bot, mtop, X(m0), X(m1), la, lb_)
    out = D / "figure" / ("LTR13_genomic_plasmid.svg" if genomic else "LTR13_plasmid.svg")
    F.write(out, (62, 407, 293, fy1 + 4))       # no title (user 2026-11-23); top = the FIRE / TF key
    d = pr.loc[i0 + 1:i1]
    src = pd.DataFrame({"construct_pos1": d.index, "ltr13_bp_from_5prime": i1 - d.index, "base_construct_plus": d.base,
                        "fire_share": d.fire_share, "tf_share": d.tf_share, "coverage": d.coverage,
                        "backbone_L08_mean": bb, "in_ctcf_motif": (d.index > m0) & (d.index <= m1),
                        "ctcf_JASPAR_MA0139.2_p": row.p})
    if genomic:
        g = gp.loc[i0 + 1:i1]
        sel = (gp.index > i0) & (gp.index <= i1)
        src = src.join(pd.DataFrame({"genomic_contig_pos1": g.contig_pos1, "genomic_fire_share": g.fire_share,
                                     "genomic_tf_share": g.tf_share, "genomic_fire_share_plotted_med3": gf[sel],
                                     "genomic_tf_share_plotted_med3": gt[sel], "genomic_coverage": g.coverage,
                                     "genomic_tf_coverage": g.tf_coverage}, index=g.index))
        src["genomic_reads"], src["genomic_samples"] = int(gs.reads_kept), gs.reads_per_sample
    src.to_csv(out.with_name(out.stem + "_source.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"LTR13: insert {i0}-{i1}, scale {sc:.4f} pt/bp, CTCF {m0}-{m1} ({i1 - m1}-{i1 - m0} bp from the 5' end), "
          f"TF peak {pk + 1}; -> {out.relative_to(ROOT)}")


def main() -> None:
    L = xl9_locus()
    print("XL9 consensus at differing positions (insert index: consensus, natural alleles):",
          {i: (L.cons[i], L.ins['dbw'][i], L.ins['obo'][i]) for i in sorted(L.cons)})
    xl9_panel(L, "v1")
    xl9_panel(L, "v2")
    ltr13_panel()
    ltr13_panel(genomic=True)


if __name__ == "__main__":
    main()
