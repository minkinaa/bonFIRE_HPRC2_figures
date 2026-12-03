#!/usr/bin/env python3
"""Supplementary figure, XL9 (chr6_32451902_32452150): CTCF and NFI on single molecules of the natural G haplotype.

v3 (user 2026-11-30, "Add other alleles back"): panel a again shows all four alleles, as four compact
columns (natural G haplotype first); b unchanged.
v2 (user 2026-11-30): "remove panel A, and condense panel C to fit more tightly where panel A is. Then panel B should
just show the OR 3.1 datapoint ... Feel free to change panel C in the best way that makes it compact and easy to
interpret". v1 (a = NFI bars, b = four-allele odds ratios, c = four-allele stacks) is archived with its script in
archive/2026-11-30_figure_versions/xl9_supp_v1/.
Design as Supplementary Figure X (s139 / s104 page): US letter, 62 pt margins, Arimo (= Arial metrics), 8 pt bold panel
letters, 5.5 pt bold panel titles, 5.5 pt subtitles and axis labels, 5 pt ticks and annotations, key in a grey rounded
box.

Molecules: the open molecules of the s138 primary rule on the natural G haplotype (obo: G haplotype, rs9271562 G; CTCF
and NFI motifs intact) = full-span plasmid reads with no nucleosome-sized footprint over either motif core (CTCF core
3690-3705, NFI core 3720-3740, contig 0-based). A site is bound when a 20-60 bp footprint is assigned to it; one
61-90 bp footprint over both cores (merged footprint) counts as both bound.
a  one stack, one row per molecule, grouped into the four binding states (the 2 x 2 table behind b) and sorted inside
   each group by the start of the footprint over the cores (s140 sort key). Drawn window 3640-3790 (150 bp; v1 and
   walkthrough 140 drew 3615-3815). Rows thinner than walkthrough 140 --reads, so footprints have no white outline.
   States recomputed with s138 classify() via s140.molecules() and asserted equal to s138 molecules.tsv; counts
   asserted equal to tables.tsv.
b  the obo odds ratio from s138 tables.tsv (no recomputation): 2 x 2 table CTCF bound x NFI bound, conditional MLE,
   exact 95% CI, two-sided Fisher P. The control alleles and the obo-vs-controls test are no longer drawn (user).
Inputs  output/locus_views/XL9/cooccupancy/{tables.tsv, molecules.tsv} (s138);
        output/plasmid_background/motif_footprint/reads.informative.fp.bam (via s140 / s138)
Outputs Writing/xl9_supplementary_figure_2026-11-30_v3.{svg,pdf} + _preview.png (300 dpi);
        output/locus_views/XL9/supp_figure/{source_data.xlsx, summary.tsv, qc_layout.tsv}
The SVG text is rewritten to plain attributes with font-family Arial (as Supplementary Figure X, for Illustrator);
the PDF embeds Arimo (Arial metrics).
"""
import hashlib
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/plasmid_background"))
sys.path.insert(0, str(ROOT / "scripts/walkthrough"))
import s140_xl9_cooccupancy_stack as s140  # noqa: E402  (molecules(), repel(), states)
from s138_xl9_cooccupancy import BAM, CTCF, NFI  # noqa: E402

IN = ROOT / "output/locus_views/XL9/cooccupancy"
OUTD = ROOT / "output/locus_views/XL9/supp_figure"
FIG = ROOT / "Writing/xl9_supplementary_figure_2026-11-30_v3"
CODE = "obo"
PW, PH, MARGIN = 612.0, 792.0, 62.0                  # pt, US letter, as Supplementary Figure X
INK, MUTED, BAND = "#2e2e2e", "#6b6b6b", "#f4f4f4"
C_OR = "#4d4d4d"                                     # dark grey points as Supp X f, g
COL = {"msp": "#E58E96", "small": "#c9c9c9", "nuc": "#a3a3a3", "tf": "#0072B2", "pair": "#E69F00"}  # s140 --reads
FR = {"span": 0.15, "msp": 0.35, "small": 0.5, "nuc": 0.8, "tf": 0.8, "pair": 0.8}   # share of the row height
SPAN_COL = "#c9c9c9"
W = (3640, 3790)                                     # drawn window, contig coordinates (cores 3690-3705, 3720-3740)
KEY = dict(frameon=True, fancybox=True, framealpha=1, facecolor=BAND, edgecolor="#bdbdbd", borderpad=0.3,
           fontsize=5, handletextpad=0.4, handlelength=1.0, borderaxespad=0, labelspacing=0.3)   # s139 key boxes
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")    # as s108

for f in ("Arimo-Regular.ttf", "Arimo-Bold.ttf"):
    font_manager.fontManager.addfont(str(ROOT / "scripts/fonts" / f))
plt.rcParams.update({"font.family": "Arimo", "font.size": 5.5, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.5, "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 5, "ytick.labelsize": 5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                     "ytick.major.size": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelsize": 5.5, "axes.labelpad": 2, "svg.hashsalt": "s143"})

# page layout (pt from the top-left corner of the page)
ROW1 = 92.0                                          # letter baseline
# v3 (user 2026-11-30 "Add other alleles back"): four compact columns in a, b narrowed to the right-hand column
COLW, SW = 94.0, 50.0                                # panel a column pitch and stack width
STOP, SH = 152.0, 210.0                              # panel a stack top and height
XB, TB, WB, HB = 480.0, 152.0, 70.0, 130.0           # panel b axes
ORDER = ["obo", "dbo", "obw", "dbw"]                 # as walkthroughs 140 / 141
HAP = {"obo": "G", "obw": "G", "dbo": "A", "dbw": "A"}
RS = {"obo": "G", "obw": "A", "dbo": "G", "dbw": "A"}
KIND = {"obo": "Natural", "obw": "Synthetic", "dbo": "Synthetic", "dbw": "Natural"}


def fmt_p(p: float) -> str:
    """As s108: 1 decimal from 0.095, 2 decimals from 0.01, else m x 10^e."""
    if p >= 0.01:
        return f"P = {p:.1f}" if p >= 0.095 else f"P = {p:.2f}"
    m, e = f"{p:.0e}".split("e")
    return f"P = {m} × 10{str(int(e)).translate(SUP)}"


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


class Page:
    def __init__(self):
        self.fig = plt.figure(figsize=(PW / 72, PH / 72))

    def axes(self, x0, top, w, h):
        return self.fig.add_axes([x0 / PW, (PH - top - h) / PH, w / PW, h / PH])

    def text(self, x, base, s, **kw):
        kw.setdefault("va", "baseline")
        return self.fig.text(x / PW, (PH - base) / PH, s, **kw)


def panel_a(pg: Page, M: pd.DataFrame, I: pd.DataFrame, T: pd.DataFrame) -> pd.DataFrame:
    pg.text(MARGIN, ROW1, "a", fontsize=8, fontweight="bold")
    pg.text(MARGIN + 14, ROW1, "Single molecules at the CTCF and NFI motifs", fontsize=5.5, fontweight="bold")
    pg.fig.legend(handles=[Patch(facecolor=COL["tf"], label="TF footprint"),
                           Patch(facecolor=COL["pair"], label="Merged CTCF + NFI footprint"),
                           Patch(facecolor=COL["nuc"], label="Nucleosome-sized footprint"),
                           Patch(facecolor=COL["small"], label="Short footprint (< 20 bp)"),
                           Line2D([], [], color=COL["msp"], lw=1.2, solid_capstyle="butt", label="Accessible DNA"),
                           Patch(alpha=0, label=" "),     # empty slot: the two motif entries share the last column
                           Patch(facecolor=INK, edgecolor=INK, lw=0.5, label="Motif intact"),
                           Patch(facecolor="white", edgecolor=INK, lw=0.5, ls=(0, (2, 1.5)), label="Motif disrupted")],
                  loc="upper left", bbox_to_anchor=(MARGIN / PW, (PH - ROW1 - 7) / PH), ncol=4, columnspacing=0.9,
                  **KEY)
    u = SH / 100                                     # pt per data unit (each stack = 100 units tall)
    drawn = []
    for jx, code in enumerate(ORDER):
        x0 = MARGIN + jx * COLW + 2
        t = T.loc[code]
        pg.text(x0, STOP - 26, f"{HAP[code]} haplotype, rs9271562 {RS[code]}")
        pg.text(x0, STOP - 19, f"{KIND[code]} · n = {int(t.n)}", fontsize=5, color=MUTED)
        ax = pg.axes(x0, STOP, SW, SH)
        m = M[M.allele == code]
        cnt = m.state.value_counts().reindex([s for s, _ in s140.STATES], fill_value=0)
        assert list(cnt) == [t.both, t.ctcf_only, t.nfi_only, t.neither] and len(m) == t.n, code
        h = (100 - s140.GAP * (sum(cnt > 0) - 1)) / len(m)
        y, groups, row = 0.0, [], 0
        for st, lab in s140.STATES:
            g = m[m.state == st].sort_values("sort_key")
            if not len(g):                              # empty state: labelled at the preceding gap
                ym = max(y - s140.GAP / 2, 0)
                groups.append((lab, ym, ym, 0))
                continue
            y0 = y
            for read in g.read:
                iv = I[(I.allele == code) & (I.read == read)]
                span = iv[iv.feature == "read_span"].iloc[0]
                a, b = max(span.start, W[0]), min(span.end, W[1])
                ax.add_patch(Rectangle((a, y + h * (1 - FR["span"]) / 2), b - a, h * FR["span"], color=SPAN_COL,
                                       lw=0))
                for feat in ("msp", "small", "nuc", "tf", "pair"):
                    for r in iv[iv.feature == feat].itertuples():
                        a, b = max(r.start, W[0]), min(r.end, W[1])
                        if b > a:
                            ax.add_patch(Rectangle((a, y + h * (1 - FR[feat]) / 2), b - a, h * FR[feat],
                                                   facecolor=COL[feat], lw=0))
                drawn.append(iv.assign(state=st, row=row))
                row += 1
                y += h
            groups.append((lab, y0, y, len(g)))
            y += s140.GAP
        for site, name, has, ha, xt in ((CTCF, "CTCF", s140.HAS[code][0], "right", CTCF[1]),
                                        (NFI, "NFI", s140.HAS[code][1], "left", NFI[0])):
            ax.add_patch(Rectangle((site[0], -5.0 / u), site[1] - site[0], 3.5 / u, clip_on=False, zorder=6,
                                   facecolor=INK if has else "white", edgecolor=INK, lw=0.5,
                                   ls="-" if has else (0, (2, 1.5))))
            ax.text(xt, -6.0 / u, name, ha=ha, va="bottom", fontsize=5, color=INK if has else MUTED)
        ys = s140.repel([(g[1] + g[2]) / 2 for g in groups], [6.5 / u] * len(groups), 0, 100)
        tr = ax.get_yaxis_transform()
        for (lab, y0, y1, k), yl in zip(groups, ys):
            if k:
                ax.plot([1.04, 1.09, 1.09, 1.04], [y0 + 0.2, y0 + 0.2, y1 - 0.2, y1 - 0.2], transform=tr, color=INK,
                        lw=0.5, clip_on=False)
            else:
                ax.plot([1.0, 1.09], [y0, y0], transform=tr, color=INK, lw=0.4, ls=(0, (2, 1.5)), clip_on=False)
            ax.plot([1.09, 1.15], [(y0 + y1) / 2, yl], transform=tr, color=INK, lw=0.4, clip_on=False)
            ax.text(1.18, yl, f"{lab} {k}", transform=tr, va="center", ha="left", fontsize=5)
        ax.set(xlim=W, ylim=(100, 0), xticks=[], yticks=[])
        for sp in ax.spines.values():
            sp.set_visible(False)
        if jx == 0:
            ax.plot([W[1] - 50, W[1]], [100 + 3 / u] * 2, color=INK, lw=0.8, clip_on=False, solid_capstyle="butt")
            ax.text(W[1] - 25, 100 + 4.5 / u, "50 bp", ha="center", va="top", fontsize=5, color=MUTED)
    D = pd.concat(drawn, ignore_index=True)
    return D[(D.feature == "read_span") | ((D.end > W[0]) & (D.start < W[1]))]


def panel_b(pg: Page, t: pd.Series) -> None:
    pg.text(XB - 32, ROW1, "b", fontsize=8, fontweight="bold")
    pg.text(XB - 18, ROW1, "Co-binding of CTCF and NFI", fontsize=5.5, fontweight="bold")
    pg.text(XB + WB / 2, ROW1 + 11.2, "NFI binds more often", ha="center")
    pg.text(XB + WB / 2, ROW1 + 18.2, "when CTCF is bound", ha="center")
    ax = pg.axes(XB, TB, WB, HB)
    ax.set_yscale("log")
    ax.axhline(1, color=INK, ls=(0, (3, 2)), lw=0.5, zorder=1)
    ax.text(-0.47, 0.93, "OR = 1 (independent)", ha="left", va="top", fontsize=5, color=MUTED)
    ax.errorbar(0, t.odds_ratio, yerr=[[t.odds_ratio - t.or_ci_lo], [t.or_ci_hi - t.odds_ratio]], fmt="o", ms=3.2,
                color=C_OR, lw=0.7, capsize=1.8, capthick=0.7, mew=0, zorder=3)
    ax.text(0.12, t.odds_ratio, f"OR {t.odds_ratio:.1f}\n95% CI {t.or_ci_lo:.1f}–{t.or_ci_hi:.1f}\n{fmt_p(t.fisher_p)}",
            ha="left", va="center", fontsize=5, linespacing=1.25)
    ax.set(xlim=(-0.5, 1.0), ylim=(0.3, 30), xticks=[0])
    ax.set_xticklabels(["G haplotype,\nrs9271562 G"], linespacing=1.2)
    ax.tick_params(axis="x", length=0, pad=3)
    ax.set_yticks([0.3, 1, 3, 10, 30])
    ax.set_yticklabels(["0.3", "1", "3", "10", "30"])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_ylabel("Co-binding odds ratio")


def layout_qc(fig) -> pd.DataFrame:
    """Every visible text: inside the page margins, no overlap with another text (as s139)."""
    fig.canvas.draw()
    rr = fig.canvas.get_renderer()
    sc = 72 / fig.dpi
    tx = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    bb = [(t.get_text().replace("\n", " "), t.get_window_extent(rr)) for t in tx]
    rows = []
    for k, (s, b) in enumerate(bb):
        x0, x1, top, bot = b.x0 * sc, b.x1 * sc, PH - b.y1 * sc, PH - b.y0 * sc
        out = x0 < MARGIN - 0.5 or x1 > PW - MARGIN + 0.5 or bot > PH - MARGIN or top < 40
        hit = [s2 for j, (s2, b2) in enumerate(bb) if j != k and
               (min(b.x1, b2.x1) - max(b.x0, b2.x0)) * sc > 0.3 and (min(b.y1, b2.y1) - max(b.y0, b2.y0)) * sc > 0.3]
        rows.append({"text": s, "x0": x0, "x1": x1, "top": top, "bottom": bot, "outside_margins": out,
                     "overlaps": "; ".join(hit), "flag": out or bool(hit)})
    return pd.DataFrame(rows)


def svg_plain_text(path: Path, meta: str) -> None:
    """matplotlib's CSS shorthand on each <text> -> presentation attributes, Arimo -> Arial (as s104.plain_text)."""
    S = "{http://www.w3.org/2000/svg}"
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
    tree = ET.parse(path)
    root = tree.getroot()
    n = 0
    for t in root.iter(f"{S}text"):
        props = {}
        for part in (t.attrib.pop("style", "") or "").split(";"):
            if ":" in part:
                k, v = part.split(":", 1)
                props[k.strip()] = v.strip()
        font = props.pop("font", "")
        if font:
            m = re.fullmatch(r"(?:(normal|italic)\s+)?(?:(\d{3}|bold)\s+)?([\d.]+)px\s+'?([^']+)'?", font)
            assert m, font
            style_, weight, size, family = m.groups()
            props.setdefault("font-family", family)
            props["font-size"] = size
            if weight in ("700", "bold"):
                props["font-weight"] = "bold"
            if style_ == "italic":
                props["font-style"] = "italic"
        if "font-size" in props:
            props["font-size"] = props["font-size"].replace("px", "")
        props["font-family"] = props.get("font-family", "Arial").strip("'\"").replace("Arimo", "Arial")
        props.setdefault("fill", INK)
        unknown = set(props) - {"font-family", "font-size", "font-weight", "font-style", "fill", "text-anchor"}
        assert not unknown, unknown
        for k, v in props.items():
            t.set(k, v)
        n += 1
    md = ET.Element(f"{S}metadata", id="provenance")
    md.text = meta
    root.insert(0, md)
    tree.write(path, xml_declaration=True, encoding="UTF-8")
    txt = path.read_text()
    assert "Arimo" not in txt and "style=\"font:" not in txt
    print(f"svg: {n} text elements rewritten to plain attributes (Arial)")


def main() -> int:
    inputs = [IN / "tables.tsv", IN / "molecules.tsv", BAM]
    for p in inputs:
        print(f"input {p.relative_to(ROOT)} md5 {md5(p) if p.stat().st_size < 2e8 else '(size ' + str(p.stat().st_size) + ' B)'}")
    TT = pd.read_csv(IN / "tables.tsv", sep="\t")
    T = TT[TT.rule == "primary"].set_index("allele")
    t = T.loc[CODE]
    M, I = s140.molecules()

    pg = Page()
    pg.text(MARGIN, 70, "Supplementary Figure Y", fontsize=8, fontweight="bold")
    D = panel_a(pg, M, I, T)
    panel_b(pg, t)

    OUTD.mkdir(parents=True, exist_ok=True)
    Q = layout_qc(pg.fig)
    Q.to_csv(OUTD / "qc_layout.tsv", sep="\t", index=False)
    assert not Q.flag.any(), Q[Q.flag].to_string()
    head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True,
                          text=True).stdout.strip()
    meta = (f"built by scripts/plasmid_background/s143_supp_xl9_nfi_cobinding.py (v2) on 2026-11-30 (git HEAD {head}; "
            f"script not yet committed); inputs " + "; ".join(f"{p.name} md5 {md5(p)}" for p in inputs[:2]))
    pg.fig.savefig(FIG.with_suffix(".svg"), metadata={"Date": None})
    pg.fig.savefig(FIG.with_suffix(".pdf"), metadata={"Title": "Supplementary Figure Y (XL9)", "Subject": meta})
    pg.fig.savefig(FIG.with_name(FIG.name + "_preview.png"), dpi=300, facecolor="white")
    svg_plain_text(FIG.with_suffix(".svg"), meta)
    plt.close(pg.fig)

    # numbers behind the b subtitle ("NFI binds more often when CTCF is bound"): NFI bound | CTCF bound vs unbound
    c_b, c_u = int(t.both + t.ctcf_only), int(t.nfi_only + t.neither)
    S = pd.DataFrame([{"allele": CODE, "open_molecules": int(t.n), "both": int(t.both), "ctcf_only": int(t.ctcf_only),
                       "nfi_only": int(t.nfi_only), "neither": int(t.neither),
                       "nfi_bound_pct_if_ctcf_bound": 100 * t.both / c_b,
                       "nfi_bound_pct_if_ctcf_unbound": 100 * t.nfi_only / c_u,
                       "odds_ratio": t.odds_ratio, "or_ci_lo": t.or_ci_lo, "or_ci_hi": t.or_ci_hi,
                       "fisher_p": t.fisher_p,
                       "merged_footprints": int(M[(M.allele == CODE)].pair.sum())}])
    S.to_csv(OUTD / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    print(S.T.to_string())

    # Source Data (one workbook per figure, one sheet per panel)
    SA = M[["allele", "read", "state", "pair"]].rename(columns={"allele": "allele_code", "pair": "merged_footprint"})
    SA.insert(1, "allele", SA.allele_code.map({c: f"{HAP[c]} haplotype, rs9271562 {RS[c]}" for c in ORDER}))
    order = D.drop_duplicates(["allele", "read"]).set_index(["allele", "read"]).row
    SA["row"] = [order[(a, r)] for a, r in zip(SA.allele_code, SA.read)]
    SA = SA.sort_values(["allele_code", "row"], key=lambda c: c.map(ORDER.index) if c.name == "allele_code" else c)
    SB = S[["allele", "open_molecules", "both", "ctcf_only", "nfi_only", "neither", "odds_ratio", "or_ci_lo",
            "or_ci_hi", "fisher_p"]]
    defs = pd.DataFrame([
        ("all", "Natural G haplotype allele of XL9 (allele code obo: G haplotype, rs9271562 G; CTCF and NFI motifs "
                "intact). Open molecule = full-span plasmid read with no nucleosome-sized footprint (> 60 bp, other "
                "than a merged footprint) over either motif core (CTCF core 3690-3705, NFI core 3720-3740, 0-based "
                "contig coordinates). Bound = a 20-60 bp footprint assigned to the site; a single 61-90 bp footprint "
                "over both cores = merged footprint, counted as both bound. Footprints: FiberHMM calls in the fp BAM."),
        ("a_molecules", "One row per open molecule of each allele (obo natural G haplotype; dbo A haplotype with "
                        "rs9271562 G, CTCF motif only; obw G haplotype with rs9271562 A, NFI motif only; dbw natural A "
                        "haplotype, neither motif), in plotting order (row 0 = top of that allele's stack): binding "
                        "state and whether the molecule carries a merged footprint."),
        ("a_intervals", "Every interval drawn (contig coordinates, window 3640-3790; feature: msp = accessible DNA, "
                        "tf = 20-60 bp footprint, pair = merged footprint, nuc = > 60 bp footprint, small = < 20 bp "
                        "footprint, read_span = read extent)."),
        ("b_cobinding", "2 x 2 table (CTCF bound x NFI bound) of the open molecules; odds ratio = conditional "
                        "maximum-likelihood estimate with exact 95% CI; P = two-sided Fisher's exact test of "
                        "independence (OR = 1)."),
    ], columns=["sheet", "definition"])
    with pd.ExcelWriter(OUTD / "source_data.xlsx") as xw:
        SA.to_excel(xw, sheet_name="a_molecules", index=False)
        D.to_excel(xw, sheet_name="a_intervals", index=False)
        SB.to_excel(xw, sheet_name="b_cobinding", index=False)
        defs.to_excel(xw, sheet_name="definitions", index=False)
    print(f"wrote {FIG.relative_to(ROOT)}.{{svg,pdf}}, _preview.png; {OUTD.relative_to(ROOT)}/source_data.xlsx")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
