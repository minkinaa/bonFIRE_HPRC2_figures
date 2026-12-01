#!/usr/bin/env python3
"""
Supplementary Figure X, new panel a: plasmid Fiber-seq library optimisation (user 2026-11-28), from Moni Padilla
Galvez's rotation (slides 14 and 18 of Moni_rotation_ResearchRep.pptx), rebuilt from the reads.

  left   SV40 sequence increases plasmid yield: +SV40 / -SV40 full-length read ratio per construct, in the plasmid
         pool before transfection (PS01778) and in plasmids recovered from HEK293T (PS01779); 7 construct pairs
         (HERV, chr1/6/12 seq1/seq2; chr17 left out because chr17_seq2_SV40 holds the wrong construct, as in the
         original EMSA_V2 analysis). Full-length = primary alignment starting within 100 bp of the construct start,
         ending within 100 bp of its end and spanning >= 95% of it (EMSA_V2/logs/sv40_full_length_enrichment.py).
         Test: Wilcoxon signed-rank, exact, two-sided, on log(after / before) across the 7 constructs.
  right  PlasmidSafe removes genomic DNA: share of PS01779 reads (5-day PlasmidSafe digest) whose primary alignment is
         on a plasmid construct vs on hg38. One count per read (primary alignments only); the slide's 95.3% / 4.7%
         came from samtools idxstats, which also counts secondary and supplementary alignments.

Page: the current extended-data figure (Writing/plasmid_fiberseq_extended_data_2026-11-28.svg, s132 --install) with
all panels moved down one row and relettered a-h -> b-i; the new panel a is placed above them. Output:
Writing/plasmid_fiberseq_extended_data_2026-11-28_v2.{svg,pdf,_preview.png}.

Usage  PYTHONPATH=<dir with resvg_py, cairosvg> python3 s139_supp_panel_a_library_prep.py
"""
from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam
from lxml import etree
from matplotlib import font_manager
from matplotlib.patches import Patch
from scipy.stats import mannwhitneyu, wilcoxon

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import s104_supp_figure_new_h as s104  # noqa: E402  (embed, plain_text helpers)

EMSA = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/EMSA_V2")
BAM = {"before": EMSA / "aligned_bams/PS01778.m21034_260528_221149.bc2052.aligned.bam",
       "after": EMSA / "aligned_bams/PS01779.m21034_260528_221149.bc2053.aligned.bam"}
RAW_AFTER = EMSA / "raw_bams/PS01779.m21034_260528_221149.bc2053.ft.bam"
PLASMID_FAI = EMSA / "ref/HPRC_all_plasmids_corrected.fa.fai"
OLD_COUNTS = EMSA / "plasmid_bams/sv40_full_length_enrichment_per_seq.tsv"   # EMSA_V2 result, used as a check only
CHROM_TSV = EMSA / "plasmid_bams/sv40_chromatin_per_read.tsv"               # per-read nucleosome counts (FiberHMM)
# short (2 h) PlasmidSafe digest: a DIFFERENT library (mouse MPRA pool, mm39) - the run behind slides 16-17
MOUSE = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/Mouse_MPRA")
SHORT_BAM = MOUSE / "bam_files/PS01760.m84046_260509_021822_s4.bc2047.ft.mm39_plasmid.bam"
SHORT_PLASMIDS = {"Bend5", "Epas1", "Gata4", "Lama1", "Sparc"}
NUC_BIN = 1               # histogram bin width, nucleosomes per read (as the rotation slide); quoted in the Source Data
PAIRS = ["HERV", "chr1_seq1", "chr1_seq2", "chr6_seq1", "chr6_seq2", "chr12_seq1", "chr12_seq2"]
TOL, MIN_SPAN = 100, 0.95

RSVG = Path("/mmfs1/home/bmallo/miniconda3/envs/fiberseq-qc/bin/rsvg-convert")
SRC = ROOT / "Writing/plasmid_fiberseq_extended_data_2026-11-28.svg"
OUTP = ROOT / "Writing/plasmid_fiberseq_extended_data_2026-11-28_v2.svg"
OUT = ROOT / "output/plasmid_background/supp_a_library_prep"
WALK = ROOT / "output/walkthrough/139_supp_panel_a_library_prep.png"
S = "{http://www.w3.org/2000/svg}"

W, H = 488.0, 124.0                 # pt; full page width of the content (x 62-550)
X0, LETTER_BL = 62.0, 90.1667       # page x of the content; baseline of the old panel letters (100 - 9.8333)
DY = 124.0                          # pt every existing panel moves down
# Column swap + relettering (user 2026-11-28). Measured ink of the three blocks in the source: scatters 62-188
# (126 pt), donut/bar/HEK flow 184-429 (245), FIRE lines 428-551 (123) = 494 pt of ink in the 488 pt between the
# margins, so the blocks already overlap slightly in x and clear each other only because the overlapping pieces sit
# at different heights (a letter beside a tick label). Shifts below keep that: flow to 62, FIRE lines to 304,
# scatters to 424-550, i.e. two 3 pt x-overlaps instead of the source's single 4 pt one. s30 checks the result.
MOVE_X = {"panel_c": -122.0, "panel_d": -122.0, "panel_e": -122.0, "panel_f": -124.0, "legend_f": -124.0,
          "panel_a": 362.0, "panel_b": 362.0}
# original letter in the 11-28 file -> letter in the new figure
RELETTER = {"c": "b", "d": "c", "e": "d", "f": "e", "a": "f", "b": "g", "g": "h", "h": "i"}
INK, GRID = "#2e2e2e", "#bdbdbd"
DOT = "#4d4d4d"                     # as panels a/b (old a/b) markers
PLASMID, GENOMIC = "#bc966b", "#7d9fbd"   # panel f (old f) plasmid / HPRC-genomic colours
NOSV, SV = "#7d9fbd", "#bc966b"           # -SV40 / +SV40, same two hues
KEY = dict(frameon=True, fancybox=True, framealpha=1, facecolor="#f4f4f4", edgecolor="#bdbdbd", borderpad=0.3,
           fontsize=5, handletextpad=0.4, handlelength=1.0, borderaxespad=0, labelspacing=0.3)

for f in ("Arimo-Regular.ttf", "Arimo-Bold.ttf"):
    font_manager.fontManager.addfont(str(ROOT / "scripts/fonts" / f))
plt.rcParams.update({"font.family": "Arimo", "font.size": 5.5, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.5, "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 5, "ytick.labelsize": 5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                     "ytick.major.size": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelsize": 5.5, "axes.labelpad": 2, "svg.hashsalt": "s139"})


def md5(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def render(svg: Path, png: Path | None, dpi: float, pdf: Path | None = None) -> None:
    """Rasterise and/or write a PDF with rsvg-convert, Arial mapped to the repo's Arimo (same metrics).

    Uses the fiberseq-qc conda env, as s132 does, rather than the python SVG packages: the scratchpad copies of
    resvg_py and cairosvg are removed by routine temp-directory cleanup, which broke this build on 2026-11-30.
    """
    assert RSVG.exists(), f"rsvg-convert not found at {RSVG}"
    tmp = Path(tempfile.mkdtemp(prefix="s139_fc_"))
    (tmp / "fonts.conf").write_text(
        '<?xml version="1.0"?><!DOCTYPE fontconfig SYSTEM "fonts.dtd"><fontconfig>'
        '<include ignore_missing="yes">/etc/fonts/fonts.conf</include>'
        f'<dir>{ROOT / "scripts/fonts"}</dir><cachedir>{tmp / "cache"}</cachedir>'
        '<alias><family>Arial</family><prefer><family>Arimo</family></prefer></alias></fontconfig>')
    env = dict(os.environ, FONTCONFIG_FILE=str(tmp / "fonts.conf"))
    if png is not None:
        subprocess.run([str(RSVG), "-d", str(dpi), "-p", str(dpi), "-b", "white", str(svg), "-o", str(png)],
                       check=True, env=env)
    if pdf is not None:
        subprocess.run([str(RSVG), "-f", "pdf", str(svg), "-o", str(pdf)], check=True, env=env)
    shutil.rmtree(tmp, ignore_errors=True)


def full_length(bam: Path, contig: str, ref_len: int) -> int:
    n = 0
    with pysam.AlignmentFile(str(bam)) as b:
        for a in b.fetch(contig):
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if (a.reference_start + 1 <= TOL and a.reference_end >= ref_len - TOL
                    and (a.reference_end - a.reference_start) / ref_len >= MIN_SPAN):
                n += 1
    return n


def sv40_table() -> pd.DataFrame:
    lens = dict(l.split("\t")[:2] for l in PLASMID_FAI.read_text().splitlines())
    rows = []
    for seq in PAIRS:
        r = {"construct": seq}
        for st, bam in BAM.items():
            for tag, contig in (("noSV40", seq), ("SV40", seq + "_SV40")):
                r[f"{st}_{tag}_reads"] = full_length(bam, contig, int(lens[contig]))
            r[f"{st}_ratio"] = r[f"{st}_SV40_reads"] / r[f"{st}_noSV40_reads"]
        r["after_over_before"] = r["after_ratio"] / r["before_ratio"]
        rows.append(r)
    T = pd.DataFrame(rows)
    # Compared with the EMSA_V2 table behind slide 14 for the record only. That table (2026-06-03) came from an earlier
    # alignment; the current BAMs (align_EMSA_V2_v5.sh, 2026-06-06) used ref/hg38_HPRC_plasmids.fa, whose plasmid
    # contigs equal HPRC_all_plasmids_corrected.fa (chr12_seq1_SV40 and chr12_seq2_SV40 corrected vs the original
    # HPRC_all_plasmids.fa; checked by sequence md5, 2026-11-28). The recount on the current BAMs is used.
    old = pd.read_csv(OLD_COUNTS, sep="\t").set_index("sequence")
    diffs = []
    for r in T.itertuples():
        o = old.loc[r.construct]
        for new_c, old_c in (("before_noSV40_reads", "input_noSV40"), ("before_SV40_reads", "input_SV40"),
                             ("after_noSV40_reads", "transfected_noSV40"), ("after_SV40_reads", "transfected_SV40")):
            a, b = getattr(r, new_c), int(o[old_c])
            if a != b:
                diffs.append({"construct": r.construct, "count": new_c, "current_bam": a, "emsa_v2_table": b})
    D = pd.DataFrame(diffs)
    OUT.mkdir(parents=True, exist_ok=True)
    D.to_csv(OUT / "recount_vs_slide_table.tsv", sep="\t", index=False)
    print(f"recount vs EMSA_V2 (slide) table: {len(D)} of {4 * len(T)} counts differ -> recount_vs_slide_table.tsv")
    return T


def count_plasmid_vs_genomic(bam: Path, plasmid: set) -> dict:
    """Primary alignments only (one count per read), split into plasmid contigs vs everything else mapped."""
    n = {"plasmid": 0, "genomic": 0}
    with pysam.AlignmentFile(str(bam)) as b:
        for a in b.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary or a.is_supplementary:
                continue
            n["plasmid" if a.reference_name in plasmid else "genomic"] += 1
    return n


def genomic_table() -> pd.DataFrame:
    """Plasmid share after a short (2 h) and a long (5-day) PlasmidSafe digest.

    The two come from DIFFERENT libraries and runs - there is no untreated control and no 2-h digest of the HPRC
    pool (checked 2026-11-28):
      short  PS01760, Mouse MPRA 5-construct pool, mm39 + plasmid reference (projects/Mouse_MPRA), the run behind
             slides 16-17 of the rotation deck;
      long   PS01779, the HPRC 20-construct pool, hg38 + plasmid reference (the same library as the other two plots).
    """
    rows = []
    for digest, bam, plasmid in (
            ("Short digest\n(2 h)", SHORT_BAM, SHORT_PLASMIDS),
            ("Long digest\n(5 days)", BAM["after"], {l.split("\t")[0] for l in PLASMID_FAI.read_text().splitlines()})):
        n = count_plasmid_vs_genomic(bam, plasmid)
        tot = n["plasmid"] + n["genomic"]
        for src in ("plasmid", "genomic"):
            rows.append({"digest": digest.replace("\n", " "), "source": src.capitalize(), "reads": n[src],
                         "aligned_reads": tot, "percent_of_aligned": 100 * n[src] / tot,
                         "library": "PS01760 mouse MPRA pool" if "Short" in digest else "PS01779 HPRC pool"})
    G = pd.DataFrame(rows)
    with pysam.AlignmentFile(str(RAW_AFTER), check_sq=False) as b:
        raw = sum(1 for a in b.fetch(until_eof=True) if not a.is_secondary and not a.is_supplementary)
    G.attrs.update(raw_long=raw, aligned_long=int(G[G.digest.str.startswith("Long")].aligned_reads.iloc[0]))
    # the slide's values for the short digest, as a check that this is the same run
    short_pl = float(G[(G.digest.str.startswith("Short")) & (G.source == "Plasmid")].percent_of_aligned.iloc[0])
    print(f"short digest plasmid share {short_pl:.2f}% (rotation slide 16: 3.6%)")
    assert abs(short_pl - 3.6) < 0.3, short_pl
    return G


def chromatin_table() -> pd.DataFrame:
    """Per-read nucleosome counts for the +/-SV40 pairs (EMSA_V2 sv40_chromatin_per_read.tsv, PS01779).

    Built by EMSA_V2/logs/sv40_chromatin_distribution.py from the 06-02 FiberHMM BAMs, which were aligned to the
    plasmid-only corrected reference and then filtered for full-length, exactly-aligned, methylated reads. chr17 is
    dropped, as in the yield analysis.
    """
    C = pd.read_csv(CHROM_TSV, sep="\t")
    C = C[~C.sequence.str.startswith("chr17")].copy()
    assert set(C.promoter_status) == {"SV40", "noSV40"} and C.sequence.nunique() == len(PAIRS)
    return C


def title2(fig, xc, ytxt, line1, line2) -> None:
    """Two-line centred sub-title above a plot (the full element name does not fit on one line at 5.5 pt)."""
    fig.text(xc, ytxt(20.0), line1, fontsize=5.5, ha="center", va="baseline")
    fig.text(xc, ytxt(27.0), line2, fontsize=5.5, ha="center", va="baseline")


def panel(T: pd.DataFrame, C: pd.DataFrame, G: pd.DataFrame, p: float, pc: float) -> None:
    fig = plt.figure(figsize=(W / 72, H / 72))

    def axes(x0, ytop, w, h):
        return fig.add_axes([x0 / W, (H - ytop - h) / H, w / W, h / H])

    def ytxt(ytop):
        return (H - ytop) / H

    fig.text(0, ytxt(8.8), "a", fontsize=8, fontweight="bold", va="baseline")
    fig.text(14 / W, ytxt(8.8), "Plasmid Fiber-seq library optimization", fontsize=5.5, fontweight="bold",
             va="baseline")

    # left: SV40 yield (x 30-122 = page 92-184, the column of the old panel a)
    XS, WS, YT, HS = 30.0, 92.0, 38.0, 58.0
    title2(fig, (XS + WS / 2) / W, ytxt, "SV40 origin/early promoter", "increases plasmid yield")
    ax = axes(XS, YT, WS, HS)
    for r in T.itertuples():
        ax.plot([0, 1], [r.before_ratio, r.after_ratio], color=GRID, lw=0.4, zorder=1)
    for x, col in ((0, "before_ratio"), (1, "after_ratio")):
        ax.scatter(np.full(len(T), x), T[col], s=5, color=DOT, lw=0, zorder=2)
        m = T[col].median()
        ax.plot([x - 0.18, x + 0.18], [m, m], color=INK, lw=0.9, zorder=3, solid_capstyle="butt")
    ax.set_yscale("log")
    ax.set(xlim=(-0.5, 1.5), ylim=(0.8, 24), xticks=[0, 1], yticks=[1, 2, 5, 10, 20])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_yticklabels(["1", "2", "5", "10", "20"])
    ax.set_xticklabels(["Before\ntransfection", "After\ntransfection"])
    ax.set_ylabel("+SV40 / −SV40 reads")
    ax.text(-0.42, 21, f"n = {len(T)} constructs\n{s104_fmt_p(p)}", ha="left", va="top", fontsize=5,
            linespacing=1.25)

    # middle: SV40 chromatinisation (x 152-244 = page 214-306, the column of the old panels c-e)
    XC, WC = 152.0, 92.0
    title2(fig, (XC + WC / 2) / W, ytxt, "SV40 origin/early promoter", "increases chromatinization")
    ac = axes(XC, YT, WC, HS)
    bins = np.arange(-0.5, 47.5, NUC_BIN)               # as the rotation slide
    hmax = 0.0
    for st, col in (("noSV40", NOSV), ("SV40", SV)):
        v = C[C.promoter_status == st].nucleosome_count
        h, _, _ = ac.hist(v, bins=bins, weights=np.full(len(v), 100 / len(v)), color=col, alpha=0.55, lw=0)
        hmax = max(hmax, h.max())
    assert hmax <= 12, hmax                             # the axis below must clear the tallest bar
    ac.set(xlim=(-1, 47), ylim=(0, 14), xticks=[0, 10, 20, 30, 40], yticks=[0, 5, 10])
    ac.set_xlabel("Nucleosomes per read")
    ac.set_ylabel("Reads (%)")
    lo = {st: 100 * (C[C.promoter_status == st].nucleosome_count < 3).mean() for st in ("noSV40", "SV40")}
    ac.legend(handles=[Patch(facecolor=NOSV, alpha=0.55, label=f"−SV40 ({lo['noSV40']:.0f}% < 3 nucleosomes)"),
                       Patch(facecolor=SV, alpha=0.55, label=f"+SV40 ({lo['SV40']:.0f}% < 3 nucleosomes)")],
              loc="upper right", bbox_to_anchor=(1.02, 1.04), **KEY)

    # right: PlasmidSafe purity, short vs long digest (x 274-350 = page 336-412)
    XB, WB = 274.0, 76.0
    title2(fig, (XB + WB / 2) / W, ytxt, "Longer PlasmidSafe digest", "removes genomic DNA")
    ab = axes(XB, YT, WB, HS)
    digests = ["Short digest\n(2 h)", "Long digest\n(5 days)"]
    for k, src in enumerate(("Plasmid", "Genomic")):
        v = [float(G[(G.digest == d.replace("\n", " ")) & (G.source == src)].percent_of_aligned.iloc[0])
             for d in digests]
        xs = np.arange(2) + (k - 0.5) * 0.36
        ab.bar(xs, v, width=0.34, color=PLASMID if src == "Plasmid" else GENOMIC, lw=0)
        for x, y in zip(xs, v):
            ab.text(x, y + 2.5, f"{y:.0f}", ha="center", va="bottom", fontsize=5)
    ab.set(xlim=(-0.6, 1.6), ylim=(0, 118), xticks=[0, 1], yticks=[0, 50, 100])
    ab.set_xticklabels(digests)
    ab.set_ylabel("Reads (%)")
    ab.legend(handles=[Patch(facecolor=PLASMID, label="Plasmid"), Patch(facecolor=GENOMIC, label="Genomic")],
              loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=2, columnspacing=0.8, **KEY)

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"fig_panel_a.{ext}")
    fig.savefig(OUT / "fig_panel_a.png", dpi=600, facecolor="white")
    fig.savefig(WALK, dpi=600, facecolor="white")

    fig.canvas.draw()
    rr = fig.canvas.get_renderer()
    tx = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    bb = [(t.get_text().replace("\n", " "), t.get_window_extent(rr)) for t in tx]
    pw, ph = fig.bbox.width, fig.bbox.height
    rows = []
    for k, (s, b) in enumerate(bb):
        out = b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > pw + 0.5 or b.y1 > ph + 0.5
        hit = [s2 for j, (s2, b2) in enumerate(bb) if j != k and
               min(b.x1, b2.x1) - max(b.x0, b2.x0) > 0.5 and min(b.y1, b2.y1) - max(b.y0, b2.y0) > 0.5]
        rows.append({"text": s, "outside_panel": out, "overlaps": "; ".join(hit), "flag": out or bool(hit)})
    Q = pd.DataFrame(rows)
    Q.to_csv(OUT / "qc_layout.tsv", sep="\t", index=False)
    assert not Q.flag.any(), Q[Q.flag]
    plt.close(fig)


def s104_fmt_p(p: float) -> str:
    return f"P = {p:.3f}" if p < 0.095 else f"P = {p:.1f}"


def build_page() -> None:
    tree = etree.parse(str(SRC))
    root = tree.getroot()
    # column swap (user 2026-11-28): the donut/bar/scatter flow and the FIRE-line panels move left, the two
    # haplotype scatters move to the right-hand column. The three blocks are 122 / 244 / 122 pt wide and tile
    # 62-550 exactly, so the move is a pure x translation: -122 for the block that shifts left by one column,
    # +366 for the pair that jumps to the far right.
    for gid, dx in MOVE_X.items():
        g = root.find(f".//{S}g[@id='{gid}']")
        assert g is not None and g.get("transform") is None, gid
        g.set("transform", f"translate({dx:g} 0)")
    # reletter: new panel a is the library-prep row, the moved flow becomes b-e, the scatters become f, g
    letters = [t for t in root.iter(f"{S}text") if t.get("font-weight") == "bold" and t.get("font-size") == "8"
               and t.get("id") != "figure_title" and re.fullmatch(r"[a-h]", "".join(t.itertext()).strip())]
    assert sorted("".join(t.itertext()).strip() for t in letters) == list("abcdefgh"), \
        [("".join(t.itertext())) for t in letters]
    for t in letters:
        assert len(t) == 0
        t.text = RELETTER[t.text.strip()]
    assert sorted(("".join(t.itertext()).strip()) for t in letters) == list("bcdefghi")
    for gid in ("panels_a-f", "panels_g-h"):
        g = root.find(f".//{S}g[@id='{gid}']")
        m = re.fullmatch(r"translate\(([-\d.]+) ([-\d.]+)\)", g.get("transform"))
        g.set("transform", f"translate({m.group(1)} {float(m.group(2)) + DY:.4f})")
    new = s104.embed(OUT / "fig_panel_a.svg", "panel_a_library_prep", "a0_", X0, LETTER_BL - 8.8)
    clash = {e.get("id") for e in root.iter() if e.get("id")} & {e.get("id") for e in new.iter() if e.get("id")}
    assert not clash, clash
    fig = root.find(f"{S}g[@id='figure']")
    fig.insert(fig.index(fig.find(f"{S}text[@id='figure_title']")) + 1, new)
    root.find(f"{S}title").text = "Plasmid Fiber-seq supplementary figure, panels a-i"
    meta = etree.Element(f"{S}metadata", id="provenance_supp_a")
    meta.text = (f"panel a added and panels relettered b-i by scripts/plasmid_background/s139_supp_panel_a_library_prep.py "
                 f"on 2026-11-28; source {SRC.name} md5 {md5(SRC)}")
    root.insert(1, meta)
    dangling = set()
    for e in root.iter():
        for v in e.attrib.values():
            dangling.update(re.findall(r"url\(#([^)]+)\)", v))
    dangling -= {e.get("id") for e in root.iter() if e.get("id")}
    assert not dangling, dangling
    assert not [t for t in root.iter(f"{S}text") if t.get("style")]
    tree.write(str(OUTP), xml_declaration=True, encoding="UTF-8")

    from PIL import Image
    prev = OUTP.with_name(OUTP.stem + "_preview.png")
    with tempfile.TemporaryDirectory(prefix="s139_box_") as td:
        probe = Path(td) / "probe.png"
        render(OUTP, probe, 72)                       # 1 px = 1 pt, for the content box
        a = np.asarray(Image.open(probe).convert("L")) < 250
        rows, cols = np.where(a.any(1))[0], np.where(a.any(0))[0]
        print(f"content box: top {rows[0]} left {cols[0]} right {cols[-1]} bottom {rows[-1]} pt (page 612 x 792)")
        assert rows[-1] <= 792 - cols[0], "content runs into the bottom margin"
        assert cols[-1] <= 612 - cols[0], "content runs into the right margin"
    render(OUTP, prev, 300, OUTP.with_suffix(".pdf"))
    print(f"wrote {OUTP.relative_to(ROOT)}, {prev.name}, .pdf")


def main() -> int:
    for p in (*BAM.values(), RAW_AFTER, PLASMID_FAI, OLD_COUNTS, CHROM_TSV, SRC):
        print(f"input {p} md5 {md5(p) if p.stat().st_size < 2e8 else '(size ' + str(p.stat().st_size) + ' B)'}")
    T = sv40_table()
    C = chromatin_table()
    G = genomic_table()
    d = np.log(T.after_ratio) - np.log(T.before_ratio)
    w = wilcoxon(d, alternative="two-sided", method="exact")
    print(T.round(4).to_string(index=False))
    print(f"median ratio before {T.before_ratio.median():.3f}, after {T.after_ratio.median():.3f}; "
          f"after > before in {(d > 0).sum()} / {len(d)}; Wilcoxon signed-rank exact two-sided W = {w.statistic:g}, "
          f"P = {w.pvalue:.4g}")
    # chromatinisation: nucleosomes per read, and per kb (the +SV40 constructs are 430 bp longer)
    no, sv = C[C.promoter_status == "noSV40"], C[C.promoter_status == "SV40"]
    mw = mannwhitneyu(sv.nucleosome_count, no.nucleosome_count, alternative="two-sided")
    mwk = mannwhitneyu(sv.nucleosomes_per_kb, no.nucleosomes_per_kb, alternative="two-sided")
    lo = {k: 100 * (v.nucleosome_count < 3).mean() for k, v in (("noSV40", no), ("SV40", sv))}
    print(f"chromatin: {len(C):,} reads ({len(no):,} −SV40, {len(sv):,} +SV40); median nucleosomes "
          f"{no.nucleosome_count.median():.0f} vs {sv.nucleosome_count.median():.0f} "
          f"(Mann-Whitney P = {mw.pvalue:.3g}); per kb {no.nucleosomes_per_kb.median():.2f} vs "
          f"{sv.nucleosomes_per_kb.median():.2f} (P = {mwk.pvalue:.3g}); < 3 nucleosomes "
          f"{lo['noSV40']:.1f}% vs {lo['SV40']:.1f}%")
    PK = C.groupby(["sequence", "promoter_status"]).nucleosomes_per_kb.median().unstack()
    PK["delta"] = PK.SV40 - PK.noSV40
    print("per-pair median nucleosomes/kb:\n" + PK.round(3).to_string())
    assert (PK.delta > 0).all(), "the +SV40 shift is not consistent across pairs"
    print(G.round(3).to_string(index=False))
    print(f"PS01779 raw reads {G.attrs['raw_long']:,}, aligned (primary) {G.attrs['aligned_long']:,}, "
          f"not in the aligned BAM {G.attrs['raw_long'] - G.attrs['aligned_long']:,}")
    panel(T, C, G, w.pvalue, mw.pvalue)

    defs = pd.DataFrame([
        ("a_sv40_yield", "Full-length reads per construct (primary alignment within 100 bp of both construct ends, "
         "spanning >= 95%); ratio = +SV40 / -SV40 reads. before = PS01778 plasmid pool (not transfected); after = "
         "PS01779 plasmids recovered from transfected HEK293T. chr17 pair left out (chr17_seq2_SV40 holds the wrong "
         "construct). Plotted: before_ratio and after_ratio (lines join one construct); bars = medians. Test: "
         "Wilcoxon signed-rank, exact, two-sided, on log(after_ratio / before_ratio), n = 7 constructs."),
        ("a_chromatinization", "PS01779 per-read nucleosome counts (FiberHMM) for the same 7 construct pairs, from "
         "EMSA_V2 sv40_chromatin_per_read.tsv: reads filtered for full length, exact alignment and methylation. "
         f"This sheet lists one row per exact nucleosome count; the plot bins at {NUC_BIN} nucleosome(s) per bin, "
         "so percent_of_group is what the histogram draws. Each group is normalised to its own read total. "
         "nucleosomes_per_kb (a_chromatin_per_pair) normalises for the "
         "430 bp the SV40 insert adds. Test: Mann-Whitney U, two-sided, on reads (not a per-construct test)."),
        ("a_chromatin_per_pair", "Median nucleosomes per kb for each construct, +SV40 vs -SV40; delta = SV40 - noSV40."),
        ("a_plasmidsafe", "Share of reads whose primary alignment is on a plasmid contig vs on the host genome, as "
         "percent of aligned reads (one count per read). DIFFERENT LIBRARIES: short digest = PS01760, a 5-construct "
         "mouse MPRA pool on mm39 (projects/Mouse_MPRA; the run behind rotation slide 16); long digest = PS01779, "
         "the HPRC 20-construct pool on hg38 (the library of the other two plots). No untreated (no-PlasmidSafe) "
         "library exists, and the HPRC pool was never given a short digest, so digest length and library are not "
         "separable here."),
    ], columns=["sheet", "definition"])
    CH = (C.groupby(["promoter_status", "nucleosome_count"]).size().rename("reads").reset_index())
    CH["percent_of_group"] = 100 * CH.reads / CH.groupby("promoter_status").reads.transform("sum")
    with pd.ExcelWriter(OUT / "fig_panel_a_source_data.xlsx") as xw:
        T.to_excel(xw, "a_sv40_yield", index=False)
        CH.to_excel(xw, "a_chromatinization", index=False)
        PK.reset_index().to_excel(xw, "a_chromatin_per_pair", index=False)
        G.to_excel(xw, "a_plasmidsafe", index=False)
        defs.to_excel(xw, "definitions", index=False)
    pd.DataFrame([{"before_median": T.before_ratio.median(), "after_median": T.after_ratio.median(),
                   "n_up": int((d > 0).sum()), "n": len(d), "wilcoxon_W": w.statistic, "wilcoxon_p": w.pvalue,
                   "chrom_reads": len(C), "chrom_median_nc_noSV40": no.nucleosome_count.median(),
                   "chrom_median_nc_SV40": sv.nucleosome_count.median(), "chrom_mw_p": mw.pvalue,
                   "chrom_median_perkb_noSV40": no.nucleosomes_per_kb.median(),
                   "chrom_median_perkb_SV40": sv.nucleosomes_per_kb.median(), "chrom_mw_perkb_p": mwk.pvalue,
                   "chrom_lt3_noSV40_pct": lo["noSV40"], "chrom_lt3_SV40_pct": lo["SV40"],
                   "short_plasmid_pct": float(G[(G.digest.str.startswith("Short")) & (G.source == "Plasmid")].percent_of_aligned.iloc[0]),
                   "long_plasmid_pct": float(G[(G.digest.str.startswith("Long")) & (G.source == "Plasmid")].percent_of_aligned.iloc[0]),
                   "long_aligned_reads": G.attrs["aligned_long"], "long_raw_reads": G.attrs["raw_long"]}]).to_csv(
        OUT / "summary.tsv", sep="\t", index=False)
    build_page()
    return 0


if __name__ == "__main__":
    sys.exit(main())
