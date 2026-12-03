#!/usr/bin/env python3
"""Walkthrough 140: XL9 CTCF / NFI co-occupancy as sorted single-molecule stacks (user 2026-11-28; redraw of 138 in
the format single-molecule footprinting papers use, e.g. Sonmezer et al. 2021 Mol Cell: molecules sorted into the four
binding states).

One stack per allele (obo = both motifs; dbo, obw, dbw = controls lacking one or both motifs). Rows = the open molecules
of the s138 primary rule (no nucleosome-sized footprint over either core), drawn over a window around the two cores,
grouped by state (both bound, CTCF only, NFI only, neither) and sorted inside each group by the start of the footprint
over the cores. Stack height = 100% of open molecules of that allele, so group heights are state frequencies. Bracket
labels: state and molecule count (2026-11-28 cleanup: no footer, no expected counts, no core guide lines; the
calculation itself is walkthrough 141).
Footprint colours follow the s138 rule: 20-60 bp = TF-sized; one 61-90 bp footprint over both cores = merged (counted
as both bound); any other footprint > 60 bp = nucleosome-sized; < 20 bp = not counted. MSP = methylation-sensitive
patch (accessible DNA). The per-molecule states are recomputed with s138's own classify() and asserted equal to
s138 molecules.tsv; the state counts are asserted equal to s138 tables.tsv.
Inputs  output/plasmid_background/motif_footprint/reads.informative.fp.bam (via s138); output/locus_views/XL9/
        cooccupancy/{molecules.tsv, tables.tsv, interaction.tsv} (s138)
Output  output/walkthrough/140_xl9_cooccupancy_stack.{png,pdf,tsv} (tsv = every interval drawn, per molecule)
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import pysam  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/plasmid_background"))
from s138_xl9_cooccupancy import BAM, CONTIG, CTCF, NFI, classify, ovl  # noqa: E402
from s63_fp_occupancy import read_features  # noqa: E402

for f in ("Arimo-Regular.ttf", "Arimo-Bold.ttf"):
    font_manager.fontManager.addfont(str(ROOT / "scripts/fonts" / f))
plt.rcParams.update({"font.family": "Arimo", "font.size": 13, "pdf.fonttype": 42})
IN = ROOT / "output/locus_views/XL9/cooccupancy"
OUT = ROOT / "output/walkthrough/140_xl9_cooccupancy_stack"
W = (3615, 3815)                                     # window drawn (contig coordinates; cores 3690-3705, 3720-3740)
COL = {"msp": "#F3C1C1", "small": "#dcdcdc", "nuc": "#8f8f8f", "tf": "#0072B2", "pair": "#E69F00"}
# --reads (user 2026-11-28: "look more like individual reads"): each molecule a thin thread with a white gap to the next;
# accessible DNA (MSP) a thin line, footprints as thicker blocks with a white outline ("beads on a string")
READS = "--reads" in sys.argv
FR = dict.fromkeys(("span", "msp", "small", "nuc", "tf", "pair"), 1.0)       # bar height as a fraction of the row
SPAN_COL, EDGE = "#f4f4f4", 0
if READS:
    OUT = OUT.with_name(OUT.name + "_reads")
    COL = {"msp": "#E58E96", "small": "#c9c9c9", "nuc": "#a3a3a3", "tf": "#0072B2", "pair": "#E69F00"}
    FR = {"span": 0.12, "msp": 0.3, "small": 0.45, "nuc": 0.72, "tf": 0.72, "pair": 0.72}
    SPAN_COL, EDGE = "#c9c9c9", 0.35
INK, MUTED = "#222222", "#555555"
ORDER = ["obo", "dbo", "obw", "dbw"]
# allele codes: db / ob = driver / non-driver haplotype; final w / o = with / without the driver variant (user).
# Labels (user 2026-11-28, as in the Results text): driver = rs9271562 G>A inside the CTCF element (A disrupts the CTCF
# motif; driver haplotype = natural A = "A haplotype"); the G haplotype's own variants create the NFI motif
# (output/locus_views/XL9/XL9_sequence_differences.tsv).
TITLE = {"obo": "G haplotype\nrs9271562 G", "dbo": "A haplotype\nrs9271562 G",
         "obw": "G haplotype\nrs9271562 A", "dbw": "A haplotype\nrs9271562 A"}
KIND = {"obo": "Natural", "dbo": "Synthetic", "obw": "Synthetic", "dbw": "Natural"}
MOTIFS = {"obo": "CTCF + NFI motifs intact", "dbo": "CTCF motif intact", "obw": "NFI motif intact",
          "dbw": "Neither motif intact"}
HAS = {"obo": (True, True), "dbo": (True, False), "obw": (False, True), "dbw": (False, False)}
STATES = [("both", "Both bound"), ("ctcf", "CTCF only"), ("nfi", "NFI only"), ("neither", "Neither")]
GAP = 2.5                                            # % of stack height between state groups


def kind(a, b, L):
    if 61 <= L <= 90 and ovl(a, b, CTCF) and ovl(a, b, NFI):
        return "pair"
    if L > 60:
        return "nuc"
    return "tf" if L >= 20 else "small"


def molecules():
    S = pd.read_csv(IN / "molecules.tsv", sep="\t", keep_default_na=False).set_index(["allele", "read"])
    rows, ivs = [], []
    with pysam.AlignmentFile(str(BAM)) as f:
        for code in ORDER:
            for rec in f.fetch(CONTIG[code]):
                if rec.flag & 0x904 or not (rec.reference_start <= CTCF[0] and rec.reference_end >= NFI[1]):
                    continue
                feat = read_features(rec)
                if feat is None:
                    continue
                fps, msps = [tuple(x) for x in feat[0]], [tuple(x) for x in feat[1]]
                c, n, pair, why = classify(fps, msps, "primary")
                s = S.loc[(code, rec.query_name)]
                assert (c, n, why) == (str(s.primary_ctcf) == "True", str(s.primary_nfi) == "True", s.primary_excluded), rec.query_name
                if why:
                    continue
                core = sorted(a for a, b, L in fps if L >= 20 and (ovl(a, b, CTCF) or ovl(a, b, NFI)))
                st = "both" if c and n else "ctcf" if c else "nfi" if n else "neither"
                rows.append({"allele": code, "read": rec.query_name, "state": st, "pair": pair,
                             "sort_key": (not pair, core[0] if core else 10 ** 6, rec.reference_start)})
                for a, b, L in msps:
                    ivs.append((code, rec.query_name, "msp", a, b, L))
                for a, b, L in fps:
                    ivs.append((code, rec.query_name, kind(a, b, L), a, b, L))
                ivs.append((code, rec.query_name, "read_span", rec.reference_start, rec.reference_end,
                            rec.reference_end - rec.reference_start))
    M = pd.DataFrame(rows)
    I = pd.DataFrame(ivs, columns=["allele", "read", "feature", "start", "end", "length"])
    return M, I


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


def main() -> int:
    M, I = molecules()
    T = pd.read_csv(IN / "tables.tsv", sep="\t")
    T = T[T.rule == "primary"].set_index("allele")

    fig, axes = plt.subplots(1, 4, figsize=(18, 8.3), gridspec_kw={"wspace": 0.62})
    drawn = []
    for ax, code in zip(axes, ORDER):
        m = M[M.allele == code].copy()
        t = T.loc[code]
        cnt = m.state.value_counts().reindex([s for s, _ in STATES], fill_value=0)
        assert list(cnt) == [t.both, t.ctcf_only, t.nfi_only, t.neither] and len(m) == t.n, code
        n = len(m)
        h = (100 - GAP * (sum(cnt > 0) - 1)) / n        # row height in % of the stack
        y, groups, row = 0.0, [], 0
        for st, lab in STATES:
            g = m[m.state == st].sort_values("sort_key")
            if not len(g):                              # empty state: labelled at the preceding gap
                ym = max(y - GAP / 2, 0)
                groups.append((st, lab, ym, ym, 0, 0))
                continue
            y0 = y
            for read in g.read:
                iv = I[(I.allele == code) & (I.read == read)]
                span = iv[iv.feature == "read_span"].iloc[0]
                a, b = max(span.start, W[0]), min(span.end, W[1])
                ax.add_patch(Rectangle((a, y + h * (1 - FR["span"]) / 2), b - a, h * FR["span"], color=SPAN_COL, lw=0))
                for feat in ("msp", "small", "nuc", "tf", "pair"):
                    for r in iv[iv.feature == feat].itertuples():
                        a, b = max(r.start, W[0]), min(r.end, W[1])
                        if b > a:
                            fr = FR[feat]
                            edge = EDGE if feat in ("nuc", "tf", "pair") else 0
                            ax.add_patch(Rectangle((a, y + h * (1 - fr) / 2), b - a, h * fr, facecolor=COL[feat],
                                                   edgecolor="white", lw=edge))
                drawn.append(iv.assign(state=st, row=row))
                row += 1
                y += h
            groups.append((st, lab, y0, y, len(g), int(g.pair.sum())))
            y += GAP
        # site header: filled box = motif present, open dashed box = motif absent
        for site, name, has, ha, xt in ((CTCF, "CTCF", HAS[code][0], "right", CTCF[1]),
                                        (NFI, "NFI", HAS[code][1], "left", NFI[0])):
            ax.add_patch(Rectangle((site[0], -5.2), site[1] - site[0], 3.2, clip_on=False, zorder=6,
                                   facecolor=INK if has else "white", edgecolor=INK, lw=1, ls="-" if has else (0, (2, 1.5))))
            ax.text(xt, -6.6, name, ha=ha, va="bottom", fontsize=13,
                    color=INK if has else MUTED)
        # bracket labels: state and count
        live = groups
        mids = [(g[2] + g[3]) / 2 for g in live]
        lh = [6.0] * len(live)
        ys = repel(mids, lh, 0, 100)
        tr = ax.get_yaxis_transform()
        for (st, lab, y0, y1, k, npair), yl in zip(live, ys):
            if k:
                ax.plot([1.02, 1.04, 1.04, 1.02], [y0 + 0.3, y0 + 0.3, y1 - 0.3, y1 - 0.3], transform=tr, color=INK,
                        lw=1, clip_on=False)
            else:
                ax.plot([1.0, 1.04], [y0, y0], transform=tr, color=INK, lw=0.8, ls=(0, (2, 1.5)), clip_on=False)
            ax.plot([1.04, 1.075], [(y0 + y1) / 2, yl], transform=tr, color=INK, lw=0.8, clip_on=False)
            ax.text(1.09, yl, f"{lab}  {k}", transform=tr, va="center", ha="left", fontsize=14, color=INK)
        ax.set_xlim(*W)
        ax.set_ylim(100, 0)
        ax.set_yticks([])
        ax.set_xticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        if code == ORDER[0]:
            ax.plot([W[1] - 50, W[1]], [102.5, 102.5], color=INK, lw=2, clip_on=False)
            ax.text(W[1] - 25, 103.5, "50 bp", ha="center", va="top", fontsize=12, color=MUTED)
        ax.set_title(TITLE[code], fontsize=16, pad=70, loc="left", linespacing=1.25)
        ax.text(0, -12.5, f"{KIND[code]} · {MOTIFS[code]} · n = {n}", fontsize=13, color=MUTED, va="bottom", ha="left",
                transform=ax.get_yaxis_transform())
    acc = (Line2D([], [], color=COL["msp"], lw=4, solid_capstyle="butt", label="Accessible DNA") if READS
           else Patch(color=COL["msp"], label="Accessible DNA"))
    fig.legend(handles=[Patch(color=COL["tf"], label="TF footprint"),
                        Patch(color=COL["pair"], label="Merged CTCF + NFI footprint"),
                        Patch(color=COL["nuc"], label="Nucleosome-sized footprint"), acc,
                        Patch(color=COL["small"], label="Short footprint (< 20 bp)")],
               loc="upper center", ncol=5, frameon=False, fontsize=13.5, bbox_to_anchor=(0.5, 0.995),
               handlelength=1.3, columnspacing=2.2)
    fig.legend(handles=[Patch(facecolor=INK, edgecolor=INK, label="Motif intact"),
                        Patch(facecolor="white", edgecolor=INK, ls=(0, (2, 1.5)), label="Motif disrupted")],
               loc="upper center", ncol=2, frameon=False, fontsize=13.5, bbox_to_anchor=(0.5, 0.95),
               handlelength=1.3, columnspacing=2.2)
    fig.subplots_adjust(left=0.012, right=0.915, top=0.69, bottom=0.06)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".png"), dpi=200, facecolor="white")
    fig.savefig(OUT.with_suffix(".pdf"), facecolor="white")
    D = pd.concat(drawn, ignore_index=True)
    D = D[(D.feature == "read_span") | ((D.end > W[0]) & (D.start < W[1]))]
    D.to_csv(OUT.with_suffix(".tsv"), sep="\t", index=False)
    print(M.groupby(["allele", "state"]).agg(n=("read", "size"), merged=("pair", "sum")).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
