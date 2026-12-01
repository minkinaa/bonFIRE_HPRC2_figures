#!/usr/bin/env python3
"""Figure: TF-footprint occupancy and FIRE at the FIRE-significant peaks, coloured by whether the driver variant gains
or loses the motif; row a = any CTCF / CTCFL motif altered, row b = no CTCF motif altered.

EXPLORATORY; design = the s77 mockup (user 2026-11-11: "Yes, rebuild it"). Replaces the s67 layout (s67 and its
outputs are kept). Rows and sites follow s62 --ctcf-priority / s63 --sites motif_sites_ctcf.tsv (POST HOC, decided
after the s77 review; 'any CTCF change' is the s23 pre-specified locus class): a peak with any CTCF / CTCFL model
change is scored at its strongest CTCF / CTCFL change, every other peak at its strongest change, as before.
Peaks: the FIRE-significant informative peaks with a motif change (HOCOMOCO primary tier; 433 under v12; release
from motif_db.py).
Per row:
  1  footprint strip: x = motif gained / lost (sign of the motif log10 fold), y = dOcc (TF-footprint occupancy over
     the motif site, allele with the driver variant minus allele without it); numbers = points with a significant
     footprint change (Fisher, BH q < 0.05) above / below 0.
  2  FIRE strip: y = plasmid dFIRE (driver haplotype minus non-driver haplotype, as Fig. 4b); numbers = all points
     above / below 0 (every peak is FIRE-significant).
  3  dOcc vs dFIRE.
  Colour = motif gained (petrol) / lost (orange), the colour of a peak in every panel; filled = significant footprint
  change, open = not significant. Horizontal jitter: uniform +/- 0.28, numpy seed 1 (x positions in the Source Data).
Geometry: Nature double column, 183 mm; Arimo renamed Arial in the SVG; commit + date in the file metadata.
Outputs output/plasmid_background/motif_footprint<motif_db.TAG>/figure/{fig_motif_footprint_by_direction.svg, .pdf, .png,
  fig_motif_footprint_by_direction_source_data.xlsx, by_direction_source_{points,counts}.tsv,
  by_direction_text_numbers.tsv, by_direction_sensitivity.tsv}; preview <figure>/walkthrough/90_motif_footprint_by_direction.png
  (v12: output/walkthrough/)
Usage: s78_fp_figure_by_direction.py
"""
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.lines import Line2D
from scipy import stats

import motif_db as mdb

ROOT = Path(__file__).resolve().parents[2]
D = mdb.MOTIF_FOOTPRINT               # v12 original: output/plasmid_background/motif_footprint
OUT = D / "figure"
MM, Q, SEED, JIT = 1 / 25.4, 0.05, 1, 0.28
PETROL, ORANGE = "#1F6F8B", "#D97836"       # supplementary-figure palette; validate_palette.js CVD dE 17.5
COL = {"gain": PETROL, "loss": ORANGE}
INK, NOTE, ZERO = "#2E2E2E", "#555555", "#999999"
LIM = 0.72
ROWS = {"a": "CTCF motif altered", "b": "No CTCF motif altered"}
for f in ("Arimo-Regular.ttf", "Arimo-Bold.ttf"):
    font_manager.fontManager.addfont(str(ROOT / "scripts/fonts" / f))
plt.rcParams.update({"font.family": "Arimo", "font.size": 6, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "xtick.major.size": 2, "ytick.major.size": 2, "axes.labelsize": 6, "xtick.labelsize": 5.5,
                     "ytick.labelsize": 5.5, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK,
                     "ytick.color": INK, "axes.edgecolor": INK})


def commit() -> str:
    r = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip()


def follows(d: pd.DataFrame, col: str, sig=None) -> tuple:
    d = d if sig is None else d[sig]
    k = int(((d.motif_dir == "gain") == (d[col] > 0)).sum())
    return k, len(d), (stats.binomtest(k, len(d), 0.5).pvalue if len(d) else np.nan)


def main() -> int:
    mdb.ensure_dirs()
    pb = pd.read_csv(ROOT / "output/plasmid_background/panel_b_two_categories/panel_b_source.tsv", sep="\t")
    n_sig = int((pb.in_scatter & pb.significant).sum())
    so = pd.read_csv(D / "site_occupancy_ctcf.tsv", sep="\t")
    s = so[(so.db == "HOCOMOCO") & (so.tier == "primary") & (so.group == "sig")].copy().reset_index(drop=True)
    assert n_sig == 476 and s.locus.is_unique
    mdb.v12_check("s78 sig peaks with a motif change", len(s), 433)
    assert np.allclose(s.plasmid_dfire, pb.set_index("locus").loc[s.locus, "plasmid_dfire"].values)
    assert (s.log10_fold != 0).all() and (s.plasmid_dfire != 0).all() and (s.d_occ != 0).all()
    assert ((s.site_rule == "strongest CTCF change") == s.is_ctcf).all()
    s["row"] = np.where(s.is_ctcf, "a", "b")
    s["fp_sig"] = s.q_occ < Q
    s["fp"] = np.select([s.fp_sig & (s.d_occ > 0), s.fp_sig & (s.d_occ < 0)], ["up", "down"], "n.s.")
    # the 356 peaks whose site did not move keep their s63 numbers exactly (q can differ: BH over the new family)
    old = pd.read_csv(D / "primary_peaks.tsv", sep="\t").set_index("locus")
    s["moved"] = s.motif_id.values != old.loc[s.locus, "motif_id"].values
    same = s[~s.moved]
    mdb.v12_check("s78 sig peaks whose site did not move", len(same), 356)
    assert s.moved[s.row == "b"].sum() == 0
    for c in ("n_with", "TF_with", "n_without", "TF_without"):
        assert (same[c].values == old.loc[same.locus, c].values).all(), c

    rng = np.random.default_rng(SEED)
    s["x_jitter"] = np.nan
    for r in "ab":
        for i, k in enumerate(("gain", "loss")):
            m = (s.row == r) & (s.motif_dir == k)
            s.loc[m, "x_jitter"] = i + rng.uniform(-JIT, JIT, int(m.sum()))
    assert s.d_occ.abs().max() < LIM and s.plasmid_dfire.abs().max() < LIM

    # counts printed on the strips
    cnt = []
    for r in "ab":
        for k in ("gain", "loss"):
            d = s[(s.row == r) & (s.motif_dir == k)]
            cnt.append({"row": r, "motif": k, "peaks": len(d), "fp_up": int((d.fp == "up").sum()),
                        "fp_down": int((d.fp == "down").sum()), "fp_ns": int((d.fp == "n.s.").sum()),
                        "fire_up": int((d.plasmid_dfire > 0).sum()), "fire_down": int((d.plasmid_dfire < 0).sum())})
    cnt = pd.DataFrame(cnt)
    assert cnt.peaks.sum() == len(s) and (cnt.fp_up + cnt.fp_down + cnt.fp_ns == cnt.peaks).all()
    C = cnt.set_index(["row", "motif"])

    W, H = 183, 97
    fig = plt.figure(figsize=(W * MM, H * MM))

    def ax_at(x, y, w, h):  # mm from the top-left corner
        return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])

    def strip(ax, d, col, r, labels_n):
        for i, k in enumerate(("gain", "loss")):
            g = d[d.motif_dir == k]
            f = g.fp_sig.to_numpy()
            ax.scatter(g.x_jitter[~f], g[col][~f], s=4, facecolors="none", edgecolors=COL[k], lw=0.4, alpha=0.9,
                       zorder=2)
            ax.scatter(g.x_jitter[f], g[col][f], s=4, color=COL[k], alpha=0.75, lw=0, zorder=3)
            up, dn = ((C.at[(r, k), "fp_up"], C.at[(r, k), "fp_down"]) if col == "d_occ"
                      else (C.at[(r, k), "fire_up"], C.at[(r, k), "fire_down"]))
            ax.text(i, 0.98, f"{up}", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6,
                    fontweight="bold")
            ax.text(i, 0.02, f"{dn}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6,
                    fontweight="bold")
        ax.axhline(0, color=ZERO, lw=0.4, ls=(0, (2, 2)), zorder=0)
        ax.set_xlim(-0.6, 1.6)
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"Gained\n(n = {labels_n[0]})", f"Lost\n(n = {labels_n[1]})"] if labels_n
                           else ["Gained", "Lost"])
        ax.tick_params(axis="x", length=0, pad=2)

    def yaxis(ax, lab):
        ax.set_ylim(-LIM, LIM)
        ax.set_yticks([-0.5, 0, 0.5])
        ax.set_yticklabels(["-0.5", "0", "0.5"])
        ax.set_ylabel(lab, labelpad=1.5)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    # key, one row across the top
    handles = [Line2D([], [], marker="o", ls="", ms=2.8, mfc=PETROL, mec=PETROL, label="Motif gained"),
               Line2D([], [], marker="o", ls="", ms=2.8, mfc=ORANGE, mec=ORANGE, label="Motif lost"),
               Line2D([], [], marker="o", ls="", ms=2.8, mfc="none", mec=NOTE, mew=0.5,
                      label="Footprint change not significant")]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(4 / W, 1 - 3.4 / H), ncol=3, frameon=False,
               fontsize=5.5, handletextpad=0.2, columnspacing=1.4, borderaxespad=0)

    X, AW, AH = {"fp": 20, "fire": 76, "xy": 135}, {"fp": 36, "fire": 36, "xy": 30}, 28
    for r, y0 in (("a", 15), ("b", 61)):
        d = s[s.row == r]
        n = (int((d.motif_dir == "gain").sum()), int((d.motif_dir == "loss").sum()))
        fig.text(1 / W, 1 - (y0 - 7.4) / H, r, fontsize=8, fontweight="bold", va="top", ha="left")
        fig.text(6 / W, 1 - (y0 - 7) / H, f"{ROWS[r]} (n = {len(d)} peaks)", fontsize=6.5, fontweight="bold",
                 va="top", ha="left")
        ax = ax_at(X["fp"], y0, AW["fp"], AH)
        strip(ax, d, "d_occ", r, n)
        yaxis(ax, "Δ footprint occupancy")
        ax = ax_at(X["fire"], y0, AW["fire"], AH)
        strip(ax, d, "plasmid_dfire", r, n)
        yaxis(ax, "Δ FIRE")
        ax = ax_at(X["xy"], y0, AW["xy"], AH)
        for k in ("gain", "loss"):
            g = d[d.motif_dir == k]
            f = g.fp_sig.to_numpy()
            ax.scatter(g.d_occ[~f], g.plasmid_dfire[~f], s=4, facecolors="none", edgecolors=COL[k], lw=0.4,
                       alpha=0.9, zorder=2)
            ax.scatter(g.d_occ[f], g.plasmid_dfire[f], s=4, color=COL[k], alpha=0.75, lw=0, zorder=3)
        ax.axhline(0, color=ZERO, lw=0.4, ls=(0, (2, 2)), zorder=0)
        ax.axvline(0, color=ZERO, lw=0.4, ls=(0, (2, 2)), zorder=0)
        ax.set_xlim(-LIM, LIM)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_xticklabels(["-0.5", "0", "0.5"])
        ax.set_xlabel("Δ footprint occupancy", labelpad=1.5)
        yaxis(ax, "Δ FIRE")

    meta = f"s78_fp_figure_by_direction.py commit {commit()} {pd.Timestamp.now():%Y-%m-%d}"
    svg = OUT / "fig_motif_footprint_by_direction.svg"
    fig.savefig(svg, metadata={"Description": meta})
    fig.savefig(OUT / "fig_motif_footprint_by_direction.pdf", metadata={"Subject": meta})
    fig.savefig(OUT / "fig_motif_footprint_by_direction.png", dpi=300)
    fig.savefig(mdb.WALKTHROUGH / "90_motif_footprint_by_direction.png", dpi=300)
    svg.write_text(svg.read_text().replace("'Arimo'", "Arial, Helvetica, sans-serif").replace("Arimo", "Arial"))

    # ---------------- numbers for the legend / Results text
    txt = []
    for r in "ab":
        d = s[s.row == r]
        nfp = int(d.fp_sig.sum())
        k1, n1, p1 = follows(d, "d_occ", d.fp_sig)
        k2, n2, p2 = follows(d, "plasmid_dfire")
        k3 = int((np.sign(d.d_occ[d.fp_sig]) == np.sign(d.plasmid_dfire[d.fp_sig])).sum())
        txt += [(r, "peaks", len(d), n_sig, round(100 * len(d) / n_sig, 1), np.nan),
                (r, "significant footprint change", nfp, len(d), round(100 * nfp / len(d), 1), np.nan),
                (r, "footprint follows motif (of footprint-changed)", k1, n1, round(100 * k1 / n1, 1), p1),
                (r, "FIRE follows motif (of all)", k2, n2, round(100 * k2 / n2, 1), p2),
                (r, "footprint same sign as FIRE (of footprint-changed)", k3, nfp, round(100 * k3 / nfp, 1), np.nan),
                (r, "site moved to the CTCF hit (s62 --ctcf-priority)", int(d.moved.sum()), len(d), np.nan, np.nan)]
        g, l = d.motif_dir == "gain", d.motif_dir == "loss"
        fu, fd, ru, rd = d.fp == "up", d.fp == "down", d.plasmid_dfire > 0, d.plasmid_dfire < 0
        txt += [(r, "motif gained", int(g.sum()), len(d), np.nan, np.nan),
                (r, "motif lost", int(l.sum()), len(d), np.nan, np.nan),
                (r, "gained: footprint up and FIRE up", int((g & fu & ru).sum()), int(g.sum()), np.nan, np.nan),
                (r, "lost: footprint down and FIRE down", int((l & fd & rd).sum()), int(l.sum()), np.nan, np.nan),
                (r, "footprint opposes motif (of footprint-changed)", n1 - k1, n1, round(100 * (n1 - k1) / n1, 1), np.nan)]
    # all 433 peaks together (Results counts paragraph)
    g, l = s.motif_dir == "gain", s.motif_dir == "loss"
    txt += [("all", "driver alters a motif", len(s), n_sig, round(100 * len(s) / n_sig, 1), np.nan),
            ("all", "significant footprint change", int(s.fp_sig.sum()), len(s), round(100 * s.fp_sig.mean(), 1), np.nan),
            ("all", "motif gained, FIRE up", int((g & (s.plasmid_dfire > 0)).sum()), int(g.sum()), np.nan, np.nan),
            ("all", "motif gained, FIRE down", int((g & (s.plasmid_dfire < 0)).sum()), int(g.sum()), np.nan, np.nan),
            ("all", "motif lost, FIRE down", int((l & (s.plasmid_dfire < 0)).sum()), int(l.sum()), np.nan, np.nan),
            ("all", "motif lost, FIRE up", int((l & (s.plasmid_dfire > 0)).sum()), int(l.sum()), np.nan, np.nan)]
    # any CTCF change by peak group (HOCOMOCO primary; all analysed peaks)
    grp_n = {"sig": n_sig, "inf_ns": int((pb.in_scatter & ~pb.significant).sum()), "not_inf": int((~pb.in_scatter).sum())}
    hp = so[(so.db == "HOCOMOCO") & (so.tier == "primary")]
    for gname, n in grp_n.items():
        k = int(hp.is_ctcf[hp.group == gname].sum())
        txt.append(("group", f"any CTCF motif altered, group {gname}", k, n, round(100 * k / n, 1), np.nan))
    txt = pd.DataFrame(txt, columns=["row", "quantity", "peaks", "of", "pct", "binomial_p_two_sided"])
    txt.to_csv(OUT / "by_direction_text_numbers.tsv", sep="\t", index=False)

    # ---------------- sensitivity (same rows and rule, one change each)
    sens = []
    for lab, db, tier, col, qcol in (("primary (HOCOMOCO, primary tier, occupancy)", "HOCOMOCO", "primary", "d_occ", "q_occ"),
                                     ("JASPAR", "JASPAR", "primary", "d_occ", "q_occ"),
                                     ("strict tier", "HOCOMOCO", "strict", "d_occ", "q_occ"),
                                     ("conditional occupancy TF / (TF + ACC)", "HOCOMOCO", "primary", "d_cocc", "q_cocc"),
                                     ("footprint over the variant base", "HOCOMOCO", "primary", "d_occvar", "q_occvar")):
        t = so[(so.db == db) & (so.tier == tier) & (so.group == "sig")]
        for r, m in (("a", t.is_ctcf), ("b", ~t.is_ctcf)):
            d = t[m]
            k1, n1, p1 = follows(d, col, d[qcol] < Q)
            k2, n2, p2 = follows(d, "plasmid_dfire")
            sens.append({"analysis": lab, "row": r, "peaks": len(d), "fp_change": n1, "fp_follows_motif": k1,
                         "fp_follows_pct": round(100 * k1 / n1, 1) if n1 else np.nan, "fp_binom_p": p1,
                         "fire_follows_motif": k2, "fire_follows_pct": round(100 * k2 / n2, 1), "fire_binom_p": p2,
                         "backbone_ctl_q_lt_0.05": int((d.q_ctl < Q).sum()), "insert_flank_q_lt_0.05": int((d.q_flk < Q).sum())})
    sens = pd.DataFrame(sens)
    sens.to_csv(OUT / "by_direction_sensitivity.tsv", sep="\t", index=False)

    # ---------------- Source Data
    pts = s[["locus", "row", "site_rule", "motif_id", "gene", "family", "motif_dir", "log10_fold", "p_with",
             "p_without", "overall_top_motif", "moved", "pair", "TF_with", "n_with", "occ_with", "TF_without", "n_without",
             "occ_without", "d_occ", "p_occ", "q_occ", "fp", "plasmid_dfire", "fisher_q", "x_jitter"]].rename(
        columns={"fisher_q": "fire_fisher_q"})
    blocks = (("a, b: strip numbers", "counts", cnt), ("a, b: points (all three panels per row)", "points", pts))
    with pd.ExcelWriter(OUT / "fig_motif_footprint_by_direction_source_data.xlsx") as xw:
        r0 = 0
        for title, key, t in blocks:
            t.to_csv(OUT / f"by_direction_source_{key}.tsv", sep="\t", index=False)
            pd.DataFrame([[f"Panel {title}"]]).to_excel(xw, sheet_name="Motif footprint by direction", startrow=r0,
                                                        index=False, header=False)
            t.to_excel(xw, sheet_name="Motif footprint by direction", startrow=r0 + 1, index=False)
            r0 += len(t) + 4
    print(meta)
    print(cnt.to_string(index=False))
    print(txt.to_string(index=False))
    print(sens.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
