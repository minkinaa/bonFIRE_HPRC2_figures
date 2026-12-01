#!/usr/bin/env python3
"""
Compare chromatin distributions for matched +/-SV40 transfected plasmids.

Uses the PS01779 per-construct BAMs that were already filtered for plasmid
length, exact alignment, and methylation rate. The BAMs contain FiberHMM tags:
nc (nucleosome count) and bn (bp per nucleosome).
"""

from __future__ import annotations

import math
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam
from scipy.stats import fisher_exact
from scipy.stats import mannwhitneyu, wilcoxon


BASE = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/Projects/EMSA_V2")
REF_FAI = BASE / "ref" / "HPRC_all_plasmids_corrected.fa.fai"
BAM_DIR = BASE / "plasmid_bams" / "PS01779" / "plasmid_bams"
OUT_DIR = BASE / "plasmid_bams"
FIG_DIR = OUT_DIR / "figures"

PAIRS = [
    ("HERV", "HERV", "HERV_SV40"),
    ("chr1_seq1", "chr1_seq1", "chr1_seq1_SV40"),
    ("chr1_seq2", "chr1_seq2", "chr1_seq2_SV40"),
    ("chr6_seq1", "chr6_seq1", "chr6_seq1_SV40"),
    ("chr6_seq2", "chr6_seq2", "chr6_seq2_SV40"),
    ("chr12_seq1", "chr12_seq1", "chr12_seq1_SV40"),
    ("chr12_seq2", "chr12_seq2", "chr12_seq2_SV40"),
]

COLORS = {
    "noSV40": "#4E79A7",
    "SV40": "#F28E2B",
    "density": "#59A14F",
}


def load_reference_lengths(path: Path) -> dict[str, int]:
    lengths = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            lengths[fields[0]] = int(fields[1])
    return lengths


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    finite = [(i, p) for i, p in enumerate(p_values) if not math.isnan(p)]
    adjusted = [math.nan] * len(p_values)
    if not finite:
        return adjusted

    order = sorted(finite, key=lambda x: x[1])
    n = len(order)
    running_min = 1.0
    for rank_from_end, (idx, p_value) in enumerate(reversed(order), start=1):
        rank = n - rank_from_end + 1
        value = min(running_min, p_value * n / rank)
        adjusted[idx] = value
        running_min = value
    return adjusted


def p_value_display(value: float) -> str:
    if math.isnan(value):
        return ""
    if value == 0:
        return "<1e-300"
    if value < 0.001:
        return f"{value:.1e}"
    return f"{value:.3g}"


def collect_reads(ref_lengths: dict[str, int]) -> pd.DataFrame:
    rows = []
    for sequence, no_sv40, sv40 in PAIRS:
        for construct, promoter_status in ((no_sv40, "noSV40"), (sv40, "SV40")):
            bam_path = BAM_DIR / f"{construct}.bam"
            if not bam_path.exists():
                raise FileNotFoundError(f"Missing expected BAM: {bam_path}")

            ref_len = ref_lengths[construct]
            with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                for aln in bam.fetch(until_eof=True):
                    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                        continue
                    if not aln.has_tag("nc") or not aln.has_tag("bn"):
                        raise ValueError(f"Read {aln.query_name} in {bam_path} is missing nc or bn tag")

                    nc = int(aln.get_tag("nc"))
                    rows.append(
                        {
                            "read_name": aln.query_name,
                            "sequence": sequence,
                            "construct": construct,
                            "promoter_status": promoter_status,
                            "has_SV40": promoter_status == "SV40",
                            "reference_length": ref_len,
                            "read_length": aln.query_length or math.nan,
                            "mapq": aln.mapping_quality,
                            "nucleosome_count": nc,
                            "bp_per_nucleosome": float(aln.get_tag("bn")),
                            "nucleosomes_per_kb": nc / (ref_len / 1000.0),
                        }
                    )
    return pd.DataFrame(rows)


def summarize_construct(group: pd.DataFrame) -> dict[str, float]:
    nc = group["nucleosome_count"]
    density = group["nucleosomes_per_kb"]
    bn = group["bp_per_nucleosome"]
    return {
        "n_reads": len(group),
        "mean_nc": nc.mean(),
        "median_nc": nc.median(),
        "mean_nucleosomes_per_kb": density.mean(),
        "median_nucleosomes_per_kb": density.median(),
        "mean_bp_per_nucleosome": bn.mean(),
        "median_bp_per_nucleosome": bn.median(),
        "fraction_nc0": (nc == 0).mean(),
        "fraction_nc_lt3": (nc < 3).mean(),
        "fraction_nc_ge1": (nc >= 1).mean(),
        "mapq0_fraction": (group["mapq"] == 0).mean(),
        "median_read_length": group["read_length"].median(),
        "reference_length": group["reference_length"].iloc[0],
    }


def build_summaries(reads: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    construct_rows = []
    pair_rows = []
    p_values_nc = []
    p_values_density = []
    p_values_bn = []
    p_values_lt3 = []

    for sequence, no_sv40, sv40 in PAIRS:
        no_df = reads[(reads["sequence"] == sequence) & (reads["promoter_status"] == "noSV40")]
        sv_df = reads[(reads["sequence"] == sequence) & (reads["promoter_status"] == "SV40")]

        no_summary = summarize_construct(no_df)
        sv_summary = summarize_construct(sv_df)
        construct_rows.append({"sequence": sequence, "construct": no_sv40, "promoter_status": "noSV40", **no_summary})
        construct_rows.append({"sequence": sequence, "construct": sv40, "promoter_status": "SV40", **sv_summary})

        p_nc = mannwhitneyu(
            sv_df["nucleosome_count"],
            no_df["nucleosome_count"],
            alternative="two-sided",
        ).pvalue
        p_density = mannwhitneyu(
            sv_df["nucleosomes_per_kb"],
            no_df["nucleosomes_per_kb"],
            alternative="two-sided",
        ).pvalue
        p_bn = mannwhitneyu(
            sv_df["bp_per_nucleosome"],
            no_df["bp_per_nucleosome"],
            alternative="two-sided",
        ).pvalue
        no_lt3 = int((no_df["nucleosome_count"] < 3).sum())
        sv_lt3 = int((sv_df["nucleosome_count"] < 3).sum())
        p_lt3 = fisher_exact(
            [[sv_lt3, len(sv_df) - sv_lt3], [no_lt3, len(no_df) - no_lt3]],
            alternative="two-sided",
        ).pvalue
        p_values_nc.append(p_nc)
        p_values_density.append(p_density)
        p_values_bn.append(p_bn)
        p_values_lt3.append(p_lt3)

        pair_rows.append(
            {
                "sequence": sequence,
                "noSV40_n_reads": no_summary["n_reads"],
                "SV40_n_reads": sv_summary["n_reads"],
                "noSV40_median_nc": no_summary["median_nc"],
                "SV40_median_nc": sv_summary["median_nc"],
                "delta_median_nc": sv_summary["median_nc"] - no_summary["median_nc"],
                "noSV40_mean_nc": no_summary["mean_nc"],
                "SV40_mean_nc": sv_summary["mean_nc"],
                "delta_mean_nc": sv_summary["mean_nc"] - no_summary["mean_nc"],
                "noSV40_median_nucleosomes_per_kb": no_summary["median_nucleosomes_per_kb"],
                "SV40_median_nucleosomes_per_kb": sv_summary["median_nucleosomes_per_kb"],
                "delta_median_nucleosomes_per_kb": (
                    sv_summary["median_nucleosomes_per_kb"] - no_summary["median_nucleosomes_per_kb"]
                ),
                "noSV40_mean_nucleosomes_per_kb": no_summary["mean_nucleosomes_per_kb"],
                "SV40_mean_nucleosomes_per_kb": sv_summary["mean_nucleosomes_per_kb"],
                "delta_mean_nucleosomes_per_kb": (
                    sv_summary["mean_nucleosomes_per_kb"] - no_summary["mean_nucleosomes_per_kb"]
                ),
                "noSV40_median_bp_per_nucleosome": no_summary["median_bp_per_nucleosome"],
                "SV40_median_bp_per_nucleosome": sv_summary["median_bp_per_nucleosome"],
                "delta_median_bp_per_nucleosome": (
                    sv_summary["median_bp_per_nucleosome"] - no_summary["median_bp_per_nucleosome"]
                ),
                "noSV40_fraction_nc0": no_summary["fraction_nc0"],
                "SV40_fraction_nc0": sv_summary["fraction_nc0"],
                "noSV40_n_nc_lt3": no_lt3,
                "SV40_n_nc_lt3": sv_lt3,
                "noSV40_fraction_nc_lt3": no_summary["fraction_nc_lt3"],
                "SV40_fraction_nc_lt3": sv_summary["fraction_nc_lt3"],
                "delta_fraction_nc_lt3": sv_summary["fraction_nc_lt3"] - no_summary["fraction_nc_lt3"],
                "noSV40_mapq0_fraction": no_summary["mapq0_fraction"],
                "SV40_mapq0_fraction": sv_summary["mapq0_fraction"],
                "nc_mannwhitney_p": p_nc,
                "density_mannwhitney_p": p_density,
                "bn_mannwhitney_p": p_bn,
                "nc_lt3_fisher_p": p_lt3,
            }
        )

    pair_df = pd.DataFrame(pair_rows)
    pair_df["nc_mannwhitney_q_bh"] = benjamini_hochberg(p_values_nc)
    pair_df["density_mannwhitney_q_bh"] = benjamini_hochberg(p_values_density)
    pair_df["bn_mannwhitney_q_bh"] = benjamini_hochberg(p_values_bn)
    pair_df["nc_lt3_fisher_q_bh"] = benjamini_hochberg(p_values_lt3)
    for col in ("nc_mannwhitney", "density_mannwhitney", "bn_mannwhitney"):
        pair_df[f"{col}_p_display"] = pair_df[f"{col}_p"].map(p_value_display)
        pair_df[f"{col}_q_bh_display"] = pair_df[f"{col}_q_bh"].map(p_value_display)
    pair_df["nc_lt3_fisher_p_display"] = pair_df["nc_lt3_fisher_p"].map(p_value_display)
    pair_df["nc_lt3_fisher_q_bh_display"] = pair_df["nc_lt3_fisher_q_bh"].map(p_value_display)

    return pd.DataFrame(construct_rows), pair_df


def build_matched_pair_summary(pair_df: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        ("delta_median_nc", "SV40 - noSV40 median nucleosome count"),
        ("delta_mean_nc", "SV40 - noSV40 mean nucleosome count"),
        ("delta_median_nucleosomes_per_kb", "SV40 - noSV40 median nucleosomes/kb"),
        ("delta_mean_nucleosomes_per_kb", "SV40 - noSV40 mean nucleosomes/kb"),
        ("delta_median_bp_per_nucleosome", "SV40 - noSV40 median bp/nucleosome"),
    ]
    rows = []
    for metric, label in metrics:
        values = pair_df[metric].astype(float)
        stat, p_value = wilcoxon(values, zero_method="wilcox", alternative="two-sided")
        rows.append(
            {
                "metric": metric,
                "description": label,
                "n_pairs": len(values),
                "median_delta_across_pairs": values.median(),
                "mean_delta_across_pairs": values.mean(),
                "wilcoxon_statistic": stat,
                "wilcoxon_p": p_value,
                "wilcoxon_p_display": p_value_display(p_value),
            }
        )
    return pd.DataFrame(rows)


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.png", bbox_inches="tight", dpi=600)
    plt.close(fig)


def style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.8, alpha=0.8)
    ax.set_axisbelow(True)


def violin_box(ax: plt.Axes, grouped_values: list[np.ndarray], positions: list[float], colors: list[str]) -> None:
    parts = ax.violinplot(grouped_values, positions=positions, widths=0.32, showmeans=False, showmedians=False)
    for body, color in zip(parts["bodies"], colors):
        body.set_facecolor(color)
        body.set_edgecolor("#333333")
        body.set_alpha(0.45)
        body.set_linewidth(0.6)
    for key in ("cbars", "cmins", "cmaxes"):
        parts[key].set_color("#777777")
        parts[key].set_linewidth(0.5)

    box = ax.boxplot(
        grouped_values,
        positions=positions,
        widths=0.16,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#111111", "linewidth": 1.2},
        boxprops={"edgecolor": "#333333", "linewidth": 0.6},
        whiskerprops={"color": "#333333", "linewidth": 0.6},
        capprops={"color": "#333333", "linewidth": 0.6},
    )
    for patch, color in zip(box["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)


def make_distribution_figure(reads: pd.DataFrame, metric: str, ylabel: str, title: str, stem: str) -> None:
    sequences = [p[0] for p in PAIRS]
    values = []
    positions = []
    colors = []
    xticks = []
    for i, sequence in enumerate(sequences):
        base = i * 2.0
        no_vals = reads[(reads["sequence"] == sequence) & (reads["promoter_status"] == "noSV40")][metric].to_numpy()
        sv_vals = reads[(reads["sequence"] == sequence) & (reads["promoter_status"] == "SV40")][metric].to_numpy()
        values.extend([no_vals, sv_vals])
        positions.extend([base - 0.32, base + 0.32])
        colors.extend([COLORS["noSV40"], COLORS["SV40"]])
        xticks.append(base)

    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    violin_box(ax, values, positions, colors)
    ax.set_xticks(xticks)
    ax.set_xticklabels(sequences, rotation=35, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(
        handles=[
            plt.Rectangle((0, 0), 1, 1, color=COLORS["noSV40"], alpha=0.75, label="no-SV40"),
            plt.Rectangle((0, 0), 1, 1, color=COLORS["SV40"], alpha=0.75, label="SV40"),
        ],
        frameon=False,
        loc="upper left",
    )
    style_axes(ax)
    fig.tight_layout()
    save_figure(fig, stem)


def make_paired_delta_figure(pair_df: pd.DataFrame, metric_no: str, metric_sv: str, ylabel: str, title: str, stem: str) -> None:
    sequences = pair_df["sequence"].tolist()
    x = np.arange(len(sequences))

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for xpos, (_, row) in zip(x, pair_df.iterrows()):
        ax.plot([xpos - 0.22, xpos + 0.22], [row[metric_no], row[metric_sv]], color="#BDBDBD", linewidth=1.2)
    ax.scatter(x - 0.22, pair_df[metric_no], color=COLORS["noSV40"], label="no-SV40", s=52, zorder=3)
    ax.scatter(x + 0.22, pair_df[metric_sv], color=COLORS["SV40"], label="SV40", s=52, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(sequences, rotation=35, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(frameon=False)
    style_axes(ax)
    fig.tight_layout()
    save_figure(fig, stem)


def make_pooled_ecdf(reads: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    for status, color in (("noSV40", COLORS["noSV40"]), ("SV40", COLORS["SV40"])):
        vals = np.sort(reads[reads["promoter_status"] == status]["nucleosome_count"].to_numpy())
        y = np.arange(1, len(vals) + 1) / len(vals)
        ax.step(vals, y, where="post", color=color, linewidth=2.0, label=status.replace("noSV40", "no-SV40"))
    ax.set_xlabel("Nucleosome count per read")
    ax.set_ylabel("Cumulative fraction of reads")
    ax.set_title("Pooled nucleosome count distribution")
    ax.legend(frameon=False)
    style_axes(ax)
    fig.tight_layout()
    save_figure(fig, "sv40_chromatin_pooled_nc_ecdf")


def make_low_nucleosome_fraction_figure(pair_df: pd.DataFrame) -> None:
    sequences = pair_df["sequence"].tolist()
    x = np.arange(len(sequences))
    width = 0.36

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.bar(
        x - width / 2,
        pair_df["noSV40_fraction_nc_lt3"],
        width,
        color=COLORS["noSV40"],
        edgecolor="#333333",
        linewidth=0.4,
        label="no-SV40",
    )
    ax.bar(
        x + width / 2,
        pair_df["SV40_fraction_nc_lt3"],
        width,
        color=COLORS["SV40"],
        edgecolor="#333333",
        linewidth=0.4,
        label="SV40",
    )
    ax.set_xticks(x)
    ax.set_xticklabels(sequences, rotation=35, ha="right")
    ax.set_ylim(0, max(pair_df["noSV40_fraction_nc_lt3"].max(), pair_df["SV40_fraction_nc_lt3"].max()) * 1.22)
    ax.set_ylabel("Fraction of reads with <3 nucleosomes")
    ax.set_title("Low-nucleosome reads by sequence pair")
    ax.legend(frameon=False)
    style_axes(ax)

    ymax = ax.get_ylim()[1]
    for xpos, (_, row) in zip(x, pair_df.iterrows()):
        ax.text(
            xpos,
            max(row["noSV40_fraction_nc_lt3"], row["SV40_fraction_nc_lt3"]) + ymax * 0.025,
            row["nc_lt3_fisher_q_bh_display"],
            ha="center",
            va="bottom",
            fontsize=8,
        )

    fig.tight_layout()
    save_figure(fig, "sv40_chromatin_low_nucleosome_fraction")


def make_histogram_overlay_figure(reads: pd.DataFrame) -> None:
    sequences = [p[0] for p in PAIRS]
    max_nc = int(reads["nucleosome_count"].max())
    bins = np.arange(-0.5, max_nc + 1.5, 1)

    fig, axes = plt.subplots(3, 3, figsize=(10.2, 7.2), sharex=True, sharey=True)
    axes_flat = axes.ravel()

    for ax, sequence in zip(axes_flat, sequences):
        for status, color, label in (
            ("noSV40", COLORS["noSV40"], "no-SV40"),
            ("SV40", COLORS["SV40"], "SV40"),
        ):
            vals = reads[(reads["sequence"] == sequence) & (reads["promoter_status"] == status)][
                "nucleosome_count"
            ].to_numpy()
            weights = np.ones(len(vals)) / len(vals)
            ax.hist(
                vals,
                bins=bins,
                weights=weights,
                histtype="stepfilled",
                alpha=0.28,
                color=color,
                edgecolor=color,
                linewidth=1.4,
                label=label,
            )
            ax.hist(
                vals,
                bins=bins,
                weights=weights,
                histtype="step",
                color=color,
                linewidth=1.4,
            )
        ax.set_title(sequence, fontsize=10)
        style_axes(ax)

    for ax in axes_flat[len(sequences) :]:
        ax.axis("off")

    axes_flat[0].legend(frameon=False, loc="upper left", fontsize=9)
    fig.supxlabel("Nucleosome count per read", y=0.04)
    fig.supylabel("Fraction of reads within construct", x=0.04)
    fig.suptitle("Nucleosome count distributions by sequence pair", y=0.98, fontsize=13)
    fig.tight_layout(rect=(0.04, 0.04, 1.0, 0.96))
    save_figure(fig, "sv40_chromatin_nc_histogram_overlay_per_pair")


def main() -> None:
    ref_lengths = load_reference_lengths(REF_FAI)
    reads = collect_reads(ref_lengths)
    construct_df, pair_df = build_summaries(reads)
    matched_df = build_matched_pair_summary(pair_df)

    reads_out = OUT_DIR / "sv40_chromatin_per_read.tsv"
    construct_out = OUT_DIR / "sv40_chromatin_construct_summary.tsv"
    pair_out = OUT_DIR / "sv40_chromatin_pair_summary.tsv"
    matched_out = OUT_DIR / "sv40_chromatin_matched_pair_summary.tsv"

    reads.to_csv(reads_out, sep="\t", index=False)
    construct_df.to_csv(construct_out, sep="\t", index=False, float_format="%.6g")
    pair_df.to_csv(pair_out, sep="\t", index=False, float_format="%.6g")
    matched_df.to_csv(matched_out, sep="\t", index=False, float_format="%.6g")

    make_distribution_figure(
        reads,
        "nucleosome_count",
        "Nucleosome count per read",
        "Nucleosome counts in transfected plasmids",
        "sv40_chromatin_nc_distribution_per_pair",
    )
    make_distribution_figure(
        reads,
        "nucleosomes_per_kb",
        "Nucleosomes per kb",
        "Length-normalized chromatin occupancy",
        "sv40_chromatin_density_distribution_per_pair",
    )
    make_paired_delta_figure(
        pair_df,
        "noSV40_median_nc",
        "SV40_median_nc",
        "Median nucleosome count per read",
        "Matched-pair median nucleosome counts",
        "sv40_chromatin_median_nc_paired",
    )
    make_paired_delta_figure(
        pair_df,
        "noSV40_median_nucleosomes_per_kb",
        "SV40_median_nucleosomes_per_kb",
        "Median nucleosomes per kb",
        "Matched-pair chromatin occupancy density",
        "sv40_chromatin_median_density_paired",
    )
    make_pooled_ecdf(reads)
    make_low_nucleosome_fraction_figure(pair_df)
    make_histogram_overlay_figure(reads)

    print(f"Wrote {reads_out}")
    print(f"Wrote {construct_out}")
    print(f"Wrote {pair_out}")
    print(f"Wrote {matched_out}")
    print(f"Wrote figures to {FIG_DIR}")
    print(pair_df.to_string(index=False))
    print("\nMatched-pair summary:")
    print(matched_df.to_string(index=False))


if __name__ == "__main__":
    main()
