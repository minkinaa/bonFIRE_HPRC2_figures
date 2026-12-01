#!/usr/bin/env python3
"""
Full-length SV40 enrichment analysis from unfiltered aligned BAMs.

Compares +/-SV40 construct ratios in the untransfected input pool (PS01778)
and the transfected pool (PS01779), excluding chr17 because chr17_seq2_SV40
contains the wrong construct.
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


BASE = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/Projects/EMSA_V2")
REF_FAI = BASE / "ref" / "HPRC_all_plasmids_corrected.fa.fai"
OUT_DIR = BASE / "plasmid_bams"
FIG_DIR = OUT_DIR / "figures"

SAMPLES = {
    "input": {
        "label": "Input (PS01778)",
        "bam": BASE / "aligned_bams" / "PS01778.m21034_260528_221149.bc2052.aligned.bam",
    },
    "transfected": {
        "label": "Transfected (PS01779)",
        "bam": BASE / "aligned_bams" / "PS01779.m21034_260528_221149.bc2053.aligned.bam",
    },
}

PAIRS = [
    ("HERV", "HERV", "HERV_SV40"),
    ("chr1_seq1", "chr1_seq1", "chr1_seq1_SV40"),
    ("chr1_seq2", "chr1_seq2", "chr1_seq2_SV40"),
    ("chr6_seq1", "chr6_seq1", "chr6_seq1_SV40"),
    ("chr6_seq2", "chr6_seq2", "chr6_seq2_SV40"),
    ("chr12_seq1", "chr12_seq1", "chr12_seq1_SV40"),
    ("chr12_seq2", "chr12_seq2", "chr12_seq2_SV40"),
]

START_TOLERANCE_BP = 100
END_TOLERANCE_BP = 100
MIN_REF_SPAN_FRAC = 0.95

COLORS = {
    "input": "#4E79A7",
    "transfected": "#F28E2B",
    "fold": "#59A14F",
    "point": "#2F2F2F",
}


def load_reference_lengths(fai_path: Path) -> dict[str, int]:
    lengths = {}
    with fai_path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            lengths[fields[0]] = int(fields[1])
    return lengths


def is_full_length(aln: pysam.AlignedSegment, ref_len: int) -> bool:
    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
        return False
    if aln.reference_start is None or aln.reference_end is None:
        return False

    start_1based = aln.reference_start + 1
    end_1based = aln.reference_end
    ref_span = aln.reference_end - aln.reference_start

    return (
        start_1based <= START_TOLERANCE_BP
        and end_1based >= ref_len - END_TOLERANCE_BP
        and ref_span / ref_len >= MIN_REF_SPAN_FRAC
    )


def count_full_length_reads(bam_path: Path, contigs: list[str], ref_lengths: dict[str, int]) -> dict[str, int]:
    counts = {contig: 0 for contig in contigs}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for contig in contigs:
            for aln in bam.fetch(contig):
                if is_full_length(aln, ref_lengths[contig]):
                    counts[contig] += 1
    return counts


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    n = len(p_values)
    order = np.argsort(p_values)
    adjusted = np.empty(n, dtype=float)
    running_min = 1.0
    for rank_from_end, idx in enumerate(order[::-1], start=1):
        rank = n - rank_from_end + 1
        value = min(running_min, p_values[idx] * n / rank)
        adjusted[idx] = value
        running_min = value
    return adjusted.tolist()


def ratio(sv40: int, no_sv40: int) -> float:
    return sv40 / no_sv40 if no_sv40 else math.nan


def fold_enrichment(trans_sv40: int, trans_no_sv40: int, input_sv40: int, input_no_sv40: int) -> float:
    input_ratio = ratio(input_sv40, input_no_sv40)
    trans_ratio = ratio(trans_sv40, trans_no_sv40)
    return trans_ratio / input_ratio if input_ratio and not math.isnan(input_ratio) else math.nan


def significance_label(q_value: float) -> str:
    if q_value < 0.001:
        return "***"
    if q_value < 0.01:
        return "**"
    if q_value < 0.05:
        return "*"
    return "ns"


def p_value_display(value: float) -> str:
    if math.isnan(value):
        return ""
    if value == 0:
        return "<1e-300"
    if value < 0.001:
        return f"{value:.1e}"
    return f"{value:.3g}"


def build_results(counts_by_sample: dict[str, dict[str, int]]) -> pd.DataFrame:
    rows = []
    p_values = []
    input_total_all = sum(counts_by_sample["input"][contig] for _, no_sv40, sv40 in PAIRS for contig in (no_sv40, sv40))
    trans_total_all = sum(
        counts_by_sample["transfected"][contig] for _, no_sv40, sv40 in PAIRS for contig in (no_sv40, sv40)
    )

    for sequence, no_sv40_name, sv40_name in PAIRS:
        input_no = counts_by_sample["input"][no_sv40_name]
        input_sv = counts_by_sample["input"][sv40_name]
        trans_no = counts_by_sample["transfected"][no_sv40_name]
        trans_sv = counts_by_sample["transfected"][sv40_name]
        input_pair_total = input_no + input_sv
        trans_pair_total = trans_no + trans_sv
        input_no_cpm = input_no / input_total_all * 1_000_000
        input_sv_cpm = input_sv / input_total_all * 1_000_000
        trans_no_cpm = trans_no / trans_total_all * 1_000_000
        trans_sv_cpm = trans_sv / trans_total_all * 1_000_000
        fe = fold_enrichment(trans_sv, trans_no, input_sv, input_no)

        odds_ratio, p_value = fisher_exact(
            [[trans_sv, trans_no], [input_sv, input_no]],
            alternative="two-sided",
        )
        p_values.append(p_value)
        rows.append(
            {
                "sequence": sequence,
                "input_noSV40": input_no,
                "input_SV40": input_sv,
                "input_ratio": ratio(input_sv, input_no),
                "input_pair_total": input_pair_total,
                "input_SV40_fraction": input_sv / input_pair_total if input_pair_total else math.nan,
                "transfected_noSV40": trans_no,
                "transfected_SV40": trans_sv,
                "transfected_ratio": ratio(trans_sv, trans_no),
                "transfected_pair_total": trans_pair_total,
                "transfected_SV40_fraction": trans_sv / trans_pair_total if trans_pair_total else math.nan,
                "delta_SV40_fraction": (
                    trans_sv / trans_pair_total - input_sv / input_pair_total if input_pair_total and trans_pair_total else math.nan
                ),
                "fold_enrichment": fe,
                "log2_fold_enrichment": math.log2(fe) if fe > 0 else math.nan,
                "input_noSV40_cpm": input_no_cpm,
                "input_SV40_cpm": input_sv_cpm,
                "transfected_noSV40_cpm": trans_no_cpm,
                "transfected_SV40_cpm": trans_sv_cpm,
                "noSV40_output_input_norm": trans_no_cpm / input_no_cpm if input_no_cpm else math.nan,
                "SV40_output_input_norm": trans_sv_cpm / input_sv_cpm if input_sv_cpm else math.nan,
                "fisher_odds_ratio": odds_ratio,
                "p_value": p_value,
            }
        )

    q_values = benjamini_hochberg(p_values)
    for row, q_value in zip(rows, q_values):
        row["q_value_bh"] = q_value
        row["p_value_display"] = p_value_display(row["p_value"])
        row["q_value_bh_display"] = p_value_display(q_value)

    pooled = {
        "sequence": "overall_pooled",
        "input_noSV40": sum(row["input_noSV40"] for row in rows),
        "input_SV40": sum(row["input_SV40"] for row in rows),
        "transfected_noSV40": sum(row["transfected_noSV40"] for row in rows),
        "transfected_SV40": sum(row["transfected_SV40"] for row in rows),
    }
    pooled["input_pair_total"] = pooled["input_noSV40"] + pooled["input_SV40"]
    pooled["transfected_pair_total"] = pooled["transfected_noSV40"] + pooled["transfected_SV40"]
    pooled["input_ratio"] = ratio(pooled["input_SV40"], pooled["input_noSV40"])
    pooled["input_SV40_fraction"] = pooled["input_SV40"] / pooled["input_pair_total"]
    pooled["transfected_ratio"] = ratio(pooled["transfected_SV40"], pooled["transfected_noSV40"])
    pooled["transfected_SV40_fraction"] = pooled["transfected_SV40"] / pooled["transfected_pair_total"]
    pooled["delta_SV40_fraction"] = pooled["transfected_SV40_fraction"] - pooled["input_SV40_fraction"]
    pooled["fold_enrichment"] = fold_enrichment(
        pooled["transfected_SV40"],
        pooled["transfected_noSV40"],
        pooled["input_SV40"],
        pooled["input_noSV40"],
    )
    pooled["log2_fold_enrichment"] = math.log2(pooled["fold_enrichment"])
    pooled["input_noSV40_cpm"] = pooled["input_noSV40"] / input_total_all * 1_000_000
    pooled["input_SV40_cpm"] = pooled["input_SV40"] / input_total_all * 1_000_000
    pooled["transfected_noSV40_cpm"] = pooled["transfected_noSV40"] / trans_total_all * 1_000_000
    pooled["transfected_SV40_cpm"] = pooled["transfected_SV40"] / trans_total_all * 1_000_000
    pooled["noSV40_output_input_norm"] = pooled["transfected_noSV40_cpm"] / pooled["input_noSV40_cpm"]
    pooled["SV40_output_input_norm"] = pooled["transfected_SV40_cpm"] / pooled["input_SV40_cpm"]
    pooled["fisher_odds_ratio"], pooled["p_value"] = fisher_exact(
        [
            [pooled["transfected_SV40"], pooled["transfected_noSV40"]],
            [pooled["input_SV40"], pooled["input_noSV40"]],
        ],
        alternative="two-sided",
    )
    pooled["q_value_bh"] = math.nan
    pooled["p_value_display"] = p_value_display(pooled["p_value"])
    pooled["q_value_bh_display"] = ""
    rows.append(pooled)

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


def make_ratio_figure(df: pd.DataFrame) -> None:
    plot_df = df[df["sequence"] != "overall_pooled"].copy()
    x = np.arange(len(plot_df))
    width = 0.36

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.bar(
        x - width / 2,
        plot_df["input_ratio"],
        width,
        color=COLORS["input"],
        edgecolor="#333333",
        linewidth=0.4,
        label="Input",
    )
    ax.bar(
        x + width / 2,
        plot_df["transfected_ratio"],
        width,
        color=COLORS["transfected"],
        edgecolor="#333333",
        linewidth=0.4,
        label="Transfected",
    )

    ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(plot_df["sequence"], rotation=35, ha="right")
    ax.set_ylabel("SV40 / no-SV40 read ratio")
    ax.set_title("SV40 Replication Plasmid Enrichment")
    ax.legend(frameon=False)
    style_axes(ax)
    fig.tight_layout()
    save_figure(fig, "sv40_full_length_ratio_per_pair")


def make_fold_figure(df: pd.DataFrame) -> None:
    plot_df = df[df["sequence"] != "overall_pooled"].copy()
    x = np.arange(len(plot_df))

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    bars = ax.bar(x, plot_df["fold_enrichment"], color=COLORS["fold"], edgecolor="#333333", linewidth=0.4)
    ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(plot_df["sequence"], rotation=35, ha="right")
    ax.set_ylabel("Fold enrichment after transfection")
    ax.set_title("SV40 enrichment normalized to input pool")
    ax.set_ylim(0, max(plot_df["fold_enrichment"]) * 1.22)
    style_axes(ax)

    for bar, (_, row) in zip(bars, plot_df.iterrows()):
        height = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            height + max(plot_df["fold_enrichment"]) * 0.035,
            f"{height:.2f}x\n{significance_label(row['q_value_bh'])}",
            ha="center",
            va="bottom",
            fontsize=8,
        )

    fig.tight_layout()
    save_figure(fig, "sv40_full_length_fold_enrichment")


def make_fraction_figure(df: pd.DataFrame) -> None:
    plot_df = df[df["sequence"] != "overall_pooled"].copy()
    x = np.arange(len(plot_df))
    width = 0.36

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.bar(
        x - width / 2,
        plot_df["input_SV40_fraction"],
        width,
        color=COLORS["input"],
        edgecolor="#333333",
        linewidth=0.4,
        label="Input",
    )
    ax.bar(
        x + width / 2,
        plot_df["transfected_SV40_fraction"],
        width,
        color=COLORS["transfected"],
        edgecolor="#333333",
        linewidth=0.4,
        label="Transfected",
    )
    ax.set_xticks(x)
    ax.set_xticklabels(plot_df["sequence"], rotation=35, ha="right")
    ax.set_ylim(0, 1)
    ax.set_ylabel("SV40 fraction within matched pair")
    ax.set_title("SV40 fraction normalized within each sequence pair")
    ax.legend(frameon=False)
    style_axes(ax)
    fig.tight_layout()
    save_figure(fig, "sv40_full_length_sv40_fraction_per_pair")


def make_construct_norm_figure(df: pd.DataFrame) -> None:
    plot_df = df[df["sequence"] != "overall_pooled"].copy()
    x = np.arange(len(plot_df))
    width = 0.36

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.bar(
        x - width / 2,
        plot_df["noSV40_output_input_norm"],
        width,
        color="#9C755F",
        edgecolor="#333333",
        linewidth=0.4,
        label="no-SV40",
    )
    ax.bar(
        x + width / 2,
        plot_df["SV40_output_input_norm"],
        width,
        color="#76B7B2",
        edgecolor="#333333",
        linewidth=0.4,
        label="SV40",
    )
    ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(plot_df["sequence"], rotation=35, ha="right")
    ax.set_ylabel("Output / input normalized abundance")
    ax.set_title("Construct-level normalized abundance changes")
    ax.legend(frameon=False)
    style_axes(ax)
    fig.tight_layout()
    save_figure(fig, "sv40_full_length_construct_output_input_norm")


def make_pooled_summary_figure(df: pd.DataFrame) -> None:
    pooled = df[df["sequence"] == "overall_pooled"].iloc[0]

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.4), gridspec_kw={"width_ratios": [1.25, 1.0]})

    ratio_ax = axes[0]
    ratio_values = [pooled["input_ratio"], pooled["transfected_ratio"]]
    ratio_ax.bar([0, 1], ratio_values, color=[COLORS["input"], COLORS["transfected"]], edgecolor="#333333", linewidth=0.4)
    ratio_ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0)
    ratio_ax.set_xticks([0, 1])
    ratio_ax.set_xticklabels(["Input", "Transfected"])
    ratio_ax.set_ylabel("Pooled SV40 / no-SV40 ratio")
    ratio_ax.set_title("Pooled ratios")
    for xpos, value in enumerate(ratio_values):
        ratio_ax.text(xpos, value + max(ratio_values) * 0.04, f"{value:.2f}", ha="center", va="bottom", fontsize=9)
    style_axes(ratio_ax)

    fold_ax = axes[1]
    fold_ax.bar([0], [pooled["fold_enrichment"]], color=COLORS["fold"], edgecolor="#333333", linewidth=0.4)
    fold_ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0)
    fold_ax.set_xticks([0])
    fold_ax.set_xticklabels(["SV40"])
    fold_ax.set_ylabel("Fold enrichment")
    fold_ax.set_title("Pooled enrichment")
    fold_ax.text(
        0,
        pooled["fold_enrichment"] + pooled["fold_enrichment"] * 0.06,
        f"{pooled['fold_enrichment']:.2f}x",
        ha="center",
        va="bottom",
        fontsize=10,
    )
    fold_ax.set_ylim(0, pooled["fold_enrichment"] * 1.25)
    style_axes(fold_ax)

    fig.suptitle("Full-length SV40 plasmid enrichment", y=1.02, fontsize=12)
    fig.tight_layout()
    save_figure(fig, "sv40_full_length_pooled_summary")


def main() -> None:
    ref_lengths = load_reference_lengths(REF_FAI)
    contigs = sorted({name for _, no_sv40, sv40 in PAIRS for name in (no_sv40, sv40)})

    missing = [contig for contig in contigs if contig not in ref_lengths]
    if missing:
        raise ValueError(f"Missing contigs in {REF_FAI}: {', '.join(missing)}")

    counts_by_sample = {}
    for sample_key, sample in SAMPLES.items():
        counts_by_sample[sample_key] = count_full_length_reads(sample["bam"], contigs, ref_lengths)

    df = build_results(counts_by_sample)
    out_tsv = OUT_DIR / "sv40_full_length_enrichment_per_seq.tsv"
    df.to_csv(out_tsv, sep="\t", index=False, float_format="%.6g")

    make_ratio_figure(df)
    make_fold_figure(df)
    make_fraction_figure(df)
    make_construct_norm_figure(df)
    make_pooled_summary_figure(df)

    print(f"Wrote {out_tsv}")
    print(f"Wrote figures to {FIG_DIR}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
