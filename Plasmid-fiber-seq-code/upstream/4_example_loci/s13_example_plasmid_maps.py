#!/usr/bin/env python3
"""Panels c/d: full-plasmid FIRE profiles of the four alleles of an example locus, with the backbone feature map.

Usage: s13_example_plasmid_maps.py <peak_id> <label>     e.g. chr5_181888137_181888327 c_CTCF
Run with the `general` env. Reads, filter and per-base FIRE share exactly as s12_example_profiles.py (Figure A core
filter; FIRE share = reads with a FIRE element over the base / reads covering it), over the whole contig; locus counts
asserted equal to Figure BG loci.tsv. Feature map: pGL4.11c_SV40.gb features lifted to the contig by exact sequence
match: output/plasmid_background/backbone_features.tsv (s1_backbone_tiles.py; 30 bp end anchors, which also place the
SV40 promoter / enhancer across the extra 72 bp repeat), shifted by the insert length right of the insert slot (3617);
strands from the GenBank file. Tile L08 (backbone reference, 2081-2273) and the insert are added.
--replot redraws from plasmid_full_profiles.tsv.gz without re-reading the BAM.
TF occupancy (2026-10-18): FiberHMM on the same reads (tf_footprints.py); per base, share of reads with a 20-60 bp
footprint over it (column tf_share).
Outputs output/plasmid_background/examples/<label>/{plasmid_full_profiles.tsv.gz, <label>_plasmid_map.png}
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/plasmid_background")]
from locus_view import genbank_features                                     # noqa: E402
from s12_example_profiles import BAM, CODE, HI, KEEP_XS, L08, LO, fire_intervals, ft_rows  # noqa: E402
import tf_footprints as tfp                                                 # noqa: E402

MAP_TYPES = {"CDS", "promoter", "rep_origin", "polyA_signal", "enhancer"}
SHORT = {"ori": "ori", "SV40 promoter": "SV40 promoter", "SV40 ori": "SV40 ori", "SV40 enhancer": "SV40 enhancer",
         "SV40 poly(A) signal": "SV40 pA", "hPEST": "hPEST", "luciferase": "luciferase", "poly(A) signal": "pA",
         "AmpR": "AmpR", "Genomic locus": "Genomic locus", "L08": "L08 (backbone ref.)"}
TRACKS = [("dbw", "Driver hap +", "-"), ("dbo", "Driver hap −", "--"),
          ("obw", "Outgroup hap +", "-"), ("obo", "Outgroup hap −", "--")]


def main(peak: str, label: str, replot: bool = False) -> None:
    out = ROOT / "output/plasmid_background/examples" / label
    out.mkdir(parents=True, exist_ok=True)
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    al = ix[ix.peak_id == peak].assign(code=lambda t: t.role.map(CODE)).set_index("code")
    assert len(al) == 4
    m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                     usecols=["read_name", "n_at", "n_m6a", "allele"])
    m6 = m6[m6.allele.isin(al.contig)]
    m6a = dict(zip(m6.read_name, m6.n_m6a / m6.n_at.where(m6.n_at > 0)))
    loci = pd.read_csv(ROOT / "output/bg/draft/loci.tsv", sep="\t").set_index("locus").loc[peak]
    prof, n_reads, seqs, tfprof = {}, {}, {}, {}
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as fa:
        for c, r in al.iterrows():
            seqs[c] = fa.fetch(r.contig).upper()
    if replot:
        t = pd.read_csv(out / "plasmid_full_profiles.tsv.gz", sep="\t")
        prof = {c: g.sort_values("pos1").fire_share.to_numpy() for c, g in t.groupby("allele")}
        n_reads = {c: int(loci[f"reads_{c}"]) for c in prof}
    with pysam.AlignmentFile(BAM) as src:
        for code, r in ([] if replot else al.iterrows()):
            Lc = len(seqs[code])
            tmp = out / f"tmp_full_{code}.bam"
            kept = 0
            cov, fire = np.zeros(Lc), np.zeros(Lc)
            with pysam.AlignmentFile(tmp, "wb", template=src) as dst:
                for rec in src.fetch(r.contig):
                    f = m6a.get(rec.query_name)
                    if (rec.flag & 0x904 or rec.get_tag("xt") != "assigned" or rec.get_tag("xs") not in KEEP_XS
                            or f is None or not LO <= f <= HI):
                        continue
                    kept += 1
                    for s, e in rec.get_blocks():
                        cov[s:e] += 1
                    dst.write(rec)
            n_pos = 0
            for rr, H in ft_rows(tmp):
                iv = fire_intervals(rr, H)
                for s, e in iv:
                    fire[s:min(e, Lc)] += 1
                n_pos += any(s < r.insert_end and e > r.insert_start for s, e in iv)
            # TF occupancy (user 2026-10-18): FiberHMM on the same reads; share of reads with a 20-60 bp footprint
            fh = out / f"tmp_full_{code}.fhmm.bam"
            tfp.call(tmp, fh)
            tcov, tocc, n_fh, n_ma = np.zeros(Lc), np.zeros(Lc), 0, 0
            with pysam.AlignmentFile(str(fh), check_sq=False) as fb:
                for rec in fb:
                    if rec.flag & 0x904:
                        continue
                    n_fh += 1
                    fps = tfp.tf_footprints(rec)
                    if fps is None:                          # FiberHMM skipped the read: out of both counts
                        continue
                    n_ma += 1
                    for s, e in rec.get_blocks():
                        tcov[s:e] += 1
                    for s, e in fps:
                        tocc[s:min(e, Lc)] += 1
            assert n_fh == kept, (code, n_fh, kept)
            print(f"{label} {code}: TF footprints from {n_ma} / {kept} reads (FiberHMM MA tag)")
            tfprof[code] = np.divide(tocc, tcov, out=np.full(Lc, np.nan), where=tcov > 0)
            fh.unlink()
            tmp.unlink()
            assert kept == loci[f"reads_{code}"] and n_pos == loci[f"fire_{code}"], (code, kept, n_pos)
            prof[code] = np.divide(fire, cov, out=np.full(Lc, np.nan), where=cov > 0)
            n_reads[code] = kept
    if not replot:
        pd.concat([pd.DataFrame({"allele": c, "pos1": np.arange(1, len(v) + 1), "fire_share": v, "tf_share": tfprof[c]})
                   for c, v in prof.items()]).to_csv(out / "plasmid_full_profiles.tsv.gz", sep="\t", index=False, float_format="%.5g")

    # ------------------------------------------------------------ figure (exploratory)
    ref = al.loc["dbw"]
    L = len(seqs["dbw"])
    assert max(len(s) for s in seqs.values()) - min(len(s) for s in seqs.values()) <= 5   # SNV or small indel
    strand = {lab: st for _, lab, _, _, st in genbank_features(ROOT / "pGL4.11c_SV40.gb")[1]}
    bf = pd.read_csv(ROOT / "output/plasmid_background/backbone_features.tsv", sep="\t")
    shift = ref.insert_end - ref.insert_start
    feats = [(r.kind, r.label, r.bb_start + shift * (r.bb_start >= 3617), r.bb_end + shift * (r.bb_start >= 3617),
              strand[r.label]) for r in bf.itertuples() if r.label in SHORT]
    feats += [("insert", "Genomic locus", ref.insert_start, ref.insert_end, 1), ("tile", "L08", L08[0], L08[1], 1)]
    missed = sorted(set(SHORT) - {f[1] for f in feats})
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 11})
    fig = plt.figure(figsize=(13.333, 7.5), dpi=200)
    gs = fig.add_gridspec(5, 1, height_ratios=[1, 1, 1, 1, 0.9], hspace=0.25, left=0.07, right=0.83, top=0.92,
                          bottom=0.08)
    axes = [fig.add_subplot(gs[i]) for i in range(5)]
    for ax, (code, lab, ls) in zip(axes, TRACKS):
        ax.axvspan(ref.insert_start, ref.insert_end, color="#FBE5D6", lw=0, zorder=0)
        ax.axvspan(*L08, color="#EEEEEE", lw=0, zorder=0)
        ax.plot(np.arange(1, len(prof[code]) + 1), prof[code], color="#1F6F8B", ls=ls, lw=1.2, zorder=2)   # own length (indel loci)
        bb = np.nanmean(prof[code][L08[0]:L08[1]])
        ax.axhline(bb, color="#2E2E2E", lw=0.8, ls=":", zorder=1)
        ax.set_xlim(1, L); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
        ax.tick_params(labelbottom=False)
        ax.spines[["top", "right"]].set_visible(False)
        ax.text(1.01, 0.5, f"{lab}\nFIRE+ {loci[f'fire_{code}'] / loci[f'reads_{code}']:.0%} "
                f"(n = {n_reads[code]:,})\nbackbone L08 {bb:.2f}", transform=ax.transAxes, va="center", fontsize=10)
    axes[1].set_ylabel("FIRE share of reads", y=-0.1)
    m = axes[4]
    lanes = []
    BP_PER_CHAR = 26                                  # 8 pt Arial on this axis width, measured from the render
    for ftype, lab, s, e, strand in sorted(feats, key=lambda f: f[2]):
        c, half = (s + e) / 2, BP_PER_CHAR * len(SHORT[lab]) / 2
        lo, hi = min(s, c - half), max(e, c + half)  # extent of the arrow plus its label underneath
        row = next((i for i, end in enumerate(lanes) if end < lo), len(lanes))
        if row == len(lanes):
            lanes.append(0)
        lanes[row] = hi + 30
        col = {"insert": "#D97836", "tile": "#A3A3A3"}.get(ftype, "#3D83BC" if "luc" in lab.lower() else "#9A9893")
        m.add_patch(matplotlib.patches.FancyArrow(s if strand > 0 else e, -row, (e - s) * strand, 0, width=0.32,
                                                  head_width=0.32, head_length=min(60, (e - s) * 0.4),
                                                  length_includes_head=True, color=col, lw=0))
        m.text(c, -row - 0.24, SHORT[lab], ha="center", va="top", fontsize=8, color="#222222")
    m.set_ylim(-len(lanes) + 0.2, 0.3); m.set_xlim(1, L); m.set_yticks([])
    m.spines[["top", "right", "left"]].set_visible(False)
    m.set_xlabel("Plasmid position (bp; linearized at NotI)")
    fig.suptitle(f"{label}: {peak}, full plasmid ({L:,} bp); beige = genomic locus, grey = backbone tile L08, "
                 f"dotted = mean FIRE share over L08", fontsize=11)
    fig.savefig(out / f"{Path(label).name}_plasmid_map.png")   # label may hold a sub-folder (s117)
    print(label, "reads", n_reads, "features not placed:", missed)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], "--replot" in sys.argv[3:])
