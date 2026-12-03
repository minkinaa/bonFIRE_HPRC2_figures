#!/usr/bin/env python3
"""XL9 (chr6_32451902_32452150): which TF motif do the non-driver background variants create under the TF footprint
that only the non-driver plasmid alleles carry (user 2026-11-24: "on the non-driver haplotype, the variants seem to
generate a second motif that recruits a TF ... which TF motif is created")?

Footprint window: the bp (relative to the driver variant) where the mean TF-footprint share of the two non-driver plasmid
alleles (obw, obo) is >= 0.10 higher than the mean of the two driver alleles (dbw, dbo); from the s112 source table
(output/locus_views/XL9/figure/XL9_v1_source.tsv; plasmid_full_profiles.tsv.gz of s13).
Scan: FIMO 5.5.9, both strands, every position scored (--thresh 1), background examples_v14/bg0.txt (as s11), HOCOMOCO
v14 H14CORE + JASPAR 2026 (motif_db.py), on each designed allele insert (output/realign/refs/alleles.fa; the four inserts
have equal length, so positions are shared) from the footprint start - 30 to the footprint end + 30 bp.
A motif is "gained" at a start/strand when, in a non-driver allele, p <= 1e-4 and the hit overlaps the footprint window
by >= 6 bp and covers >= 1 background variant, and the same start/strand in the driver allele with the same driver-variant
state is >= 10-fold weaker (obw vs dbw, obo vs dbo). Reported per motif: best gained site, both pairs' p-values, the
variants inside the hit with the motif's information content at each, HEK293T expression (mean CPM, as s11).
Outputs output/locus_views/XL9/nondriver_motif_gain_v14/{window.tsv, scan_<allele>.fa, gained.tsv, all_window_hits.tsv.gz}
Usage: s113_xl9_nondriver_motif_gain.py            (general env)
"""
from __future__ import annotations

import io
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

import motif_db as mdb

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / f"output/locus_views/XL9/nondriver_motif_gain{mdb.TAG}"
SRC = ROOT / "output/locus_views/XL9/figure/XL9_v1_source.tsv"
MEME_BIN = Path("/mmfs1/home/bmallo/miniconda3/envs/meme/bin")
HEK = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/NGN2/RNA-seq/delivery/results/"
           "BDF3LH-expression-matrix.tsv")
PEAK, PAD, MIN_OV, P_SITE, FOLD, DTF = "chr6_32451902_32452150", 30, 6, 1e-4, 10, 0.10
CODE = {"driver_bg_with": "dbw", "driver_bg_without": "dbo", "outgroup_bg_with": "obw", "outgroup_bg_without": "obo"}


def read_meme_ic(path: Path) -> dict[str, np.ndarray]:
    """Information content per motif column (bits, uniform background) from a MEME file."""
    ic, name, rows = {}, None, []
    for line in open(path):
        t = line.split()
        if line.startswith("MOTIF"):
            name, rows = t[1], []
        elif name and t and all(_isnum(x) for x in t) and len(t) == 4:
            rows.append([float(x) for x in t])
            m = np.array(rows) + 1e-9
            ic[name] = 2 + (m * np.log2(m)).sum(1)
    return ic


def _isnum(x: str) -> bool:
    try:
        float(x)
        return True
    except ValueError:
        return False


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    al = ix[ix.peak_id == PEAK].set_index("role")
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as fa:
        ins = {CODE[r]: fa.fetch(al.loc[r, "contig"]).upper()[al.loc[r, "insert_start"]:al.loc[r, "insert_end"]]
               for r in al.index}
    n = len(ins["dbw"])
    assert {len(s) for s in ins.values()} == {n}
    diff = lambda a, b: [i for i in range(n) if ins[a][i] != ins[b][i]]
    snv = diff("dbw", "dbo")[0]
    bg = diff("dbw", "obw")
    assert bg == diff("dbo", "obo") and snv not in bg

    # footprint window from the plotted profiles
    s = pd.read_csv(SRC, sep="\t")
    p = s[s.track.str.startswith("plasmid_")].pivot(index="bp_from_driver", columns="track", values="tf_share")
    d = p[["plasmid_obw", "plasmid_obo"]].mean(1) - p[["plasmid_dbw", "plasmid_dbo"]].mean(1)
    up = d[(d >= DTF) & (d.index > 0)].index.astype(int)           # downstream of the driver (the CTCF site is at 0)
    w0, w1 = int(up.min()), int(up.max())
    assert list(range(w0, w1 + 1)) == list(up), up.tolist()        # one contiguous window
    fp0, fp1 = snv + w0, snv + w1 + 1                              # insert coordinates, 0-based half-open
    pd.DataFrame({"bp_from_driver": p.index, "tf_dbw": p.plasmid_dbw, "tf_dbo": p.plasmid_dbo, "tf_obw": p.plasmid_obw,
                  "tf_obo": p.plasmid_obo, "nondriver_minus_driver": d}).to_csv(OUT / "window.tsv", sep="\t",
                                                                                 index=False, float_format="%.4g")
    var_in = [i for i in bg if fp0 - PAD <= i < fp1 + PAD]
    print(f"footprint window: +{w0}..+{w1} bp from the driver variant (insert {fp0}-{fp1}); "
          f"background variants in window +/-{PAD}: " + ", ".join(f"{i - snv:+d} {ins['dbw'][i]}>{ins['obw'][i]}"
                                                                 for i in var_in))

    s0, s1 = max(0, fp0 - PAD), min(n, fp1 + PAD)
    ic = {}
    for path in mdb.DBS.values():
        ic.update(read_meme_ic(path))
    hits = []
    for c, seq in ins.items():
        fasta = OUT / f"scan_{c}.fa"
        fasta.write_text(f">{c}\n{seq[s0:s1]}\n")
        for db, path in mdb.DBS.items():
            r = subprocess.run([MEME_BIN / "fimo", "--text", "--thresh", "1", "--bfile",
                                mdb.EXAMPLES / "bg0.txt", path, fasta], check=True, capture_output=True, text=True)
            h = pd.read_csv(io.StringIO(r.stdout), sep="\t")
            h["db"], h["allele"] = db, c
            hits.append(h)
    h = pd.concat(hits, ignore_index=True).rename(columns={"p-value": "p", "matched_sequence": "hit_seq"})
    h["start0"] = h.start - 1 + s0                                 # insert coordinates
    h["end0"] = h.stop + s0
    h.drop(columns=["q-value", "sequence_name"], errors="ignore").to_csv(OUT / "all_window_hits.tsv.gz", sep="\t",
                                                                          index=False, float_format="%.4g")
    key = ["db", "motif_id", "start0", "end0", "strand"]
    w = h.pivot_table(index=key, columns="allele", values="p", aggfunc="min").reset_index()
    seqs = h.pivot_table(index=key, columns="allele", values="hit_seq", aggfunc="first").reset_index()
    w = w.merge(seqs, on=key, suffixes=("", "_seq"))
    alt = h.drop_duplicates("motif_id").set_index("motif_id").motif_alt_id

    gene = {}
    for j in mdb.annotation():
        gene[j["name"]] = (j.get("masterlist_info", {}).get("species", {}).get("HUMAN", {}).get("gene_symbol")
                           or j["name"].split(".")[0]).upper()
    hek = pd.read_csv(HEK, sep="\t")
    hek["cpm"] = hek[["BDF3LH_1_cpm", "BDF3LH_2_cpm", "BDF3LH_3_cpm"]].mean(axis=1)
    cpm = hek.groupby(hek.gene_name.str.upper()).cpm.max()

    w["ov"] = np.minimum(w.end0, fp1) - np.maximum(w.start0, fp0)
    w["vars"] = [[i for i in bg if a <= i < b] for a, b in zip(w.start0, w.end0)]
    w["fold_with"] = w.dbw / w.obw                                 # driver-variant present in both
    w["fold_without"] = w.dbo / w.obo
    g = w[(w.ov >= MIN_OV) & (w.vars.str.len() > 0)
          & (((w.obw <= P_SITE) & (w.fold_with >= FOLD)) | ((w.obo <= P_SITE) & (w.fold_without >= FOLD)))].copy()
    g["gene"] = [gene.get(m, str(alt.get(m, m)).upper()) for m in g.motif_id]
    g["hek_cpm"] = [np.nanmin([cpm.get(x, np.nan) for x in s.split("::")]) for s in g.gene]

    def var_desc(r) -> str:
        out = []
        L = r.end0 - r.start0
        for i in r.vars:
            col = i - r.start0 if r.strand == "+" else r.end0 - 1 - i
            out.append(f"{i - snv:+d} {ins['dbw'][i]}>{ins['obw'][i]} (IC {ic[r.motif_id][col]:.2f})"
                       if col < L and r.motif_id in ic else f"{i - snv:+d}")
        return "; ".join(out)

    g["variants_in_hit"] = [var_desc(r) for r in g.itertuples()]
    g["bp_from_driver"] = [f"{a - snv:+d}..{b - 1 - snv:+d}" for a, b in zip(g.start0, g.end0)]
    g["best_nd_p"] = g[["obw", "obo"]].min(1)
    g = g.sort_values("best_nd_p")
    cols = ["db", "motif_id", "gene", "hek_cpm", "strand", "bp_from_driver", "ov", "obw", "dbw", "fold_with", "obo",
            "dbo", "fold_without", "obw_seq", "dbw_seq", "variants_in_hit"]
    g[cols].to_csv(OUT / "gained.tsv", sep="\t", index=False, float_format="%.3g")
    best = g.drop_duplicates(["db", "motif_id"])
    print(f"gained motif sites (non-driver p <= {P_SITE}, >= {FOLD}x weaker on the driver allele, overlap >= {MIN_OV} bp,"
          f" covers a background variant): {len(g)} sites, {len(best)} motifs")
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(best[cols].head(40).to_string(index=False))
    # how strong were the driver allele's best motifs in the same window (lost motifs, for completeness)
    lost = w[(w.ov >= MIN_OV) & (w.vars.str.len() > 0) & (w.dbw <= P_SITE) & (w.obw / w.dbw >= FOLD)]
    print(f"motifs lost on the non-driver alleles in the window (dbw p <= {P_SITE}, >= {FOLD}x weaker on obw): "
          f"{len(lost)}")


if __name__ == "__main__":
    main()
