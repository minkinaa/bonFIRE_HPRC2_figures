#!/usr/bin/env python3
"""LTR13 (HERV) plasmid insert: motif scan with the current databases, joined to the TF-footprint occupancy of s109.

Scan settings as s11 (the main analysis): FIMO 5.5.9, both strands, --thresh 1e-3, 0-order background from all 6,000
main-library inserts (examples_v14/bg0.txt, rebuilt here if missing); HOCOMOCO v14 H14CORE (primary) and JASPAR 2026
CORE vertebrates non-redundant (cross-check), from motif_db.py. Sequence = the insert +/- 30 bp of plasmid context, in
the HERV contig's orientation (the LTR13 sits on the minus strand of the construct; FIMO scans both strands anyway).
A site is reported at p <= 1e-4 (the motif-change threshold of the main motif x footprint analysis).
Per site: TF-footprint share of reads (mean and max over the site, s109 plasmid_profiles.tsv.gz), FIRE share, gene
symbol (HOCOMOCO annotation; JASPAR name), HEK293T expression (mean CPM, BDF3LH_1-3, as s11; dimer = less expressed
partner). PS01779's transfected cell type is not recorded here, so expression is shown, not used as a filter.
Outputs output/locus_views/LTR13/motifs_v14/{scan.fa, fimo_{HOCOMOCO,JASPAR}.tsv.gz, sites.tsv}
Usage: s110_ltr13_motifs.py            (general env)
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

import motif_db as mdb

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / f"output/locus_views/LTR13/motifs{mdb.TAG}"
PROF = ROOT / "output/locus_views/LTR13/plasmid_profiles.tsv.gz"
REF = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/ONT_vs_PacBio_plasmid_FS/results/work/references/"
           "HPRC_all_plasmids_corrected.fa")
MEME_BIN = Path("/mmfs1/home/bmallo/miniconda3/envs/meme/bin")
HEK = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/NGN2/RNA-seq/delivery/results/"
           "BDF3LH-expression-matrix.tsv")
CONTIG, INS, PAD = "HERV", (3179, 4183), 30
P_FLOOR, P_SITE = 1e-3, 1e-4


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    with pysam.FastaFile(str(REF)) as fa:
        s0 = INS[0] - PAD
        seq = fa.fetch(CONTIG, s0, INS[1] + PAD).upper()
    fasta = OUT / "scan.fa"
    fasta.write_text(f">herv\n{seq}\n")
    bg = mdb.EXAMPLES / "bg0.txt"
    if not bg.exists():
        subprocess.run([MEME_BIN / "fasta-get-markov", "-m", "0", ROOT / "output/realign/refs/inserts.fa", bg],
                       check=True, capture_output=True)
    hits = []
    for db, path in mdb.DBS.items():
        raw = OUT / f"fimo_{db}.tsv"
        with open(raw, "w") as f:
            subprocess.run([MEME_BIN / "fimo", "--text", "--thresh", str(P_FLOOR), "--bfile", bg, path, fasta],
                           check=True, stdout=f, stderr=subprocess.DEVNULL)
        h = pd.read_csv(raw, sep="\t")
        subprocess.run(["gzip", "-f", raw], check=True)
        h["db"] = db
        hits.append(h)
    h = pd.concat(hits, ignore_index=True).rename(columns={"motif_id": "motif_id", "p-value": "p", "q-value": "q",
                                                           "matched_sequence": "hit_seq"})
    h["start0"] = h.start - 1 + s0                       # contig coordinates, 0-based half-open
    h["end0"] = h.stop + s0
    print(f"FIMO hits at p < {P_FLOOR}: {len(h):,} (HOCOMOCO {int((h.db == 'HOCOMOCO').sum()):,}, "
          f"JASPAR {int((h.db == 'JASPAR').sum()):,})")

    gene = {}
    for j in mdb.annotation():
        gene[j["name"]] = (j.get("masterlist_info", {}).get("species", {}).get("HUMAN", {}).get("gene_symbol")
                           or j["name"].split(".")[0]).upper()
    h["gene"] = [gene.get(m, (alt if isinstance(alt, str) else m).upper()) for m, alt in zip(h.motif_id, h.motif_alt_id)]
    hek = pd.read_csv(HEK, sep="\t")
    hek["cpm"] = hek[["BDF3LH_1_cpm", "BDF3LH_2_cpm", "BDF3LH_3_cpm"]].mean(axis=1)
    cpm = hek.groupby(hek.gene_name.str.upper()).cpm.max()
    h["hek_cpm"] = [np.nanmin(v) if not all(np.isnan(v)) else np.nan
                    for v in ([cpm.get(x, np.nan) for x in g.split("::")] for g in h.gene)]

    pr = pd.read_csv(PROF, sep="\t")
    tf, fire = pr.tf_share.to_numpy(), pr.fire_share.to_numpy()
    h["tf_mean"] = [np.nanmean(tf[a:b]) for a, b in zip(h.start0, h.end0)]
    h["tf_max"] = [np.nanmax(tf[a:b]) for a, b in zip(h.start0, h.end0)]
    h["fire_mean"] = [np.nanmean(fire[a:b]) for a, b in zip(h.start0, h.end0)]
    h["in_insert"] = (h.start0 >= INS[0]) & (h.end0 <= INS[1])
    h["insert_pos1"] = h.start0 - INS[0] + 1            # 1-based position within the insert (construct orientation)
    sites = h[(h.p <= P_SITE)].sort_values(["db", "p"])
    cols = ["db", "motif_id", "gene", "hek_cpm", "strand", "start0", "end0", "insert_pos1", "in_insert", "p", "q", "score",
            "hit_seq", "tf_mean", "tf_max", "fire_mean"]
    sites[cols].to_csv(OUT / "sites.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"sites at p <= {P_SITE}: {len(sites)} (HOCOMOCO {int((sites.db == 'HOCOMOCO').sum())}, "
          f"JASPAR {int((sites.db == 'JASPAR').sum())}); in insert {int(sites.in_insert.sum())}")


if __name__ == "__main__":
    main()
