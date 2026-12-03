#!/usr/bin/env python3
"""Export the data tables of the XL9 and LTR13 locus figures for the public figure repository.

Figures (chosen by the user 2026-12-03):
  1  XL9 single molecules + CTCF-NFI co-binding odds ratio: Writing/xl9_supplementary_figure_2026-11-30_v3 (s143 v3)
  2  XL9 genomic + plasmid FIRE / TF-footprint tracks, four plasmid alleles: output/locus_views/XL9/figure/XL9_v1 (s112)
  3  LTR13 genomic + plasmid tracks: output/locus_views/LTR13/figure/LTR13_genomic_plasmid (s112 + s114)
Writes <repo>/Plasmid-fiber-seq-code/locus_figures/data/*.tsv and checks each table against the tables the figures were
drawn from. Run with the `general` env and PyMuPDF on PYTHONPATH (s112 reads the XL9 haplotype-tool PDF).
Usage: export_locus_tables.py <repo>/Plasmid-fiber-seq-code
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/plasmid_background"))
import s112_locus_panels_master_style as s112  # noqa: E402
from s138_xl9_cooccupancy import BAM, CONTIG, CTCF, NFI, classify  # noqa: E402
from s63_fp_occupancy import read_features  # noqa: E402

DEST = Path(sys.argv[1]) / "locus_figures/data"
DEST.mkdir(parents=True, exist_ok=True)
CODE_NAME = {"dbw": "driver_plus", "dbo": "driver_minus", "obw": "nondriver_plus", "obo": "nondriver_minus"}
W = (3640, 3790)                 # window drawn in figure 1 (contig 0-based); both motif cores lie inside it
PROV = []


def note(rel):
    p = ROOT / rel
    PROV.append(dict(source=rel, md5=hashlib.md5(p.read_bytes()).hexdigest()))
    return p


def write(df, name):
    df.to_csv(DEST / name, sep="\t", index=False, float_format="%.6g")
    PROV.append(dict(source=f"-> {name}", md5=""))
    print(f"{name}: {len(df)} rows, {(DEST / name).stat().st_size / 1e3:.0f} kB")


# ---------------------------------------------------------------- 1. XL9 single molecules (s138 / s140 / s143)
note(str(BAM.relative_to(ROOT)) + ".bai")
S = pd.read_csv(note("output/locus_views/XL9/cooccupancy/molecules.tsv"), sep="\t",
                keep_default_na=False).set_index(["allele", "read"])
mols, feats = [], []
with pysam.AlignmentFile(str(BAM)) as f:
    for code, contig in CONTIG.items():
        for rec in f.fetch(contig):
            if rec.flag & 0x904 or not (rec.reference_start <= CTCF[0] and rec.reference_end >= NFI[1]):
                continue
            feat = read_features(rec)
            if feat is None:
                continue
            fps, msps = [tuple(x) for x in feat[0]], [tuple(x) for x in feat[1]]
            keep = lambda iv: iv[0] < W[1] and iv[1] > W[0]
            fw, mw = [x for x in fps if keep(x)], [x for x in msps if keep(x)]
            # the window features alone give the same call as the whole read (both cores are inside the window)
            assert classify(fw, mw, "primary") == classify(fps, msps, "primary"), rec.query_name
            c, n, _, why = classify(fps, msps, "primary")
            s = S.loc[(code, rec.query_name)]
            assert (c, n, why) == (str(s.primary_ctcf) == "True", str(s.primary_nfi) == "True", s.primary_excluded)
            mols.append(dict(allele=CODE_NAME[code], read=rec.query_name, read_start=rec.reference_start,
                             read_end=rec.reference_end))
            for kind, ivs in (("footprint", fw), ("msp", mw)):
                for a, b, L in ivs:
                    feats.append(dict(allele=CODE_NAME[code], read=rec.query_name, feature=kind, start=a, end=b,
                                      length=L))
M = pd.DataFrame(mols)
assert len(M) == len(S), (len(M), len(S))
# plotting order of the open molecules in the published stacks (s143 Source Data). It follows the s140 sort key
# exactly; molecules with equal keys (many full-length reads start on the same base) are in the order s143 drew them.
src_a = pd.read_excel(note("output/locus_views/XL9/supp_figure/source_data.xlsx"), sheet_name="a_molecules")
src_a["allele"] = src_a.allele_code.map(CODE_NAME)
M = M.merge(src_a[["allele", "read", "row"]], on=["allele", "read"], how="left")
assert M.row.notna().sum() == len(src_a) == 338
M["row"] = M.row.astype("Int64")
write(M, "xl9_molecules.tsv")
write(pd.DataFrame(feats), "xl9_molecule_features.tsv")
write(pd.DataFrame({"site": ["CTCF", "NFI"], "start": [CTCF[0], NFI[0]], "end": [CTCF[1], NFI[1]]}),
      "xl9_motif_cores.tsv")
# allele labels as in the figure (s140): driver variant = rs9271562 G>A in the CTCF motif; the G haplotype's own
# background variants create the NFI motif
write(pd.DataFrame({"allele": ["nondriver_minus", "driver_minus", "nondriver_plus", "driver_plus"],
                    "haplotype": ["G", "A", "G", "A"], "rs9271562": ["G", "G", "A", "A"],
                    "kind": ["natural", "synthetic", "synthetic", "natural"],
                    "ctcf_motif": ["intact", "intact", "disrupted", "disrupted"],
                    "nfi_motif": ["intact", "disrupted", "intact", "disrupted"]}), "xl9_alleles.tsv")

# ---------------------------------------------------------------- 2. XL9 tracks (s112 xl9_v1)
L = s112.xl9_locus()
src = pd.read_csv(note("output/locus_views/XL9/figure/XL9_v1_source.tsv"), sep="\t", low_memory=False)
zero = L.ins0 + L.snv
TR = {"genomic_driver_plus": "genomic_driver", "genomic_nondriver_minus": "genomic_nondriver",
      "plasmid_dbw": "plasmid_driver_plus", "plasmid_dbo": "plasmid_driver_minus",
      "plasmid_obw": "plasmid_nondriver_plus", "plasmid_obo": "plasmid_nondriver_minus"}
rows = []
for t, name in TR.items():
    d = src[src.track == t]
    assert len(d) == 308 and ((d.pos1 - 1 - zero) == d.bp_from_driver).all()
    rows.append(pd.DataFrame({"track": name, "bp": d.bp_from_driver.astype(int),
                              "fire_pct": (100 * d.fire_share).round(3), "footprint_pct": (100 * d.tf_share).round(3),
                              "backbone_fire_pct": (100 * d.backbone_L08_mean).round(3)}))
write(pd.concat(rows, ignore_index=True), "xl9_tracks.tsv")
# variant lines: insert positions where an allele differs from the HPRC consensus of the haplotype alignment
var = [dict(allele=CODE_NAME[c], bp=p - zero, base=b) for c in ("dbw", "dbo", "obw", "obo") for p, b in L.lines[c]]
write(pd.DataFrame(var), "xl9_variants.tsv")
strand = lambda r: getattr(r, "strand")
motifs = [dict(motif="CTCF", jaspar_id="MA0139.2", strand=strand(L.motif_row), start_bp=L.m0 - zero,
               end_bp=L.m1 - zero),
          dict(motif="NFI", jaspar_id="MA1527.2", strand=strand(L.nfi_row), start_bp=L.n0 - zero, end_bp=L.n1 - zero)]
for mm in motifs:                                      # sequence rows shown under each logo: motif +/- 1 bp
    a, b = mm["start_bp"] + zero - 1 - L.ins0, mm["end_bp"] + zero + 1 - L.ins0
    mm["driver_plus_seq"], mm["nondriver_minus_seq"] = L.ins["dbw"][a:b], L.ins["obo"][a:b]
write(pd.DataFrame(motifs), "xl9_motifs.tsv")
loc = dict(locus="XL9", peak=L.peak, insert_length_bp=L.n, driver_index=L.snv, y_max_pct=round(100 * L.ymax))
write(pd.DataFrame([loc]), "xl9_locus.tsv")

# ---------------------------------------------------------------- 3. LTR13 tracks (s112 ltr13_panel(genomic=True))
D = ROOT / "output/locus_views/LTR13"
lt = pd.read_csv(note("output/locus_views/LTR13/figure/LTR13_genomic_plasmid_source.tsv"), sep="\t")
summ = pd.read_csv(D / "summary.tsv", sep="\t", header=None, index_col=0)[1]
sites = pd.read_csv(note("output/locus_views/LTR13/motifs_v14/sites.tsv"), sep="\t")
row = sites[(sites.db == "JASPAR") & (sites.motif_id == "MA0139.2") & sites.in_insert].sort_values("p").iloc[0]
i0, i1 = int(summ.insert_start0), int(summ.insert_end0)
assert len(lt) == i1 - i0 and (lt.ltr13_bp_from_5prime == i1 - lt.construct_pos1).all()
write(pd.DataFrame({"ltr13_bp_from_5prime": lt.ltr13_bp_from_5prime, "base": lt.base_construct_plus,
                    "plasmid_fire_pct": (100 * lt.fire_share).round(3),
                    "plasmid_footprint_pct": (100 * lt.tf_share).round(3),
                    "genomic_fire_pct": (100 * lt.genomic_fire_share).round(3),
                    "genomic_footprint_pct": (100 * lt.genomic_tf_share).round(3),
                    "plasmid_reads": lt.coverage, "genomic_reads": lt.genomic_coverage}), "ltr13_tracks.tsv")
write(pd.DataFrame([dict(locus="LTR13", insert_length_bp=i1 - i0, y_max_pct=90,
                         plasmid_backbone_fire_pct=round(100 * float(lt.backbone_L08_mean.iloc[0]), 3),
                         motif="CTCF", jaspar_id="MA0139.2", motif_strand=row.strand,
                         motif_start_bp_from_5prime=i1 - int(row.end0), motif_end_bp_from_5prime=i1 - int(row.start0),
                         genomic_reads=int(lt.genomic_reads.iloc[0]), genomic_samples=lt.genomic_samples.iloc[0])]),
      "ltr13_locus.tsv")

# NFI logo matrix (JASPAR 2026); MA0139.2 is shipped with the main figure
jas = note("../../data/annotations/motifs/jaspar_2026/JASPAR2026_CORE_vertebrates_non-redundant.meme")
block = next(b for b in jas.read_text().split("MOTIF ") if b.startswith("MA1527.2 "))
(DEST / "MA1527.2.meme").write_text("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nMOTIF " + block.strip() + "\n")
pd.DataFrame(PROV).to_csv(Path(__file__).with_name("provenance_locus.tsv"), sep="\t", index=False)
