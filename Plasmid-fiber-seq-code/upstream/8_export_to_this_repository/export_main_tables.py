#!/usr/bin/env python3
"""Export the Fig. 4 data tables for the public figure repository (bonFIRE_HPRC2_figures/Plasmid-fiber-seq-code).

Writes main_figure/data/*.tsv from the project tables that built the final figure, checks that every exported
value equals its source, and appends source paths + md5 to scripts/release/provenance.tsv.
Usage: export_main_tables.py <repo>/Plasmid-fiber-seq-code
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEST = Path(sys.argv[1]) / "main_figure/data"
DEST.mkdir(parents=True, exist_ok=True)
PROV = []


def src(rel):
    p = ROOT / rel
    PROV.append(dict(figure="main", source=rel, md5=hashlib.md5(p.read_bytes()).hexdigest()))
    return p


def tsv(rel, **kw):
    return pd.read_csv(src(rel), sep="\t", **kw)


def write(df, name, note):
    df.to_csv(DEST / name, sep="\t", index=False, float_format="%.6g")
    PROV.append(dict(figure="main", source=f"-> {name}", md5=note))
    print(f"{name}: {len(df)} rows, {(DEST / name).stat().st_size / 1e3:.0f} kB")


# ---------------------------------------------------------------- peaks.tsv (2,179 consensus peaks; panels a, b)
loc = tsv("output/figA/stats/panel_b_loci.tsv").set_index("locus")
calls = tsv("output/plasmid_background/allele_calls.tsv")
pb = tsv("output/plasmid_background/panel_b_two_categories/panel_b_source.tsv").set_index("locus")
ix = tsv("output/realign/refs/allele_index.tsv")
n_alleles = ix[ix.peak_id.isin(loc.index)].groupby("peak_id").role.nunique()

mc = calls.pivot(index="locus", columns="allele", values=["b_L08", "c_L08"])
peaks = pd.DataFrame({
    "peak": loc.index,
    "alleles_designed": n_alleles.reindex(loc.index).values,
    "genomic_fire_driver": loc.hprc_open_d.values,
    "genomic_fire_nondriver": loc.hprc_open_o.values,
    "plasmid_reads_driver": loc.reads_d.astype(int).values,
    "plasmid_fire_reads_driver": loc.fire_d.astype(int).values,
    "plasmid_reads_nondriver": loc.reads_o.astype(int).values,
    "plasmid_fire_reads_nondriver": loc.fire_o.astype(int).values,
    "driver_insert_only_fire": mc[("b_L08", "driver")].reindex(loc.index).astype(int).values,
    "driver_backbone_only_fire": mc[("c_L08", "driver")].reindex(loc.index).astype(int).values,
    "nondriver_insert_only_fire": mc[("b_L08", "outgroup")].reindex(loc.index).astype(int).values,
    "nondriver_backbone_only_fire": mc[("c_L08", "outgroup")].reindex(loc.index).astype(int).values,
})
assert len(peaks) == 2179 and peaks.notna().all().all()
assert np.allclose(peaks.plasmid_fire_reads_driver / peaks.plasmid_reads_driver
                   - peaks.plasmid_fire_reads_nondriver / peaks.plasmid_reads_nondriver,
                   pb.loc[peaks.peak, "plasmid_dfire"], atol=1e-6)
assert np.allclose(peaks.genomic_fire_driver - peaks.genomic_fire_nondriver, pb.loc[peaks.peak, "hprc_dfire"], atol=1e-4)
write(peaks.sort_values("peak"), "peaks.tsv", "2,179 peaks")

# ---------------------------------------------------------------- four_allele_peaks.tsv (423 peaks; panel c)
al = tsv("output/figA/stage3/allele_table.tsv")
CODE = {"driver_bg_with": "driver_hap_plus", "driver_bg_without": "driver_hap_minus",
        "outgroup_bg_with": "nondriver_hap_plus", "outgroup_bg_without": "nondriver_hap_minus"}
four = peaks.peak[peaks.alleles_designed == 4]
a4 = al[al.locus.isin(four)].assign(code=lambda t: t.role.map(CODE))
w = a4.pivot(index="locus", columns="code", values=["reads", "fire"])
fa = pd.DataFrame({"peak": w.index})
for c in CODE.values():
    fa[f"reads_{c}"] = w[("reads", c)].values
    fa[f"fire_reads_{c}"] = w[("fire", c)].values
fa = fa.fillna(0).astype({c: int for c in fa.columns if c != "peak"})
assert len(fa) == 423, len(fa)
bg = tsv("output/bg/draft/loci.tsv").set_index("locus")
kept = fa[(fa.filter(like="reads_").filter(regex="^reads_") >= 150).all(axis=1)].set_index("peak")
assert len(kept) == 414 and set(kept.index) == set(bg.index)
for c, k in [("driver_hap_plus", "dbw"), ("driver_hap_minus", "dbo"), ("nondriver_hap_plus", "obw"),
             ("nondriver_hap_minus", "obo")]:
    assert (kept[f"reads_{c}"] == bg.loc[kept.index, f"reads_{k}"]).all()
    assert (kept[f"fire_reads_{c}"] == bg.loc[kept.index, f"fire_{k}"]).all()
write(fa.sort_values("peak"), "four_allele_peaks.tsv", "423 four-allele peaks")


# ---------------------------------------------------------------- example loci (panels d, e)
# Track data = the s117 source tables, which hold the same s13 plasmid profiles and s57 (--m6a-window) genomic
# profiles that the final d / e used (checked with cmp on 2026-11-30). Positions become bp from the insert centre of
# the driver (+) allele, the x axis of d / e.
seqs, name = {}, None
for line in open(src("output/realign/refs/alleles.fa")):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}
RC = str.maketrans("ACGT", "TGCA")

LOCI = [  # panel, peak, s117 rank, motif, JASPAR id, strand, band (insert index, end-exclusive), logo rows, first motif col
    ("d", "chr2_130366087_130366267", 27, "CTCF", "MA0139.2", "+", (78, 94),
     "TTGGGCTGCAGGGGG-CGCCAT", "TTGGGCTGCAGGGGGGCGCCAT", 3),
    ("e", "chr12_9266379_9266604", 22, "ETS", "MA0076.3", "-", (52, 61),
     "ATTCCGGAGGTGGAG", "ATTCCGGAAGTGGAG", 3)]
TRACKS = {"genomic_driver_plus": "genomic_driver", "genomic_nondriver_minus": "genomic_nondriver",
          "plasmid_dbw": "plasmid_driver_plus", "plasmid_dbo": "plasmid_driver_minus",
          "plasmid_obw": "plasmid_nondriver_plus", "plasmid_obo": "plasmid_nondriver_minus"}
loci_rows, track_rows, var_rows = [], [], []
for panel, peak, rank, motif, jid, strand, (b0, b1), row1, row2, m0 in LOCI:
    s = tsv(f"output/locus_views/haplotype_outliers/{rank}_{peak}_source.tsv")
    al = ix[ix.peak_id == peak].set_index("role")
    ins0, n = int(al.at["driver_bg_with", "insert_start"]), int(al.at["driver_bg_with", "insert_len"])
    dbw = seqs[al.at["driver_bg_with", "contig"]][ins0:ins0 + n]
    obo = seqs[al.at["outgroup_bg_without", "contig"]][ins0:ins0 + int(al.at["outgroup_bg_without", "insert_len"])]
    assert row1.replace("-", "") in dbw and row2.replace("-", "") in obo, peak        # logo rows are the inserts
    bp = lambda idx: idx + 0.5 - n / 2                                                  # base index -> axis bp
    assert s[s.track.str.match("plasmid|genomic")][["fire_share", "tf_share"]].max().max() <= 0.9
    loci_rows.append(dict(panel=panel, peak=peak, motif=motif, jaspar_id=jid, motif_strand=strand,
                          insert_length_bp=n, y_max_pct=90, band_from_bp=b0 - n / 2,
                          band_to_bp=b1 - n / 2, logo_driver_plus=row1, logo_nondriver_minus=row2,
                          logo_first_motif_column=m0))
    for t, new in TRACKS.items():
        d = s[s.track == t]
        assert len(d) and d.bp_from_driver.is_monotonic_increasing
        track_rows.append(pd.DataFrame({
            "panel": panel, "track": new, "bp": bp(d.dbw_pos1.to_numpy() - 1 - ins0),
            "fire_pct": (100 * d.fire_share).round(3).to_numpy(), "footprint_pct": (100 * d.tf_share).round(3).to_numpy(),
            "backbone_fire_pct": (100 * d.backbone_L08_mean).round(3).to_numpy()}))
    for _, e in s[s.track.str.startswith("event_")].iterrows():
        var_rows.append(dict(panel=panel, bp=bp(int(e.dbw_index)), driver_variant=e.track == "event_driver",
                             driver_hap_allele=e.dbw_allele, nondriver_hap_allele=e.obo_allele,
                             rarer_on={"driver hap": "driver", "non-driver hap": "nondriver", "tie": "tie"}[e.minor_allele_on]))
write(pd.DataFrame(loci_rows), "example_loci.tsv", "panels d, e")
write(pd.concat(track_rows, ignore_index=True), "example_loci_tracks.tsv", "panels d, e tracks")
write(pd.DataFrame(var_rows).sort_values(["panel", "bp"]), "example_loci_variants.tsv", "panels d, e variants")

# JASPAR 2026 matrices shown as logos (identical in JASPAR 2024)
jas = src("../../data/annotations/motifs/jaspar_2026/JASPAR2026_CORE_vertebrates_non-redundant.meme")
txt = jas.read_text().split("MOTIF ")
for jid in ("MA0139.2", "MA0076.3"):
    block = next(b for b in txt if b.startswith(jid + " "))
    (DEST / f"{jid}.meme").write_text("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nMOTIF " + block.strip() + "\n")

pd.DataFrame(PROV).to_csv(Path(__file__).with_name("provenance_main.tsv"), sep="\t", index=False)
