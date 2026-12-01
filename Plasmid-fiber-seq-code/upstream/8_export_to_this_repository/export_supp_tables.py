#!/usr/bin/env python3
"""Export the Supplementary Fig. X data tables for the public figure repository (bonFIRE_HPRC2_figures).

Writes supplementary_figure/data/*.tsv from the project tables that built the final figure (Writing/
plasmid_fiberseq_extended_data_2026-11-28_v2.svg), checks them against their sources, and records sources + md5 in
scripts/release/provenance_supp.tsv. Panels f-g also use main_figure/data (peaks.tsv, four_allele_peaks.tsv).
Usage: export_supp_tables.py <repo>/Plasmid-fiber-seq-code
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEST = Path(sys.argv[1]) / "supplementary_figure/data"
DEST.mkdir(parents=True, exist_ok=True)
PROV = []


def src(rel):
    p = ROOT / rel
    PROV.append(dict(figure="supp", source=rel, md5=hashlib.md5(p.read_bytes()).hexdigest()))
    return p


def write(df, name):
    df.to_csv(DEST / name, sep="\t", index=False, float_format="%.6g")
    PROV.append(dict(figure="supp", source=f"-> {name}", md5=""))
    print(f"{name}: {len(df)} rows, {(DEST / name).stat().st_size / 1e3:.0f} kB")


# ---------------------------------------------------------------- a: library optimisation (s139 Source Data)
x = pd.read_excel(src("output/plasmid_background/supp_a_library_prep/fig_panel_a_source_data.xlsx"), sheet_name=None)
y = x["a_sv40_yield"]
write(pd.DataFrame({"construct": y.construct,
                    "before_reads_minus_sv40": y.before_noSV40_reads, "before_reads_plus_sv40": y.before_SV40_reads,
                    "after_reads_minus_sv40": y.after_noSV40_reads, "after_reads_plus_sv40": y.after_SV40_reads}),
      "library_sv40_yield.tsv")
c = x["a_chromatinization"]
assert set(c.promoter_status) == {"SV40", "noSV40"}
write(pd.DataFrame({"sv40": c.promoter_status.map({"SV40": "plus", "noSV40": "minus"}),
                    "nucleosomes_per_read": c.nucleosome_count, "reads": c.reads}), "library_nucleosomes.tsv")
ps = x["a_plasmidsafe"].pivot_table(index=["digest", "library"], columns="source", values="reads").reset_index()
write(pd.DataFrame({"digest": ps.digest, "library": ps.library, "plasmid_reads": ps.Plasmid.astype(int),
                    "genomic_reads": ps.Genomic.astype(int)}).sort_values("digest", ascending=False),
      "library_plasmidsafe.tsv")

# ---------------------------------------------------------------- b-e: endogenous HEK293T (s25 natural-pair table)
t = pd.read_csv(src("output/plasmid_background/hek293t/hek_natural_pair.tsv"), sep="\t")
hek = pd.DataFrame({"peak": t.peak_id, "hek293t_genotype": t.nat_state,
                    "hek293t_reads_driver": t.hek_n_dbw, "hek293t_fire_reads_driver": t.hek_fire_dbw,
                    "hek293t_reads_nondriver": t.hek_n_obo, "hek293t_fire_reads_nondriver": t.hek_fire_obo})
assert len(hek) == 2501 and hek.peak.is_unique
write(hek.sort_values("peak"), "hek293t_loci.tsv")

# ---------------------------------------------------------------- h-i: motif change x TF footprint (s78 points, v14)
p = pd.read_csv(src("output/plasmid_background/motif_footprint_v14/figure/by_direction_source_points.tsv"), sep="\t")
assert len(p) == 439
CODE = {"dbw": "driver_plus", "dbo": "driver_minus", "obo": "nondriver_minus"}
a, b = zip(*p.pair.str.split("_"))
write(pd.DataFrame({
    "peak": p.locus, "motif_group": p.row.map({"a": "CTCF", "b": "non-CTCF"}), "motif_id": p.motif_id, "tf": p.gene,
    "motif_change": p.motif_dir.map({"gain": "gained", "loss": "lost"}),
    "allele_with_variant": [CODE[v] for v in a], "allele_without_variant": [CODE[v] for v in b],
    "reads_with_variant": p.n_with, "footprint_reads_with_variant": p.TF_with,
    "reads_without_variant": p.n_without, "footprint_reads_without_variant": p.TF_without}),
    "motif_footprint_peaks.tsv")          # row order kept: the strip-plot jitter is drawn in this order (seed 1)

pd.DataFrame(PROV).to_csv(Path(__file__).with_name("provenance_supp.tsv"), sep="\t", index=False)
