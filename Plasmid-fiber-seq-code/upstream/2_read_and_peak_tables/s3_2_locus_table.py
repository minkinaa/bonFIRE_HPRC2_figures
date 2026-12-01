#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 3.2: per-allele and per-locus tables with full attrition accounting.

Implements the pre-specified processing (ANALYSIS_LOG Stage 2.2):
  a assigned reads; b structures full_intact/full_defect/partial_insert; c whole-read m6A/AT 0.02-0.3;
  d per allele: reads, FIRE+ (>= 1 FIRE element overlapping the insert by >= 1 bp), open share;
  e loci: both natural alleles >= 150 reads; f loci without a natural pair dropped; g paralog and
  length-different loci kept and flagged; h HPRC open share = clade source_act_mean, HPRC dFIRE = driver - outgroup.
Also writes the alternative readouts (sensitivity 7/8) and the variant-only contrasts (4-oligo loci).

Inputs  output/qc/m6a/plasmid.reads.tsv.gz, output/qc/plasmid_read_features.tsv.gz,
        output/realign/refs/allele_index.tsv, output/figA/stage1/1_3_locus_flags.tsv, plasmid_constructs_ge50bp.tsv
Outputs output/figA/stage3/{allele_table.tsv, locus_table.tsv, attrition.tsv}
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/figA/stage3"
LO, HI, MIN_READS = 0.02, 0.3, 150
KEEP_XS = ["full_intact", "full_defect", "partial_insert"]
D, O = "driver_bg_with", "outgroup_bg_without"
DBO, OBW = "driver_bg_without", "outgroup_bg_with"

ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").set_index("contig")
flags = pd.read_csv(ROOT / "output/figA/stage1/1_3_locus_flags.tsv", sep="\t", index_col=0)
tab = pd.read_csv(ROOT / "plasmid_constructs_ge50bp.tsv", sep="\t")

m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                 usecols=["read_name", "n_at", "n_m6a", "structure", "status", "allele"])
ft = pd.read_csv(ROOT / "output/qc/plasmid_read_features.tsv.gz", sep="\t",
                 usecols=["read_name", "el_fire", "el_fire_bp", "el_msp_bp"])
att = [("plasmid reads in the m6A table", len(m6))]
r = m6[m6.status == "assigned"]
att.append(("a. assigned", len(r)))
r = r[r.structure.isin(KEEP_XS)]
att.append(("b. structure full_intact / full_defect / partial_insert", len(r)))
r = r.merge(ft, on="read_name", how="left", validate="1:1")
assert r.el_fire.notna().all()
m6a = r.n_m6a / r.n_at
r = r[m6a.between(LO, HI)].copy()
att.append((f"c. whole-read m6A/AT {LO}-{HI}", len(r)))

L = r.allele.map(ix.insert_len)
r["fire_half"] = (r.el_fire_bp >= 0.5 * L).astype(int)      # sensitivity 7
r["msp_half"] = (r.el_msp_bp >= 0.5 * L).astype(int)        # sensitivity 8
g = r.groupby("allele")
al = pd.DataFrame({"reads": g.size(), "fire": g.el_fire.sum(), "fire_half": g.fire_half.sum(),
                   "msp_half": g.msp_half.sum()})
al["locus"] = al.index.map(ix.peak_id)
al["role"] = al.index.map(ix.role)
al["open_share"] = al.fire / al.reads
att.append(("d. alleles with >= 1 read", len(al)))
al.to_csv(OUT / "allele_table.tsv", sep="\t")

# ---------------------------------------------------------------- loci (natural alleles)
nat = al[al.role.isin([D, O])]
w = nat.pivot_table(index="locus", columns="role", values=["reads", "fire", "fire_half", "msp_half"])
loc = pd.DataFrame(index=w.index)
for k in ("reads", "fire", "fire_half", "msp_half"):
    loc[f"{k}_d"], loc[f"{k}_o"] = w[(k, D)], w[(k, O)]
att.append(("e. loci with reads on at least one natural allele", len(loc)))
loc = loc.dropna()
att.append(("f. loci with reads on both natural alleles", len(loc)))
loc = loc[(loc.reads_d >= MIN_READS) & (loc.reads_o >= MIN_READS)]
att.append((f"g. loci with >= {MIN_READS} reads on both natural alleles (PANEL B SET)", len(loc)))
loc["open_d"], loc["open_o"] = loc.fire_d / loc.reads_d, loc.fire_o / loc.reads_o
loc["plasmid_dfire"] = (loc.open_d - loc.open_o).round(12)   # 12 dp: mathematically equal values must tie in rho
loc["plasmid_dfire_s7"] = loc.fire_half_d / loc.reads_d - loc.fire_half_o / loc.reads_o
loc["plasmid_dfire_s8"] = loc.msp_half_d / loc.reads_d - loc.msp_half_o / loc.reads_o
for c in ("paralog_flag", "low_comparable", "n_oligos", "nat_len_diff"):
    loc[c] = flags[c].reindex(loc.index)
loc = loc.rename(columns={"low_comparable": "length_diff_flag"})

act = tab.pivot_table(index="peak_id", columns="role", values="source_act_mean")
nh = tab.pivot_table(index="peak_id", columns="role", values="source_n_haps")
loc["hprc_open_d"], loc["hprc_open_o"] = act[D].reindex(loc.index), act[O].reindex(loc.index)
loc["hprc_dfire"] = (loc.hprc_open_d - loc.hprc_open_o).round(12)   # 12 dp: source_act_mean has 4 dp, so this
# makes mathematically equal differences tie exactly and survive the CSV round-trip (they otherwise differ by 1e-17
# and change the Spearman tie structure)
loc["hprc_nhap_d"], loc["hprc_nhap_o"] = nh[D].reindex(loc.index), nh[O].reindex(loc.index)
assert loc.hprc_dfire.notna().all()
loc.to_csv(OUT / "locus_table.tsv", sep="\t")     # full precision: rounding here shifts tied ranks in rho

att += [("paralog-flagged loci in the panel b set", int(loc.paralog_flag.sum())),
        ("length-different loci in the panel b set", int(loc.length_diff_flag.sum())),
        ("4-oligo loci in the panel b set", int((loc.n_oligos == 4).sum())),
        ("loci with both HPRC clades >= 5 haplotypes", int(((loc.hprc_nhap_d >= 5) & (loc.hprc_nhap_o >= 5)).sum())),
        ("reads in the panel b set", int(loc.reads_d.sum() + loc.reads_o.sum())),
        ("median reads per allele (panel b set)", float(np.median(np.r_[loc.reads_d, loc.reads_o]))),
        ("min reads per allele (panel b set)", int(min(loc.reads_d.min(), loc.reads_o.min()))),
        ("plasmid open share, driver alleles (median)", round(loc.open_d.median(), 4)),
        ("plasmid open share, outgroup alleles (median)", round(loc.open_o.median(), 4)),
        ("plasmid dFIRE SD", round(loc.plasmid_dfire.std(), 4)),
        ("HPRC dFIRE SD", round(loc.hprc_dfire.std(), 4))]
pd.DataFrame(att, columns=["step", "value"]).to_csv(OUT / "attrition.tsv", sep="\t", index=False)
print(pd.DataFrame(att, columns=["step", "value"]).to_string(index=False))
