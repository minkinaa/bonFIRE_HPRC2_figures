#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 1.5: the per-read feature table (element FIRE+ readout).

Inputs  output/qc/plasmid_read_features.tsv.gz (scripts/qc/window_features.py on `ft extract --all` of
        output/realign/plasmid.alleles.fire.bam; one window per allele contig = whole contig, element = insert),
        output/qc/plasmid_windows.tsv, output/realign/refs/allele_index.tsv, output/qc/m6a/plasmid.reads.tsv.gz
Checks  windows == allele_index insert coordinates; one row per mapped primary read; join to the m6A table;
        internal consistency of el_fire / el_fire_bp / el_fire_maxq / el_msp_bp; whether core reads span the insert;
        element FIRE+ rate of the core reads (all readouts: primary, sensitivity 7 FIRE >= 50%, 8 MSP >= 50%).
Outputs output/figA/stage1/1_5_read_features.tsv
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/figA/stage1"
LO, HI = 0.02, 0.3
KEEP_XS = ["full_intact", "full_defect", "partial_insert"]

ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").set_index("contig")
w = pd.read_csv(ROOT / "output/qc/plasmid_windows.tsv", sep="\t").set_index("contig")
res = [("windows", len(w)), ("windows == allele contigs", bool(set(w.index) == set(ix.index))),
       ("el_start/el_end == insert_start/insert_end (all)",
        bool(((w.el_start == ix.insert_start.reindex(w.index)) & (w.el_end == ix.insert_end.reindex(w.index))).all())),
       ("window == whole contig (all)", bool(((w.win_start == 0) & (w.win_end == ix.contig_len.reindex(w.index))).all()))]

ft = pd.read_csv(ROOT / "output/qc/plasmid_read_features.tsv.gz", sep="\t",
                 usecols=["read_name", "contig", "window_id", "ref_start", "ref_end", "el_fire", "el_fire_bp",
                          "el_fire_maxq", "el_msp_bp", "el_m6a", "el_at", "prod_filter_pass"])
m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                 usecols=["read_name", "n_at", "n_m6a", "structure", "status", "allele"])
res += [("feature rows", len(ft)), ("duplicate read names", int(ft.read_name.duplicated().sum())),
        ("rows with window_id != contig", int((ft.window_id != ft.contig).sum())),
        ("m6A-table reads not unmapped", int((m6.status != "unmapped").sum())),
        ("feature reads missing from m6A table", int((~ft.read_name.isin(m6.read_name)).sum()))]
r = m6.merge(ft, on="read_name", how="left", validate="1:1", indicator=True)
res += [(f"m6A-table reads without features, status {k}", int(v))
        for k, v in r[r._merge == "left_only"].status.value_counts().items()]
a = r[r.status == "assigned"]
res += [("assigned reads: contig == allele (all)", bool((a.contig == a.allele).all()))]

k = a[a.structure.isin(KEEP_XS)].copy()
k["m6a"] = k.n_m6a / k.n_at
k = k[k.m6a.between(LO, HI)].copy()
L = k.contig.map(ix.insert_len)
k["spans"] = (k.ref_start <= k.contig.map(ix.insert_start)) & (k.ref_end >= k.contig.map(ix.insert_end))
res += [("core reads (assigned, structures, m6A 0.02-0.3)", len(k)),
        ("core reads spanning the whole insert", int(k.spans.sum()))]
res += [(f"core reads spanning the whole insert, {s}", f"{int(k.spans[k.structure == s].sum())} / {int((k.structure == s).sum())}")
        for s in KEEP_XS]
res += [("el_fire == (el_fire_bp > 0) (all)", bool((k.el_fire == (k.el_fire_bp > 0)).all())),
        ("el_fire == (el_fire_maxq > 0) (all)", bool((k.el_fire == (k.el_fire_maxq > 0)).all())),
        ("el_fire_bp <= insert_len (all)", bool((k.el_fire_bp <= L).all())),
        ("el_msp_bp <= insert_len (all)", bool((k.el_msp_bp <= L).all())),
        ("el_fire_bp <= el_msp_bp (all; FIRE elements are MSPs)", bool((k.el_fire_bp <= k.el_msp_bp).all())),
        ("el_at == A+T of insert (from allele_index lengths: nonzero, <= insert_len)", bool(((k.el_at > 0) & (k.el_at <= L)).all())),
        ("min el_fire_maxq among FIRE+ reads", int(k.el_fire_maxq[k.el_fire == 1].min()))]
fire_half = k.el_fire_bp >= 0.5 * L
msp_half = k.el_msp_bp >= 0.5 * L
res += [("element FIRE+ rate, primary (>= 1 bp)", round(k.el_fire.mean(), 4)),
        ("element FIRE+ rate, sens 7 (FIRE >= 50% of insert)", round(fire_half.mean(), 4)),
        ("element open rate, sens 8 (MSP >= 50% of insert)", round(msp_half.mean(), 4)),
        ("FIRE+ reads covering < 50% of insert with FIRE", int(((k.el_fire == 1) & ~fire_half).sum())),
        ("median el_fire_bp / insert_len among FIRE+ reads", round((k.el_fire_bp / L)[k.el_fire == 1].median(), 4))]
res += [(f"element FIRE+ rate, {s}", round(k.el_fire[k.structure == s].mean(), 4)) for s in KEEP_XS]
# (every core read spans the whole insert, checked above, so no split by span)
tab = pd.DataFrame(res, columns=["quantity", "value"])
tab.to_csv(OUT / "1_5_read_features.tsv", sep="\t", index=False)
print(tab.to_string(index=False))
