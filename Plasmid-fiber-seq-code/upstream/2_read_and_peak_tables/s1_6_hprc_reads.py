#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 1.6: brief look at the HPRC per-read tables (not a Figure A input unless a later
decision needs our own HPRC ΔFIRE; the x axis is source_act_mean from the design table, validated by Check 4a).

Input   output/qc/hprc/PS009{71..90}.locus_reads.tsv.gz (scripts/qc/window_features.py on hg38 production CRAMs)
Outputs output/figA/stage1/1_6_hprc_reads.tsv (per sample) and 1_6_hprc_reads_summary.tsv
"""
from __future__ import annotations

import glob
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/figA/stage1"
ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
lib = set(ix.peak_id)
rows, loci = [], set()
for fn in sorted(glob.glob(str(ROOT / "output/qc/hprc/PS009*.locus_reads.tsv.gz"))):
    d = pd.read_csv(fn, sep="\t", usecols=["read_name", "window_id", "hp", "el_fire"])
    loci |= set(d.window_id)
    rows.append(dict(sample=Path(fn).name.split(".")[0], rows=len(d), loci=d.window_id.nunique(),
                     dup_read_locus=int(d.duplicated(["read_name", "window_id"]).sum()),
                     hp_phased_share=round((d.hp != "UNK").mean(), 4), el_fire_rate=round(d.el_fire.mean(), 4)))
t = pd.DataFrame(rows)
t.to_csv(OUT / "1_6_hprc_reads.tsv", sep="\t", index=False)
s = [("samples", len(t)), ("rows (read x locus windows)", int(t.rows.sum())), ("loci with >= 1 read", len(loci)),
     ("library loci with >= 1 read", len(loci & lib)), ("windows not in library", len(loci - lib)),
     ("duplicate read x locus rows", int(t.dup_read_locus.sum())),
     ("phased (hp != UNK) share, min / max over samples", f"{t.hp_phased_share.min()} / {t.hp_phased_share.max()}")]
pd.DataFrame(s, columns=["quantity", "value"]).to_csv(OUT / "1_6_hprc_reads_summary.tsv", sep="\t", index=False)
print(t.to_string(index=False)); print(pd.DataFrame(s, columns=["quantity", "value"]).to_string(index=False))
