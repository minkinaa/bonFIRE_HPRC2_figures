#!/usr/bin/env python3
"""Plasmid background: call each natural allele accessible / not on the plasmid, vs two backbone references.

Alleles: the 4,358 natural alleles (driver_bg_with, outgroup_bg_without) of the 2,179 Figure A panel b loci.
Test (per allele, per reference): exact one-sided McNemar on the reads spanning both windows; b = FIRE+ on the
insert only, c = FIRE+ on the reference only; p = P(Binomial(b + c, 0.5) >= b). BH across the 4,358 alleles per
reference; accessible = q < 0.05. References: length-matched windows centred on tile L08 (luciferase) and L16 (ori).
Positive control: SV40 enhancer tile L14 vs the L08 / L16 tiles on the same 4,358 plasmids, same test and BH.
HPRC accessible allele (A) = the allele with the higher HPRC FIRE+ (hprc_open_d vs hprc_open_o); B = the other.
Bar-plot outcome (user rule, 2026-10-06/07):
  A acc, B not -> A yes, B yes | A not, B acc -> A no, B no | both acc -> A yes, B no | neither -> A no, B no
Inputs  output/plasmid_background/paired_counts.tsv (s4_paired_counts.py), output/realign/refs/allele_index.tsv,
        output/figA/stats/panel_b_loci.tsv
Outputs output/plasmid_background/allele_calls.tsv, call_summary.tsv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/plasmid_background"
Q = 0.05


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1); return out


def kappa(x, y):
    x, y = np.asarray(x, bool), np.asarray(y, bool)
    po = (x == y).mean(); pe = x.mean() * y.mean() + (1 - x.mean()) * (1 - y.mean())
    return (po - pe) / (1 - pe)


loc = pd.read_csv(ROOT / "output/figA/stats/panel_b_loci.tsv", sep="\t")
ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
nat = ix[ix.role.isin(["driver_bg_with", "outgroup_bg_without"]) & ix.peak_id.isin(loc.locus)].copy()
nat["allele"] = np.where(nat.role == "driver_bg_with", "driver", "outgroup")
assert len(nat) == 2 * len(loc) == nat[["peak_id", "allele"]].drop_duplicates().shape[0]
pc = pd.read_csv(OUT / "paired_counts.tsv", sep="\t")
pc = pc[pc.contig.isin(nat.contig)]

t = nat[["contig", "peak_id", "allele", "insert_len"]].rename(columns={"peak_id": "locus"}).set_index("contig")
summ = []
for pair, tag in [("insert_vs_L08m", "L08"), ("insert_vs_L16m", "L16"), ("L14_vs_L08", "sv40_L08"), ("L14_vs_L16", "sv40_L16")]:
    d = pc[pc.pair == pair].set_index("contig").reindex(t.index).fillna(0)
    p = [stats.binomtest(int(b), int(b + c), 0.5, alternative="greater").pvalue if b + c > 0 else 1.0
         for b, c in zip(d.b, d.c)]
    t[f"n_{tag}"] = d.n.astype(int)
    t[f"test_rate_{tag}"] = ((d.both + d.b) / d.n).round(4)
    t[f"ref_rate_{tag}"] = ((d.both + d.c) / d.n).round(4)
    t[f"b_{tag}"], t[f"c_{tag}"] = d.b.astype(int), d.c.astype(int)
    t[f"p_{tag}"] = p
    t[f"q_{tag}"] = bh(p)
    t[f"acc_{tag}"] = t[f"q_{tag}"] < Q
    summ += [(f"{tag}: alleles tested", len(t)), (f"{tag}: median reads per test", int(d.n.median())),
             (f"{tag}: called accessible (q < {Q})", f"{int(t[f'acc_{tag}'].sum())} ({t[f'acc_{tag}'].mean():.1%})"),
             (f"{tag}: median test - reference FIRE+ (pp)", round(100 * ((d.b - d.c) / d.n).median(), 2))]

summ += [("L08 vs L16: same call", f"{(t.acc_L08 == t.acc_L16).mean():.1%}"),
         ("L08 vs L16: Cohen's kappa", round(kappa(t.acc_L08, t.acc_L16), 3)),
         ("L08 vs L16: accessible by both / L08 only / L16 only / neither",
          " / ".join(str(int(v)) for v in [(t.acc_L08 & t.acc_L16).sum(), (t.acc_L08 & ~t.acc_L16).sum(),
                                            (~t.acc_L08 & t.acc_L16).sum(), (~t.acc_L08 & ~t.acc_L16).sum()]))]

# HPRC A / B and the bar-plot outcome
hp = loc.set_index("locus")
t["hprc_open"] = [hp.at[l, "hprc_open_d" if a == "driver" else "hprc_open_o"] for l, a in zip(t.locus, t.allele)]
a_is_driver = (hp.hprc_open_d > hp.hprc_open_o)
t["hprc_state"] = np.where((t.allele == "driver") == t.locus.map(a_is_driver), "A_accessible", "B_inaccessible")
for ref in ("L08", "L16"):
    acc = t[f"acc_{ref}"]
    A = acc[t.hprc_state == "A_accessible"].rename(index=t.locus).rename("A")
    B = acc[t.hprc_state == "B_inaccessible"].rename(index=t.locus).rename("B")
    lk = pd.concat([A, B], axis=1)
    case = np.select([lk.A & ~lk.B, ~lk.A & lk.B, lk.A & lk.B], ["A_only", "B_only", "both"], "neither")
    lk["case"] = case
    out_A = lk.A                         # A: yes iff accessible on the plasmid
    out_B = lk.A & ~lk.B                 # B: yes only when A accessible and B not
    t[f"case_{ref}"] = t.locus.map(lk.case)
    t[f"yes_{ref}"] = np.where(t.hprc_state == "A_accessible", t.locus.map(out_A), t.locus.map(out_B))
    vc = lk.case.value_counts()
    summ += [(f"{ref}: loci by case (A only / B only / both / neither)",
              " / ".join(str(int(vc.get(k, 0))) for k in ["A_only", "B_only", "both", "neither"])),
             (f"{ref}: bar plot yes / no (alleles)", f"{int(t[f'yes_{ref}'].sum())} / {int((~t[f'yes_{ref}']).sum())} "
              f"({t[f'yes_{ref}'].mean():.1%} yes)")]
t.reset_index().to_csv(OUT / "allele_calls.tsv", sep="\t", index=False)
s = pd.DataFrame(summ, columns=["quantity", "value"])
s.to_csv(OUT / "call_summary.tsv", sep="\t", index=False)
print(s.to_string(index=False))
