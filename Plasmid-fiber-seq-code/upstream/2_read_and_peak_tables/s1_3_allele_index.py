#!/usr/bin/env python3
"""Figure A (reanalysis) Stage 1.3: the allele index and the paralog / look-alike flag.

Inputs  output/realign/refs/allele_index.tsv (one row per allele contig), output/realign/refs/neighbours.tsv
        (alleles of OTHER loci whose inserts align to this one over >= 40 bp; minimap2 -x sr all-vs-all),
        plasmid_constructs_ge50bp.tsv (HPRC ΔFIRE, to compare flagged vs unflagged loci)
Paralog flag (as pre-specified, filter_checks.py): locus in the former blocklist OR any of its alleles has
        >= 1 other-locus neighbour.
Outputs output/figA/stage1/1_3_allele_index.tsv (quoted numbers), output/figA/stage1/1_3_locus_flags.tsv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REFS, OUT = ROOT / "output/realign/refs", ROOT / "output/figA/stage1"
D, O = "driver_bg_with", "outgroup_bg_without"

ix = pd.read_csv(REFS / "allele_index.tsv", sep="\t")
nb = pd.read_csv(REFS / "neighbours.tsv", sep="\t", keep_default_na=False)
t = pd.read_csv(ROOT / "plasmid_constructs_ge50bp.tsv", sep="\t")
res = [("alleles (contigs)", len(ix)), ("unique contig names", ix.contig.nunique()),
       ("identical-design groups (n_oligos > 1)", int((ix.n_oligos > 1).sum())), ("loci", ix.peak_id.nunique())]
res += [(f"alleles role {k}", int(v)) for k, v in ix.role.value_counts().items()]
res += [("insert_start values", ",".join(map(str, sorted(ix.insert_start.unique())))),
        ("insert_end == insert_start + insert_len (all)", bool((ix.insert_end == ix.insert_start + ix.insert_len).all())),
        ("contig_len == 4774 + insert_len (all)", bool((ix.contig_len == 4774 + ix.insert_len).all())),
        ("insert_len min / median / max", f"{ix.insert_len.min()} / {ix.insert_len.median():.0f} / {ix.insert_len.max()}")]
# insert length agrees with the HPRC table's re_len for the natural alleles
m = ix.merge(t[["peak_id", "role", "re_len"]], on=["peak_id", "role"], how="left")
nat_m = m[m.role.isin([D, O])]
res += [("natural alleles: insert_len == re_len", f"{int((nat_m.insert_len == nat_m.re_len).sum())} / {len(nat_m)}")]

# ---------------------------------------------------------------- flags per locus
assert list(nb.contig) == list(ix.contig)
ix["n_nb"] = nb.n_neighbours.values
ix["nb_loci"] = nb.neighbours.map(lambda s: set(ix.set_index("contig").peak_id.reindex(s.split(",")).tolist()) if s else set())
g = ix.groupby("peak_id")
f = pd.DataFrame({"n_oligos": g.size(), "blocklisted": g.blocklisted.any(), "low_comparable": g.low_comparable.any(),
                  "lookalike": g.n_nb.max() > 0,
                  "n_other_loci": g.nb_loci.agg(lambda s: len(set().union(*s)))})
f["has_natural_pair"] = g.role.agg(lambda r: {D, O} <= set(r))
f["paralog_flag"] = f.blocklisted | f.lookalike
f["chrom"] = f.index.str.split("_").str[0]
nat = f[f.has_natural_pair]
res += [("loci blocklisted", int(f.blocklisted.sum())), ("loci look-alike (>= 1 neighbour)", int(f.lookalike.sum())),
        ("loci blocklisted AND look-alike", int((f.blocklisted & f.lookalike).sum())),
        ("loci paralog_flag (library)", int(f.paralog_flag.sum())),
        ("loci paralog_flag among 2,497 natural-pair loci", int(nat.paralog_flag.sum())),
        ("loci low_comparable (library)", int(f.low_comparable.sum())),
        ("loci low_comparable among natural-pair loci", int(nat.low_comparable.sum())),
        ("low_comparable AND paralog_flag", int((f.low_comparable & f.paralog_flag).sum())),
        ("paralog_flag loci on chr19", int(f.paralog_flag[f.chrom == "chr19"].sum())),
        ("look-alike loci: other loci matched, median / max", f"{f.n_other_loci[f.lookalike].median():.0f} / {f.n_other_loci.max()}")]
res += [(f"paralog_flag loci by chrom: {k}", int(v)) for k, v in f[f.paralog_flag].chrom.value_counts().head(5).items()]
# does the flag track the HPRC effect?
act = t[t.peak_id.isin(nat.index)].pivot(index="peak_id", columns="role", values="source_act_mean")
dfire = (act[D] - act[O]).reindex(nat.index)
for lab, msk in [("flagged", nat.paralog_flag), ("unflagged", ~nat.paralog_flag)]:
    res += [(f"median |HPRC dFIRE|, {lab}", round(dfire[msk].abs().median(), 4)),
            (f"median HPRC open share (mean of clades), {lab}", round(((act[D] + act[O]) / 2).reindex(nat.index)[msk].median(), 4))]
# low_comparable (former superset-frame flag): natural alleles differ in insert length?
w = ix[ix.role.isin([D, O])].pivot(index="peak_id", columns="role", values="insert_len").dropna()
f["nat_len_diff"] = (w[D] - w[O]).reindex(f.index)
ld = f.nat_len_diff.abs()
res += [("|natural insert length difference| median, low_comparable loci", float(ld[f.low_comparable].median())),
        ("|natural insert length difference| min / max, low_comparable loci", f"{ld[f.low_comparable].min():.0f} / {ld[f.low_comparable].max():.0f}"),
        ("|natural insert length difference| max, other natural-pair loci", float(ld[~f.low_comparable].max())),
        ("natural-pair loci with |length difference| >= 20 bp", int((ld >= 20).sum())),
        ("... of which low_comparable", int(((ld >= 20) & f.low_comparable).sum())),
        ("natural-pair loci with identical insert length", int((ld == 0).sum()))]
f.to_csv(OUT / "1_3_locus_flags.tsv", sep="\t")
pd.DataFrame(res, columns=["quantity", "value"]).to_csv(OUT / "1_3_allele_index.tsv", sep="\t", index=False)
print(pd.DataFrame(res, columns=["quantity", "value"]).to_string(index=False))
