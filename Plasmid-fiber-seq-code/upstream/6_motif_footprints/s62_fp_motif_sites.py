#!/usr/bin/env python3
"""Motif x footprint analysis, step 3: the driver-altered motif site of each informative peak, in contig coordinates.

EXPLORATORY (user 2026-11-10: straight to the analysis, pub-analysis Stages 1-4 skipped; rules fixed here before any
footprint number was computed).
Peaks: all 2,179 analysed peaks (panel_b_source.tsv; extended from the 718 informative peaks 2026-11-10), with
group = 'sig' (informative and natural-pair dbw vs obo Fisher BH q < 0.05; 476) / 'inf_ns' (informative, not
significant; 242) / 'not_inf' (both observed alleles not accessible vs the backbone; 1,461).
Pair: the s23 primary pair, i.e. the two alleles that differ only by the driver variant (2-allele peaks: dbw vs obo;
4-allele peaks: dbw vs dbo). The footprint contrast uses the same pair.
Motif change: s23 motif_pairs.tsv.gz, per database (HOCOMOCO primary, JASPAR cross-check; release from motif_db.py) and tier (primary:
better p <= 1e-4, >= 10-fold, IC >= 1 bit at the variant; strict: <= 1e-5, >= 100-fold).
Site: the peak's top change (largest |log10 fold|) = gain if the with-driver allele matches better, else loss.
Its best FIMO hit overlapping a driver-differing base on the better-matching allele (as s23) is the site; it is carried
to the other allele through the s23 global alignment (aligned bases inside the hit). Variant bases inside the hit are
kept for the 'covers the variant' sensitivity. Mixed = the peak's changed motifs include both gains and losses.
Output output/plasmid_background/motif_footprint<motif_db.TAG>/motif_sites.tsv (one row per peak x db x tier with a change)
--ctcf-priority (added 2026-11-11, user approved; POST HOC, after the s77 review): peaks where any CTCF / CTCFL model
  changes take their strongest CTCF / CTCFL change as the site (the s23 'CTCF' locus class); all other peaks as above.
  -> motif_sites_ctcf.tsv, with site_rule and overall_top_motif / overall_top_log10_fold (the default rule's choice).
Usage: s62_fp_motif_sites.py [--ctcf-priority]
Env: general (Biopython).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/plasmid_background"))
from s23_motif_screen import AL, CODE, PAD, diff_positions, read_fasta  # noqa: E402
import motif_db as mdb  # noqa: E402

MS = mdb.MOTIF_SCREEN                 # v12 original: output/plasmid_background/motif_screen
OUT = mdb.MOTIF_FOOTPRINT             # v12 original: output/plasmid_background/motif_footprint


def map_interval(a: str, b: str, lo: int, hi: int):
    """Positions of b aligned (any base) to a[lo:hi], half-open, and whether the hit lay wholly in a gap of b
    (then the interval is the flanking aligned bases of b, as s23 does for pure gaps)."""
    aln = AL.align(a, b)[0]
    pairs = [(a0 + k, b0 + k) for (a0, a1), (b0, b1) in zip(*aln.aligned) for k in range(a1 - a0)]
    hit = [y for x, y in pairs if lo <= x < hi]
    if hit:
        return (min(hit), max(hit) + 1), False
    left = max((y for x, y in pairs if x < lo), default=0)
    right = min((y for x, y in pairs if x >= hi), default=len(b) - 1)
    return (left, right + 1), True


def main() -> int:
    ctcf_priority = "--ctcf-priority" in sys.argv[1:]
    mdb.ensure_dirs()
    pb = pd.read_csv(ROOT / "output/plasmid_background/panel_b_two_categories/panel_b_source.tsv", sep="\t")
    inf = pb.set_index("locus")
    inf["group"] = np.select([inf.in_scatter & inf.significant, inf.in_scatter], ["sig", "inf_ns"], "not_inf")
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").assign(code=lambda t: t.role.map(CODE))
    ix = ix[ix.peak_id.isin(inf.index)]
    contigs = read_fasta(ROOT / "output/realign/refs/alleles.fa", keep=set(ix.contig))
    full = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").assign(code=lambda t: t.role.map(CODE))
    sname = {(r.peak_id, r.code): f"s{i}" for i, r in enumerate(full.itertuples())}   # s23 scan.fa order
    info = {(r.peak_id, r.code): r for r in ix.itertuples()}
    seq = {k: contigs[r.contig][r.insert_start - PAD: r.insert_end + PAD] for k, r in info.items()}

    mp = pd.read_csv(MS / "motif_pairs.tsv.gz", sep="\t", low_memory=False)
    loc = pd.read_csv(MS / "motif_locus.tsv", sep="\t", usecols=["locus", "pair"]).set_index("locus")
    mp = mp[mp.locus.isin(inf.index)]
    mp = mp[mp.pair == mp.locus.map(loc.pair)]          # primary (driver-only) pair
    fimo = {}
    rows = []
    for db in ("HOCOMOCO", "JASPAR"):
        h = pd.read_csv(MS / f"fimo_{db}.tsv.gz", sep="\t", dtype={"sequence_name": str},
                        usecols=["motif_id", "sequence_name", "start", "stop", "strand", "p-value"])
        fimo[db] = h.set_index(["sequence_name", "motif_id"]).sort_index()
        for tier in ("primary", "strict"):
            ch = mp[(mp.db == db) & mp[f"change_{tier}"]]
            for locus, g in ch.groupby("locus"):
                overall = g.loc[g.log10_fold.abs().idxmax()]
                use_ctcf = ctcf_priority and bool(g.is_ctcf.any())
                top = g[g.is_ctcf].loc[g[g.is_ctcf].log10_fold.abs().idxmax()] if use_ctcf else overall
                w, wo = top.pair.split("_")
                gain = top.log10_fold > 0
                better, other = (w, wo) if gain else (wo, w)
                da, dbb, _, cls = diff_positions(seq[(locus, better)], seq[(locus, other)])
                hits = fimo[db].loc[(sname[(locus, better)], top.motif_id)].reset_index()
                hits["s0"] = hits.start - 1
                ov = hits[[any(s <= d < e for d in da) for s, e in zip(hits.s0, hits.stop)]]
                assert len(ov), (locus, top.motif_id)
                best = ov.sort_values("p-value").iloc[0]
                lo, hi = int(best.s0), int(best.stop)
                mapped, in_gap = map_interval(seq[(locus, better)], seq[(locus, other)], lo, hi)
                var_b = sorted(d for d in da if lo <= d < hi)
                var_o = sorted(d for d in dbb if mapped[0] - 1 <= d <= mapped[1]) or [mapped[0]]
                site = {}
                for code, (s, e), vs in [(better, (lo, hi), var_b), (other, mapped, var_o)]:
                    off = info[(locus, code)].insert_start - PAD
                    site[code] = (info[(locus, code)].contig, off + s, off + e, off + min(vs), off + max(vs) + 1)
                dirs = np.sign(g.log10_fold)
                rows.append({"locus": locus, "db": db, "tier": tier, "pair": top.pair, "with": w, "without": wo,
                             "n_changed_motifs": len(g), "mixed": bool((dirs > 0).any() and (dirs < 0).any()),
                             "motif_id": top.motif_id, "gene": top.gene, "family": top.family, "is_ctcf": top.is_ctcf,
                             "hek_cpm": top.hek_cpm, "log10_fold": top.log10_fold, "p_with": top.p_with,
                             "p_without": top.p_without, "motif_dir": "gain" if gain else "loss",
                             "site_in_gap_of_other": in_gap, "hit_strand": best.strand, "hit_p": best["p-value"], "variant_class": cls,
                             **{f"{k}_{x}": v for x, code in (("with", w), ("without", wo))
                                for k, v in zip(("contig", "site_start", "site_end", "var_start", "var_end"),
                                                site[code])},
                             "fire_significant": bool(inf.at[locus, "significant"]),
                             "fisher_q": inf.at[locus, "fisher_q"], "plasmid_dfire": inf.at[locus, "plasmid_dfire"],
                             "bin": inf.at[locus, "bin"], "group": inf.at[locus, "group"],
                             **({"site_rule": "strongest CTCF change" if use_ctcf else "strongest change",
                                 "overall_top_motif": overall.motif_id, "overall_top_log10_fold": overall.log10_fold}
                                if ctcf_priority else {})})
    out = pd.DataFrame(rows)
    out.to_csv(OUT / ("motif_sites_ctcf.tsv" if ctcf_priority else "motif_sites.tsv"), sep="\t", index=False)
    for (db, tier), g in out.groupby(["db", "tier"]):
        print(f"{db} {tier}: peaks with a change by group {g.group.value_counts().to_dict()} "
              f"(of {inf.group.value_counts().to_dict()}); gain {int((g.motif_dir == 'gain').sum())} loss "
              f"{int((g.motif_dir == 'loss').sum())}; mixed {int(g.mixed.sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
