#!/usr/bin/env python3
"""Supplementary figure, step 4: endogenous HEK293T comparison restricted to the two NATURAL alleles.

Revision requested by the user 2026-10-12, PRE-SPECIFIED in ANALYSIS_LOG.md (Step 4) before it was run.
Only HEK293T fibers that match the driver haplotype with the driver variant (dbw) or the outgroup haplotype without
it (obo) are used. Fibers closest to a synthetic allele (dbo, obw), ambiguous fibers and novel fibers are excluded.

Fibers (from s19 hek_fibers.tsv.gz): MAPQ >= 20, call == 'assigned', best_role in {dbw, obo}.
Genotype per locus (s19 thresholds, natural-allele fibers only, no m6A filter as in s19):
  n = n_dbw + n_obo; n < 10 -> undetermined; minor/n <= 0.05 -> dbw_only / obo_only;
  minor/n >= 0.15 and minor >= 3 -> both; else unclear. Loci without a dbw or obo allele in the library -> no_natural_pair.
  Flag synthetic_like: >= 15% of assigned fibers closest to dbo/obw.
Readout (natural fibers that also pass whole-read m6A/AT 0.02-0.30): FIRE+ = >= 1 ft 0.13 FIRE element overlapping
  the hg38 core by >= 1 bp. Per-fiber FIRE and m6A come from output/figB/hek/hek_readout.tsv.gz, which s20 showed is
  identical per fiber to its own ft13 re-extraction (172,545 / 172,545); asserted again here against s20's locus counts.
Allelic ('both' loci, >= 10 passing fibers per allele): hek_dfire = FIRE+ share dbw - obo (= plasmid dFIRE orientation,
  dbw - obo); two-sided Fisher exact; BH over every tested locus.
T2 (revised): in each panel-b bin, Spearman hek_dfire vs plasmid_dfire, 95% CI from 10,000 locus bootstraps (seed 1);
  sign agreement among loci significant in both (q < 0.05). Sensitivity: exact-match fibers only (best_d == 0).
Outputs (output/plasmid_background/hek293t/): hek_natural_pair.tsv, hek_natural_pair_stats.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
H = ROOT / "output/plasmid_background/hek293t"
OLD_READOUT = ROOT / "output/figB/hek/hek_readout.tsv.gz"
PANEL_B = ROOT / "output/plasmid_background/panel_b_two_categories/panel_b_source.tsv"
M6A_RANGE = (0.02, 0.30)
MIN_INFORMATIVE, HOM_MAX_MINOR, HET_MIN_MINOR, HET_MIN_N = 10, 0.05, 0.15, 3
SYNTH_FLAG = 0.15
MIN_ALLELE_FIBERS, Q_SIG, N_BOOT, SEED = 10, 0.05, 10_000, 1


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


def state(n_dbw: int, n_obo: int) -> str:
    n = n_dbw + n_obo
    if n < MIN_INFORMATIVE:
        return "undetermined"
    minor = min(n_dbw, n_obo)
    if minor / n <= HOM_MAX_MINOR:
        return "dbw_only" if n_dbw > n_obo else "obo_only"
    if minor / n >= HET_MIN_MINOR and minor >= HET_MIN_N:
        return "both"
    return "unclear"


def spearman_boot(x, y) -> dict:
    r = stats.spearmanr(x, y)
    rng = np.random.default_rng(SEED)
    bs = np.array([stats.spearmanr(x[k], y[k]).statistic for k in (rng.integers(0, len(x), len(x)) for _ in range(N_BOOT))])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return {"n": int(len(x)), "rho": round(float(r.statistic), 3), "ci95": [round(float(lo), 3), round(float(hi), 3)],
            "p": float(r.pvalue)}


def analyse(fib: pd.DataFrame, geno: pd.DataFrame, pb: pd.DataFrame, s20: pd.DataFrame, tag: str):
    nat = fib[(fib.call == "assigned") & fib.best_role.isin(["dbw", "obo"])]
    cnt = nat.groupby(["peak_id", "best_role"]).size().unstack(fill_value=0).reindex(columns=["dbw", "obo"], fill_value=0)
    ass = fib[fib.call == "assigned"].groupby("peak_id").size()
    syn = fib[(fib.call == "assigned") & fib.best_role.isin(["dbo", "obw"])].groupby("peak_id").size()
    t = pd.DataFrame(index=geno.index)
    t["n_members"] = geno.n_members
    t["placed"] = geno.driver_state.ne("not_placed_hg38")
    t["nat_n_dbw"] = cnt.dbw.reindex(t.index).fillna(0).astype(int)
    t["nat_n_obo"] = cnt.obo.reindex(t.index).fillna(0).astype(int)
    t["n_assigned"] = ass.reindex(t.index).fillna(0).astype(int)
    t["n_synthetic_like"] = syn.reindex(t.index).fillna(0).astype(int)
    t["n_excluded_ambiguous_novel"] = (fib[fib.call != "assigned"].groupby("peak_id").size()
                                       .reindex(t.index).fillna(0).astype(int))
    t["synthetic_like"] = (t.n_assigned > 0) & (t.n_synthetic_like / t.n_assigned.where(t.n_assigned > 0) >= SYNTH_FLAG)
    t["nat_state"] = [state(a, b) if pl else "not_placed_hg38" for a, b, pl in zip(t.nat_n_dbw, t.nat_n_obo, t.placed)]
    # readout on natural fibers passing the m6A window
    r = nat[nat.pass_m6a]
    fr = r.groupby(["peak_id", "best_role"]).fire.agg(["size", "sum"]).unstack("best_role")
    for role in ("dbw", "obo"):
        t[f"hek_n_{role}"] = fr[("size", role)].reindex(t.index).fillna(0).astype(int) if ("size", role) in fr else 0
        t[f"hek_fire_{role}"] = fr[("sum", role)].reindex(t.index).fillna(0).astype(int) if ("sum", role) in fr else 0
    t["hek_share_dbw"] = t.hek_fire_dbw / t.hek_n_dbw.where(t.hek_n_dbw > 0)
    t["hek_share_obo"] = t.hek_fire_obo / t.hek_n_obo.where(t.hek_n_obo > 0)
    tested = t.nat_state.eq("both") & (t.hek_n_dbw >= MIN_ALLELE_FIBERS) & (t.hek_n_obo >= MIN_ALLELE_FIBERS)
    t["hek_tested"] = tested
    t["hek_dfire"] = np.where(tested, t.hek_share_dbw - t.hek_share_obo, np.nan)
    pv = {p: stats.fisher_exact([[x.hek_fire_dbw, x.hek_n_dbw - x.hek_fire_dbw],
                                 [x.hek_fire_obo, x.hek_n_obo - x.hek_fire_obo]]).pvalue for p, x in t[tested].iterrows()}
    t["hek_fisher_p"] = pd.Series(pv)
    t["hek_fisher_q"] = pd.Series(dict(zip(pv, bh(list(pv.values())))))
    t = t.join(pb[["bin", "plasmid_open_d", "plasmid_open_o", "plasmid_dfire", "fisher_q", "hprc_dfire"]]
               .rename(columns={"bin": "case_L08", "fisher_q": "plasmid_fisher_q"}))
    t["bin"] = np.where(t.case_L08.isna(), "", np.where(t.case_L08 == "neither", "both_closed", "ge1_open"))
    out = {"fibers_natural": int(len(nat)), "fibers_natural_m6a": int(len(r)),
           "fibers_synthetic_like_excluded": int(((fib.call == "assigned") & fib.best_role.isin(["dbo", "obw"])).sum()),
           "fibers_ambiguous_novel_excluded": int((fib.call != "assigned").sum()),
           "state_all": t.nat_state.value_counts().to_dict(),
           "state_by_bin": {b: t[t.bin == b].nat_state.value_counts().to_dict() for b in ("ge1_open", "both_closed")},
           "synthetic_like_loci_by_bin": {b: int(t[t.bin == b].synthetic_like.sum()) for b in ("ge1_open", "both_closed")},
           "tested": int(tested.sum()), "T2": {}}
    for b in ("ge1_open", "both_closed"):
        s = t[(t.bin == b) & t.hek_tested]
        res = spearman_boot(s.hek_dfire.to_numpy(), s.plasmid_dfire.to_numpy())
        both = s[(s.hek_fisher_q < Q_SIG) & (s.plasmid_fisher_q < Q_SIG)]
        res.update(n_both_state=int(((t.bin == b) & t.nat_state.eq("both")).sum()),
                   n_hek_sig=int((s.hek_fisher_q < Q_SIG).sum()), n_plasmid_sig=int((s.plasmid_fisher_q < Q_SIG).sum()),
                   n_both_sig=int(len(both)),
                   n_both_sig_same_sign=int((np.sign(both.hek_dfire) == np.sign(both.plasmid_dfire)).sum()))
        out["T2"][b] = res
    if tag == "primary":   # the readout must reproduce s20's per-locus totals for the same fibers
        allfib = fib[fib.pass_m6a].groupby("peak_id").fire.agg(["size", "sum"])
        chk = allfib.join(s20[["hek_n", "hek_fire_n"]], how="inner")
        out["readout_matches_s20_loci"] = [int(((chk["size"] == chk.hek_n) & (chk["sum"] == chk.hek_fire_n)).sum()),
                                           int(len(chk))]
    return t, out


def main() -> int:
    geno = pd.read_csv(H / "hek_genotype.tsv", sep="\t").set_index("peak_id")
    s20 = pd.read_csv(H / "hek_locus_readout.tsv", sep="\t").set_index("peak_id")
    pb = pd.read_csv(PANEL_B, sep="\t").set_index("locus")
    fib = pd.read_csv(H / "hek_fibers.tsv.gz", sep="\t")
    fib = fib[fib.pass_mapq == 1]
    ro = pd.read_csv(OLD_READOUT, sep="\t", usecols=["qname", "peak_id", "total_AT_bp", "total_m6a_bp", "fire_core_max"])
    ro = ro.rename(columns={"qname": "fiber"}).drop_duplicates(["fiber", "peak_id"])
    fib = fib.merge(ro, on=["fiber", "peak_id"], how="left", validate="1:1")
    assert fib.fire_core_max.notna().all(), "fibers missing from the readout table"
    m6a = fib.total_m6a_bp / fib.total_AT_bp.where(fib.total_AT_bp > 0)
    fib["pass_m6a"] = m6a.between(*M6A_RANGE)
    fib["fire"] = fib.fire_core_max > 0
    t, out = analyse(fib, geno, pb, s20, "primary")
    assert out["readout_matches_s20_loci"][0] == out["readout_matches_s20_loci"][1], out["readout_matches_s20_loci"]
    _, exact = analyse(fib[(fib.call != "assigned") | (fib.best_d == 0)], geno, pb, s20, "exact")
    out["sensitivity_exact_match_only"] = {k: exact[k] for k in ("fibers_natural", "state_by_bin", "tested", "T2")}
    out["params"] = {"M6A_RANGE": M6A_RANGE, "MIN_INFORMATIVE": MIN_INFORMATIVE, "HOM_MAX_MINOR": HOM_MAX_MINOR,
                     "HET_MIN_MINOR": HET_MIN_MINOR, "HET_MIN_N": HET_MIN_N, "MIN_ALLELE_FIBERS": MIN_ALLELE_FIBERS,
                     "SYNTH_FLAG": SYNTH_FLAG, "N_BOOT": N_BOOT, "SEED": SEED}
    t.index.name = "peak_id"
    t.to_csv(H / "hek_natural_pair.tsv", sep="\t", float_format="%.5g")
    json.dump(out, open(H / "hek_natural_pair_stats.json", "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
