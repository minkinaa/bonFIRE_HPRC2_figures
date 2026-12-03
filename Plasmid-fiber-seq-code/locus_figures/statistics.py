"""Statistics of the XL9 and LTR13 locus figures, recomputed from the tables in data/.

XL9 single molecules. Plasmid reads spanning both motif cores (CTCF core 3690-3705, NFI core 3720-3740, contig
coordinates) are classified from their FiberHMM footprints and accessible patches (MSPs):
  - one 61-90 bp footprint over both cores = a merged footprint: both sites bound;
  - a 20-60 bp footprint is assigned to the one core it overlaps more; that site is bound;
  - excluded: any other footprint > 60 bp over either core (nucleosome-sized: the site is unavailable), or a site with
    neither a footprint nor an MSP over its core (state unknown);
  - otherwise a site with an MSP over its core and no footprint is unbound.
Co-binding: 2 x 2 table of CTCF bound x NFI bound among the remaining (open) molecules of each allele; conditional
maximum-likelihood odds ratio with exact 95% CI and two-sided Fisher exact P. The figure shows the natural G haplotype
(both motifs intact); the other alleles are given for reference.
LTR13: reads behind the genomic track; FIRE and TF-footprint percentages averaged over the CTCF motif.
Outputs output/locus_figures/statistics.tsv, xl9_molecule_calls.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plotstyle import OUTPUT, Stats  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
S = Stats("locus_figures")
cores = pd.read_csv(DATA / "xl9_motif_cores.tsv", sep="\t").set_index("site")
CTCF, NFI = tuple(cores.loc["CTCF"]), tuple(cores.loc["NFI"])
ovl = lambda a, b, site: max(0, min(b, site[1]) - max(a, site[0]))


def classify(fps, msps):
    """-> (ctcf_bound, nfi_bound, merged, excluded reason or '')."""
    pair = [f for f in fps if 61 <= f[2] <= 90 and ovl(f[0], f[1], CTCF) and ovl(f[0], f[1], NFI)]
    if any(f[2] > 60 and f not in pair and (ovl(f[0], f[1], CTCF) or ovl(f[0], f[1], NFI)) for f in fps):
        return False, False, bool(pair), "nucleosome-sized"
    tf = [f for f in fps if 20 <= f[2] <= 60 and (ovl(f[0], f[1], CTCF) or ovl(f[0], f[1], NFI))]
    c = any(ovl(a, b, CTCF) > ovl(a, b, NFI) for a, b, _ in tf)
    n = any(ovl(a, b, NFI) >= ovl(a, b, CTCF) for a, b, _ in tf)
    if pair:
        c = n = True
    for site, bound in ((CTCF, c), (NFI, n)):
        if not bound and not any(ovl(a, b, site) for a, b, _ in msps):
            return False, False, bool(pair), "state unknown"
    return c, n, bool(pair), ""


def fmt_p(p):
    return f"P = {p:.1f}" if p >= 0.095 else f"P = {p:.2f}" if p >= 0.01 else f"P = {p:.0e}"


# ---------------------------------------------------------------- XL9 single molecules
mol = pd.read_csv(DATA / "xl9_molecules.tsv", sep="\t")
feat = pd.read_csv(DATA / "xl9_molecule_features.tsv", sep="\t")
alleles = pd.read_csv(DATA / "xl9_alleles.tsv", sep="\t").set_index("allele")
by = {k: g for k, g in feat.groupby(["allele", "read"])}
rows = []
for m in mol.itertuples():
    g = by.get((m.allele, m.read), feat.iloc[:0])
    fps = list(g[g.feature == "footprint"][["start", "end", "length"]].itertuples(index=False, name=None))
    msps = list(g[g.feature == "msp"][["start", "end", "length"]].itertuples(index=False, name=None))
    c, n, pair, why = classify(fps, msps)
    core = sorted(a for a, b, L in fps if L >= 20 and (ovl(a, b, CTCF) or ovl(a, b, NFI)))
    rows.append(dict(allele=m.allele, read=m.read, ctcf_bound=c, nfi_bound=n, merged_footprint=pair, excluded=why,
                     state="" if why else "both" if c and n else "ctcf" if c else "nfi" if n else "neither",
                     sort_merged=not pair, sort_core_start=core[0] if core else 10 ** 6, sort_read_start=m.read_start))
calls = pd.DataFrame(rows)
S.add("xl9", "molecules spanning both motif cores", len(calls))
for a in alleles.index:
    d = calls[(calls.allele == a) & (calls.excluded == "")]
    lab = f"{alleles.at[a, 'haplotype']} haplotype, rs9271562 {alleles.at[a, 'rs9271562']}"
    S.add("xl9", f"{lab}: open molecules", f"n = {len(d)}", n=int((calls.allele == a).sum()))
    t = np.array([[int((d.ctcf_bound & d.nfi_bound).sum()), int((d.ctcf_bound & ~d.nfi_bound).sum())],
                  [int((~d.ctcf_bound & d.nfi_bound).sum()), int((~d.ctcf_bound & ~d.nfi_bound).sum())]])
    for key, v in zip(("Both bound", "CTCF only", "NFI only", "Neither"), t.ravel()):
        S.add("xl9", f"{lab}: {key}", f"{key} {v}")
    res = odds_ratio(t, kind="conditional")
    ci = res.confidence_interval(0.95)
    p = stats.fisher_exact(t)[1]
    shown = a == "nondriver_minus"
    S.add("xl9", f"{lab}: co-binding odds ratio" + ("" if shown else " (not shown)"), f"OR {res.statistic:.1f}",
          value=res.statistic, n=len(d), test="conditional MLE odds ratio, 2 x 2 CTCF bound x NFI bound")
    S.add("xl9", f"{lab}: 95% CI" + ("" if shown else " (not shown)"), f"95% CI {ci.low:.1f}–{ci.high:.1f}",
          test="exact")
    S.add("xl9", f"{lab}: P" + ("" if shown else " (not shown)"), fmt_p(p), value=p, test="two-sided Fisher exact")

# ---------------------------------------------------------------- LTR13
loc = pd.read_csv(DATA / "ltr13_locus.tsv", sep="\t").iloc[0]
lt = pd.read_csv(DATA / "ltr13_tracks.tsv", sep="\t")
S.add("ltr13", "genomic reads (allele identical to the plasmid insert)", int(loc.genomic_reads),
      test=str(loc.genomic_samples))
S.add("ltr13", "plasmid reads over the LTR13 (median per base)", int(lt.plasmid_reads.median()))
mot = lt[(lt.ltr13_bp_from_5prime >= loc.motif_start_bp_from_5prime) &
         (lt.ltr13_bp_from_5prime < loc.motif_end_bp_from_5prime)]
for src in ("genomic", "plasmid"):
    S.add("ltr13", f"{src}: reads with FIRE over the CTCF motif (mean %)", f"{mot[f'{src}_fire_pct'].mean():.0f}%")
    S.add("ltr13", f"{src}: reads with a TF footprint over the CTCF motif (mean %)",
          f"{mot[f'{src}_footprint_pct'].mean():.0f}%")
S.write()
calls.to_csv(OUTPUT / "locus_figures/xl9_molecule_calls.tsv", sep="\t", index=False)
