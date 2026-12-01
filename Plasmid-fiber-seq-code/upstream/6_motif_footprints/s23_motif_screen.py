#!/usr/bin/env python3
"""Full-library screen: does the driver variant create or disrupt a TF motif? Binned by the panel-b categories.

PRE-SPECIFIED 2026-10-12 (ANALYSIS_LOG.md, Step 3) before the screen was run. Env `general` + FIMO 5.5.9 (`meme` env).

Pair per locus (the two alleles that differ only by the driver variant)
  4-oligo loci: dbw vs dbo (primary); obw vs obo reported as a consistency check.
  2-oligo loci: the with-driver vs the without-driver allele (dbw vs obo at 1,998 loci; the haplotypes differ only at
  the driver, so the synthetic alleles collapsed onto the natural ones; checked here by alignment).
Scan (as s11_example_search.py): each allele's insert +/- 30 bp plasmid context, FIMO both strands p < 1e-3, 0-order
  background from the 6,000 inserts; HOCOMOCO (primary) and JASPAR CORE vertebrates (cross-check) from motif_db.py
  (v12 H12CORE + JASPAR 2024 until 2026-11-19; HOCOMOCO v14 H14CORE + JASPAR 2026 from then on).
Per pair x motif: best p of hits overlapping a base that differs between the two alleles, per allele (1e-3 if none);
  log10 fold = log10(p_without / p_with) (> 0 = gain on the with-driver allele); IC of the motif column at the variant.
Motif change (primary tier): better allele p <= 1e-4, >= 10-fold, IC >= 1 bit.
  Strict tier (s11 'strong'): p <= 1e-5, >= 100-fold, IC >= 1 bit.
Locus class: 'CTCF' (any CTCF or CTCFL model changed; split CTCF only / CTCF + other), 'other' (only non-CTCF
  models changed), 'none'. Direction of the locus' top change (largest |log10 fold|): gain / loss.
Tests (primary tier, HOCOMOCO, the 2,179 panel-b loci; >= 1 allele open vs both closed; two-sided Fisher, OR 95% CI):
  M1 share with any motif change; M2 share with a CTCF change; M3 among loci with a change, the CTCF share.
  Sensitivity (reported, not re-tested for claims): JASPAR; strict tier; paralog/look-alike loci removed;
  single-SNV drivers only; 4-oligo loci required to change in both backgrounds.
Descriptive: by case (both / one / neither open), by variant class, by HEK293T peak; for the >= 1 open bin, whether
  the top change's direction matches the sign of plasmid dFIRE (gain with dFIRE > 0, loss with < 0).
Outputs output/plasmid_background/motif_screen<motif_db.TAG>/{motif_pairs.tsv.gz, motif_locus.tsv, motif_by_bin.tsv,
  motif_screen_stats.json, inputs_md5.tsv, scan.fa, fimo_*.tsv.gz}
"""
from __future__ import annotations

import collections
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align
from scipy import stats
from scipy.stats.contingency import odds_ratio

import motif_db as mdb

ROOT = Path(__file__).resolve().parents[2]
OUT = mdb.MOTIF_SCREEN                      # v12 original: output/plasmid_background/motif_screen
MEME_BIN = Path("/mmfs1/home/bmallo/miniconda3/envs/meme/bin")
DBS = mdb.DBS                               # 2026-11-19: from motif_db.py (was archive/.../db/H12CORE.meme, JASPAR2024)
HEKX = Path("/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/NGN2/RNA-seq/delivery/results/"
            "BDF3LH-expression-matrix.tsv")
REFS = ROOT / "output/realign/refs"
PANEL_B = ROOT / "output/plasmid_background/panel_b_two_categories/panel_b_source.tsv"
FIGA = ROOT / "output/figA/stats/panel_b_loci.tsv"
HEK_READOUT = ROOT / "output/plasmid_background/hek293t/hek_locus_readout.tsv"
PAD, P_FLOOR = 30, 1e-3
TIERS = {"primary": (1e-4, 1.0, 1.0), "strict": (1e-5, 2.0, 1.0)}  # p max, min |log10 fold|, min IC
CTCF_GENES = {"CTCF", "CTCFL"}
CODE = {"driver_bg_with": "dbw", "driver_bg_without": "dbo", "outgroup_bg_with": "obw", "outgroup_bg_without": "obo"}
CARRIES = {"dbw": True, "obw": True, "dbo": False, "obo": False}

AL = Align.PairwiseAligner()
AL.mode = "global"
AL.match_score, AL.mismatch_score = 1, -1
AL.open_gap_score, AL.extend_gap_score = -2, -0.5


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(p: Path, keep=None) -> dict[str, str]:
    seq, name = {}, None
    for line in open(p):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seq[name] = [] if keep is None or name in keep else None
        elif seq[name] is not None:
            seq[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seq.items() if v is not None}


def diff_positions(a: str, b: str):
    """As s11: positions in a and b not identically aligned (+ bases flanking a pure gap); and the number of events."""
    aln = AL.align(a, b)[0]
    same_a, same_b = set(), set()
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0):
            if a[a0 + k] == b[b0 + k]:
                same_a.add(a0 + k)
                same_b.add(b0 + k)
    da, db = set(range(len(a))) - same_a, set(range(len(b))) - same_b
    prev = (0, 0)
    for (a0, a1), (b0, b1) in list(zip(*aln.aligned)) + [((len(a), len(a)), (len(b), len(b)))]:
        if a0 == prev[0] and b0 > prev[1]:
            da |= {max(a0 - 1, 0), min(a0, len(a) - 1)}
        if b0 == prev[1] and a0 > prev[0]:
            db |= {max(b0 - 1, 0), min(b0, len(b) - 1)}
        prev = (a1, b1)
    # variant class from the alignment columns
    ra, rb = aln[0], aln[1]          # gapped target / query strings (Biopython >= 1.80)
    assert len(ra) == len(rb)
    ev, n_mm, n_gap, inev = 0, 0, 0, False
    for x, y in zip(ra, rb):
        d = x != y
        if d and not inev:
            ev += 1
        inev = d
        n_mm += d and x != "-" and y != "-"
        n_gap += x == "-" or y == "-"
    cls = "SNV" if ev == 1 and n_mm == 1 and n_gap == 0 else ("indel" if ev == 1 and n_mm == 0 else "complex")
    return da, db, ev, cls


def read_meme(p: Path):
    mats, alt, cur, left = {}, {}, None, 0
    for line in open(p):
        t = line.split()
        if line.startswith("MOTIF"):
            cur = t[1]
            alt[cur] = t[2] if len(t) > 2 else ""
            mats[cur] = []
        elif line.startswith("letter-probability matrix"):
            left = int(line.split("w=")[1].split()[0])
        elif left:
            mats[cur].append([float(x) for x in t])
            left -= 1
    return {k: np.array(v) for k, v in mats.items()}, alt


def ic(m: np.ndarray) -> np.ndarray:
    q = np.clip(m, 1e-9, 1)
    return 2 + (q * np.log2(q)).sum(axis=1)


def fisher(a_yes, a_n, b_yes, b_n) -> dict:
    t = np.array([[a_yes, a_n - a_yes], [b_yes, b_n - b_yes]])
    o = odds_ratio(t)
    ci = o.confidence_interval(0.95)
    return {"ge1_open": [int(a_yes), int(a_n), round(a_yes / a_n, 4) if a_n else None],
            "both_closed": [int(b_yes), int(b_n), round(b_yes / b_n, 4) if b_n else None],
            "odds_ratio": round(float(o.statistic), 3), "or_ci95": [round(float(ci.low), 3), round(float(ci.high), 3)],
            "p": float(stats.fisher_exact(t).pvalue)}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    inputs = [REFS / "allele_index.tsv", REFS / "inserts.fa", REFS / "alleles.fa", *DBS.values(),
              mdb.HOCOMOCO_ANNOTATION, HEKX, PANEL_B, FIGA, HEK_READOUT]
    pd.DataFrame({"file": [str(p) for p in inputs], "md5": [md5(p) for p in inputs]}).to_csv(
        OUT / "inputs_md5.tsv", sep="\t", index=False)

    ix = pd.read_csv(REFS / "allele_index.tsv", sep="\t").assign(code=lambda t: t.role.map(CODE))
    assert len(ix) == 6000 and ix.code.notna().all()
    contigs = read_fasta(REFS / "alleles.fa", keep=set(ix.contig))
    inserts = read_fasta(REFS / "inserts.fa")
    seqs = {}
    for r in ix.itertuples():
        s = contigs[r.contig][r.insert_start - PAD: r.insert_end + PAD]
        assert s[PAD:len(s) - PAD] == inserts[r.contig], r.contig
        seqs[(r.peak_id, r.code)] = s

    # pairs
    pairs = []  # (locus, pair_name, with_code, without_code, primary)
    for p, g in ix.groupby("peak_id"):
        codes = set(g.code)
        if codes == {"dbw", "dbo", "obw", "obo"}:
            pairs += [(p, "dbw_dbo", "dbw", "dbo", True), (p, "obw_obo", "obw", "obo", False)]
        else:
            w = [c for c in codes if CARRIES[c]]
            wo = [c for c in codes if not CARRIES[c]]
            assert len(w) == 1 and len(wo) == 1, (p, codes)
            pairs.append((p, f"{w[0]}_{wo[0]}", w[0], wo[0], True))
    diffs, pinfo = {}, []
    for p, pn, w, wo, prim in pairs:
        da, db, ev, cls = diff_positions(seqs[(p, w)], seqs[(p, wo)])
        assert da or db, (p, pn)
        diffs[(p, pn, w)], diffs[(p, pn, wo)] = da, db
        pinfo.append({"locus": p, "pair": pn, "with": w, "without": wo, "primary": prim, "n_events": ev,
                      "variant_class": cls})
    pinfo = pd.DataFrame(pinfo)

    fasta = OUT / "scan.fa"
    names = {f"s{i}": k for i, k in enumerate(seqs)}
    with open(fasta, "w") as f:
        for i, k in names.items():
            f.write(f">{i}\n{seqs[k]}\n")
    bg_file = OUT / "bg0.txt"
    subprocess.run([MEME_BIN / "fasta-get-markov", "-m", "0", REFS / "inserts.fa", bg_file], check=True,
                   capture_output=True)

    mats, alts = {}, {}
    for path in DBS.values():
        m, a = read_meme(path)
        mats.update(m)
        alts.update(a)
    ics = {k: ic(v) for k, v in mats.items()}
    gene, family = {}, {}
    for j in mdb.annotation():
        ml = j.get("masterlist_info", {})
        gene[j["name"]] = (ml.get("species", {}).get("HUMAN", {}).get("gene_symbol") or j["name"].split(".")[0]).upper()
        family[j["name"]] = ml.get("tfclass_family") or ""
    for k, a in alts.items():
        gene.setdefault(k, "::".join(x.upper() for x in a.split("::")))
        family.setdefault(k, "")
    hek = pd.read_csv(HEKX, sep="\t")
    hek["cpm"] = hek[["BDF3LH_1_cpm", "BDF3LH_2_cpm", "BDF3LH_3_cpm"]].mean(axis=1)
    cpm = hek.groupby(hek.gene_name.str.upper()).cpm.max()

    def gene_cpm(gs: str) -> float:
        v = [cpm.get(x, np.nan) for x in gs.split("::")]
        return float(np.nanmin(v)) if not all(np.isnan(v)) else np.nan

    # FIMO + keep hits overlapping a differing base (per pair)
    allrows = []
    for dbn, path in DBS.items():
        raw = OUT / f"fimo_{dbn}.tsv.gz"
        if not raw.exists():
            with open(raw.with_suffix(""), "w") as f:
                subprocess.run([MEME_BIN / "fimo", "--text", "--thresh", str(P_FLOOR), "--bfile", bg_file, path,
                                fasta], check=True, stdout=f, stderr=subprocess.DEVNULL)
            subprocess.run(["gzip", "-f", raw.with_suffix("")], check=True)
        h = pd.read_csv(raw, sep="\t", usecols=["motif_id", "sequence_name", "start", "stop", "strand", "p-value"],
                        dtype={"sequence_name": str})
        print(f"[s23] {dbn}: {len(h):,} hits", flush=True)
        h["locus"], h["code"] = zip(*h.sequence_name.map(names))
        h["start0"] = h.start - 1
        h["w"] = h.stop - h.start + 1
        pair_of = collections.defaultdict(list)  # (locus, code) -> [pair names]
        for p, pn, w, wo, prim in pairs:
            pair_of[(p, w)].append(pn)
            pair_of[(p, wo)].append(pn)
        rows = []
        for (p, code), g in h.groupby(["locus", "code"], sort=False):
            for pn in pair_of.get((p, code), []):
                d = np.zeros(len(seqs[(p, code)]) + 1, dtype=np.int64)
                dd = sorted(diffs[(p, pn, code)])
                d[np.array(dd) + 1] = 1
                cs = np.cumsum(d)
                st, wd = g.start0.to_numpy(), g.w.to_numpy()
                ov = (cs[st + wd] - cs[st]) > 0
                if not ov.any():
                    continue
                gg = g[ov]
                icv = []
                for r in gg.itertuples():
                    cols = [i - r.start0 for i in dd if r.start0 <= i < r.start0 + r.w]
                    cols = [c if r.strand == "+" else r.w - 1 - c for c in cols]
                    icv.append(max(ics[r.motif_id][c] for c in cols))
                rows.append(gg[["motif_id", "p-value"]].assign(locus=p, code=code, pair=pn, ic=icv))
        hv = pd.concat(rows, ignore_index=True)
        best = hv.sort_values("p-value").groupby(["motif_id", "locus", "pair", "code"], as_index=False).first()
        best["role"] = np.where(best.code.map(CARRIES), "with", "without")
        wide = best.pivot_table(index=["motif_id", "locus", "pair"], columns="role", values=["p-value", "ic"],
                                aggfunc="first")
        wide.columns = [f"{a}_{b}" for a, b in wide.columns]
        wide = wide.reset_index()
        for c in ("p-value_with", "p-value_without"):
            if c not in wide:
                wide[c] = np.nan
            wide[c] = wide[c].fillna(P_FLOOR)
        wide["log10_fold"] = np.log10(wide["p-value_without"] / wide["p-value_with"])
        strong_w = wide["p-value_with"] <= wide["p-value_without"]
        wide["ic_at_variant"] = np.where(strong_w, wide.get("ic_with"), wide.get("ic_without"))
        wide["p_best"] = wide[["p-value_with", "p-value_without"]].min(axis=1)
        wide["db"] = dbn
        allrows.append(wide.rename(columns={"p-value_with": "p_with", "p-value_without": "p_without"})
                       .drop(columns=[c for c in ("ic_with", "ic_without") if c in wide]))
    mp = pd.concat(allrows, ignore_index=True)
    mp["gene"] = mp.motif_id.map(gene)
    mp["family"] = mp.motif_id.map(family)
    mp["hek_cpm"] = mp.gene.map(gene_cpm)
    mp["is_ctcf"] = mp.gene.isin(CTCF_GENES)
    for t, (pmax, lf, icmin) in TIERS.items():
        mp[f"change_{t}"] = (mp.p_best <= pmax) & (mp.log10_fold.abs() >= lf) & (mp.ic_at_variant >= icmin)
    mp.to_csv(OUT / "motif_pairs.tsv.gz", sep="\t", index=False, float_format="%.6g")

    # ---- per locus
    pb = pd.read_csv(PANEL_B, sep="\t").set_index("locus")
    fa = pd.read_csv(FIGA, sep="\t").set_index("locus")
    hk = pd.read_csv(HEK_READOUT, sep="\t").set_index("peak_id")
    loc = pinfo[pinfo.primary].set_index("locus")[["pair", "n_events", "variant_class"]]
    sec = pinfo[~pinfo.primary].set_index("locus")
    loc["n_events_obw_obo"] = sec.n_events.reindex(loc.index)

    def summarise(sub: pd.DataFrame, flag: str, key: str) -> pd.DataFrame:
        s = sub[sub[flag]]
        g = s.groupby("locus")
        top = s.loc[s.log10_fold.abs().groupby(s.locus).idxmax()].set_index("locus")
        ctcf = s[s.is_ctcf]
        ctop = ctcf.loc[ctcf.log10_fold.abs().groupby(ctcf.locus).idxmax()].set_index("locus") if len(ctcf) else ctcf
        o = pd.DataFrame(index=loc.index)
        o[f"{key}_n_motifs"] = g.size().reindex(loc.index).fillna(0).astype(int)
        o[f"{key}_ctcf"] = ctcf.groupby("locus").size().reindex(loc.index).fillna(0).gt(0)
        o[f"{key}_other"] = s[~s.is_ctcf].groupby("locus").size().reindex(loc.index).fillna(0).gt(0)
        o[f"{key}_class"] = np.select([o[f"{key}_ctcf"] & o[f"{key}_other"], o[f"{key}_ctcf"], o[f"{key}_other"]],
                                      ["CTCF+other", "CTCF only", "other only"], "none")
        o[f"{key}_top_motif"] = top.motif_id.reindex(loc.index)
        o[f"{key}_top_gene"] = top.gene.reindex(loc.index)
        o[f"{key}_top_family"] = top.family.reindex(loc.index)
        o[f"{key}_top_log10_fold"] = top.log10_fold.reindex(loc.index)
        o[f"{key}_top_dir"] = np.where(top.log10_fold.reindex(loc.index) > 0, "gain",
                                       np.where(top.log10_fold.reindex(loc.index) < 0, "loss", ""))
        o[f"{key}_top_hek_cpm"] = top.hek_cpm.reindex(loc.index)
        o[f"{key}_ctcf_dir"] = np.where(ctop.log10_fold.reindex(loc.index) > 0, "gain",
                                        np.where(ctop.log10_fold.reindex(loc.index) < 0, "loss", "")) \
            if len(ctcf) else ""
        return o

    prim_pairs = set(map(tuple, pinfo[pinfo.primary][["locus", "pair"]].to_numpy()))
    mp_key = list(zip(mp.locus, mp.pair))
    mprim = mp[[k in prim_pairs for k in mp_key]]
    msec = mp[[k not in prim_pairs for k in mp_key]]
    parts = [summarise(mprim[mprim.db == "HOCOMOCO"], "change_primary", "hoco"),
             summarise(mprim[mprim.db == "HOCOMOCO"], "change_strict", "hoco_strict"),
             summarise(mprim[mprim.db == "JASPAR"], "change_primary", "jaspar")]
    sc = msec[(msec.db == "HOCOMOCO") & msec.change_primary]
    loc = loc.join(parts)
    loc["hoco_ctcf_obw_obo"] = sc[sc.is_ctcf].groupby("locus").size().reindex(loc.index).fillna(0).gt(0)
    loc["hoco_any_obw_obo"] = sc.groupby("locus").size().reindex(loc.index).fillna(0).gt(0)
    loc = loc.join(pb[["bin", "plasmid_dfire", "hprc_dfire", "fisher_q", "significant"]].rename(
        columns={"bin": "case_L08", "fisher_q": "plasmid_fisher_q", "significant": "plasmid_significant"}))
    loc = loc.join(fa[["paralog_flag", "length_diff_flag", "n_oligos"]])
    loc = loc.join(hk[["in_hek_peak", "driver_state"]].rename(columns={"driver_state": "hek_driver_state"}))
    loc["bin"] = np.where(loc.case_L08.isna(), "", np.where(loc.case_L08 == "neither", "both_closed", "ge1_open"))
    loc.index.name = "locus"
    loc.to_csv(OUT / "motif_locus.tsv", sep="\t", float_format="%.4g")

    # ---- tests and tables (2,179 panel-b loci)
    b = loc[loc.bin != ""]
    assert len(b) == 2179 and (b.bin == "ge1_open").sum() == 718

    def tests(d: pd.DataFrame, key: str) -> dict:
        o, c = d[d.bin == "ge1_open"], d[d.bin == "both_closed"]
        anyo, anyc = o[f"{key}_class"] != "none", c[f"{key}_class"] != "none"
        return {"M1_any_change": fisher(anyo.sum(), len(o), anyc.sum(), len(c)),
                "M2_ctcf_change": fisher(o[f"{key}_ctcf"].sum(), len(o), c[f"{key}_ctcf"].sum(), len(c)),
                "M3_ctcf_among_changed": fisher(o[f"{key}_ctcf"][anyo].sum(), int(anyo.sum()),
                                                c[f"{key}_ctcf"][anyc].sum(), int(anyc.sum()))}

    res = {"primary": tests(b, "hoco"),
           "sens_jaspar": tests(b, "jaspar"),
           "sens_strict": tests(b, "hoco_strict"),
           "sens_no_paralog": tests(b[~b.paralog_flag.astype(bool)], "hoco"),
           "sens_snv_only": tests(b[b.variant_class == "SNV"], "hoco")}
    four = b[b.n_oligos == 4].copy()
    four["hoco_ctcf"] = four.hoco_ctcf & four.hoco_ctcf_obw_obo
    four["hoco_class"] = np.where(four.hoco_class.ne("none") & four.hoco_any_obw_obo, four.hoco_class, "none")
    four.loc[four.hoco_class.ne("none") & ~four.hoco_ctcf, "hoco_class"] = "other only"
    res["sens_4oligo_both_backgrounds"] = tests(four, "hoco")

    tab = []
    for name, col, order in [("bin", "bin", ["ge1_open", "both_closed"]),
                             ("case", "case_L08", ["both", "A_only", "B_only", "neither"])]:
        for k in order:
            d = b[b[col] == k]
            cnt = d.hoco_class.value_counts()
            tab.append({"grouping": name, "group": k, "n": len(d),
                        **{c: int(cnt.get(c, 0)) for c in ("CTCF only", "CTCF+other", "other only", "none")},
                        "ctcf_gain": int(((d.hoco_ctcf_dir == "gain")).sum()),
                        "ctcf_loss": int(((d.hoco_ctcf_dir == "loss")).sum())})
    for (bn, vc), d in b.groupby(["bin", "variant_class"]):
        cnt = d.hoco_class.value_counts()
        tab.append({"grouping": "bin_x_variant_class", "group": f"{bn}|{vc}", "n": len(d),
                    **{c: int(cnt.get(c, 0)) for c in ("CTCF only", "CTCF+other", "other only", "none")}})
    for (bn, pk), d in b[b.in_hek_peak.notna()].groupby(["bin", "in_hek_peak"]):
        cnt = d.hoco_class.value_counts()
        tab.append({"grouping": "bin_x_hek_peak", "group": f"{bn}|in_peak={pk}", "n": len(d),
                    **{c: int(cnt.get(c, 0)) for c in ("CTCF only", "CTCF+other", "other only", "none")}})
    pd.DataFrame(tab).to_csv(OUT / "motif_by_bin.tsv", sep="\t", index=False)

    o = b[(b.bin == "ge1_open") & (b.hoco_class != "none")]
    agree = ((o.hoco_top_dir == "gain") & (o.plasmid_dfire > 0)) | ((o.hoco_top_dir == "loss") & (o.plasmid_dfire < 0))
    oc = o[o.hoco_ctcf]
    agree_c = ((oc.hoco_ctcf_dir == "gain") & (oc.plasmid_dfire > 0)) | ((oc.hoco_ctcf_dir == "loss") & (oc.plasmid_dfire < 0))
    other_fam = b[(b.hoco_class == "other only")].groupby("bin").hoco_top_family.value_counts().groupby(level=0).head(8)
    summary = {
        "loci_screened": int(len(loc)), "pairs_scanned": int(len(pinfo)),
        "variant_class_all": loc.variant_class.value_counts().to_dict(),
        "two_oligo_pairs_with_more_than_one_event": int((pinfo.primary & (pinfo.pair != "dbw_dbo") &
                                                         (pinfo.n_events > 1)).sum()),
        "tests": res,
        "direction_agreement_ge1_open": {"top_change": [int(agree.sum()), int(len(o))],
                                         "ctcf_change": [int(agree_c.sum()), int(len(oc))]},
        "top_family_other_only": {f"{k[0]}|{k[1]}": int(v) for k, v in other_fam.items()},
        "hek_cpm_ge10_other_only_top": {bn: [int((d.hoco_top_hek_cpm >= 10).sum()), int(len(d))]
                                        for bn, d in b[b.hoco_class == "other only"].groupby("bin")},
    }
    json.dump(summary, open(OUT / "motif_screen_stats.json", "w"), indent=1, default=str)
    print(json.dumps(summary, indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
