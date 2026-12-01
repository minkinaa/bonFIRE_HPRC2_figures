#!/usr/bin/env python3
"""Main-figure d / e style locus panels for supplementary panel b haplotype-effect peaks (user 2026-11-24: "make the
same figures as shown in panels d and e of the main figure for these outliers" = the 25 haplotype-effect peaks with no
footprinted background motif, s116). Review figures, not paste-in panels.

Layout and drawing = s112 xl9_v1 (the master's d / e geometry and colours): haplotype tree + MSA + % FIRE from the
user's web-tool PDF (drivers.zip, read by s53.read_tool); Genomic frame (Driver + = reads carrying the exact dbw insert,
Non-driver - = exact obo insert; s57 --m6a-window); Plasmid frame (dbw, dbo, obw, obo; s13 profiles, Figure A core
filter); FIRE red, TF footprint (20-60 bp) blue, plasmid backbone L08 FIRE dashed grey; bp axis from the driver variant.
Added for review: a title line (peak, haplotype dFIRE B1 / B2, rank among the 48 haplotype-effect peaks).
General loci (XL9 was a pure-SNV locus): every track is drawn in dbw insert coordinates; other alleles are carried over
by the s23 global alignment of the inserts (bases inserted relative to dbw are not drawn); genomic hg38 positions are
mapped by aligning the hg38 element (oriented to the plasmid) to the dbw insert, flanks extended linearly.
Dotted variant lines (revised 2026-11-24): each difference between the dbw and obo inserts is drawn in the tracks that
carry the allele fewer of the tool's haplotypes carry (s118.place_events; for SNVs = the master's "differs from the MSA
consensus"), coloured by that allele's base (grey = the bases are absent); events the MSA cannot place, and loci without
a readable tool PDF, are drawn in all four tracks. Linked-block drivers (several variants swapped together): an arrow
over every driver column of the MSA and a second title line listing them. The event table goes into the source TSV.
Motif boxes (grey bands + wedges as d / e): left = the driver variant's strongest motif change (s23, HOCOMOCO v14,
primary tier, primary pair dbw vs dbo), rows Driver + / Driver -; right = the strongest background-variant motif change
of s115 (HOCOMOCO v14, changed in both haplotype pairs), rows Driver + / Non-driver +; for the 23 peaks with a
footprinted background motif (s116) it is that site instead (CTCF / CTCFL motif in the site preferred). A box is left out when there is no
such change. Logos are the HOCOMOCO matrices that made the call (d / e show JASPAR logos).
Inputs made here when missing: s13 profiles (examples/haplotype_outliers/<peak>/), s57 profiles
(examples/genomic_exact_haplotype_m6a/profiles_<peak>.tsv), the tool PDF (examples/haplotype_outliers/driver_pdfs/).
Outputs output/locus_views/haplotype_outliers/<rank>_<peak>.{svg,png}, <...>_source.tsv, all_panels.pdf (the 25),
        all_48_panels.pdf (--all: every haplotype-effect peak, rank order 1-48; user 2026-11-25)
Usage: s117_outlier_locus_panels.py [peak ...]       (general env + PyMuPDF; default: the 25 peaks)
       s117_outlier_locus_panels.py --all            (all 48 haplotype-effect peaks, rank order)
"""
from __future__ import annotations

import os
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import motif_db as mdb  # noqa: E402
import s112_locus_panels_master_style as P  # noqa: E402
from s16_panels_cd import matrix  # noqa: E402
from s23_motif_screen import AL, CODE, PAD, diff_positions, read_fasta  # noqa: E402

PY = sys.executable
HM = mdb.PB / f"haplotype_motif{mdb.TAG}"
EX = mdb.PB / "examples"
GEN = EX / "genomic_exact_haplotype_m6a"
OUT = ROOT / "output/locus_views/haplotype_outliers"
PDFS = EX / "haplotype_outliers/driver_pdfs"
HG38 = "/mmfs1/gscratch/stergachislab/assemblies/simple-names/hg38.fa"
CODES = ("dbw", "dbo", "obw", "obo")


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def ensure_inputs(peak: str) -> None:
    env = dict(os.environ, OMP_NUM_THREADS="1")
    prof = EX / f"haplotype_outliers/{peak}/plasmid_full_profiles.tsv.gz"
    log = mdb.PB / "logs/s117"
    log.mkdir(parents=True, exist_ok=True)
    if not prof.exists():
        # s13 writes the profiles (with its read-count asserts) before drawing its own map PNG; the map asserts the
        # alleles differ by <= 5 bp in length, which some loci here do not, so only the profiles are required
        with open(log / f"s13_{peak}.log", "w") as f:
            subprocess.run([PY, str(HERE / "s13_example_plasmid_maps.py"), peak, f"haplotype_outliers/{peak}"],
                           check=False, stdout=f, stderr=subprocess.STDOUT, env=env)
        assert prof.exists(), f"s13 failed before writing the profiles: {log / f's13_{peak}.log'}"
        for t in prof.parent.glob("tmp_full_*"):
            t.unlink()
    if not (GEN / f"profiles_{peak}.tsv").exists():
        with open(log / f"s57_{peak}.log", "w") as f:
            subprocess.run([PY, str(HERE / "s57_exact_haplotype_genomic.py"), "--m6a-window", peak, peak],
                           check=True, stdout=f, stderr=subprocess.STDOUT, env=env)
    PDFS.mkdir(parents=True, exist_ok=True)
    if not (PDFS / f"{peak}.pdf").exists():
        with zipfile.ZipFile(ROOT / "drivers.zip") as z:
            (PDFS / f"{peak}.pdf").write_bytes(z.read(f"drivers/{peak}.pdf"))


def amap(a: str, b: str) -> np.ndarray:
    """Index in b aligned to each base of a (-1 = gap in b)."""
    aln = AL.align(a, b)[0]
    m = np.full(len(a), -1)
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        m[a0:a1] = np.arange(b0, b1)
    return m


class Locus(P.Locus):
    pass


def left_block_n(F, L) -> None:
    """s112.left_block for any number of haplotype rows: the block keeps the master's height (78 rows), so the row
    pitch is 78 / n of the master's; identical to s112 at n = 78."""
    t = L.tool
    n = len(t["names"])
    pitch, rowh = P.PITCH * 78 / n, P.ROWH * 78 / n
    mx = lambda x: P.MSA_X0 + (x - P.T_MSA[0]) * (P.MSA_X1 - P.MSA_X0) / (P.T_MSA[1] - P.T_MSA[0])  # noqa: E731
    tx = lambda x: P.TREE_X0 + (x - t["root"]) * (P.TREE_X1 - P.TREE_X0) / (t["deep"] - t["root"])  # noqa: E731
    yc0, yc1 = t["yc"][0], t["yc"][-1]
    my = lambda y: P.ROW0 + rowh / 2 + (y - yc0) * (n - 1) * pitch / (yc1 - yc0)  # noqa: E731
    ry = lambda k: P.ROW0 + k * pitch  # noqa: E731
    seg = [f'<line x1="{tx(x1):.3f}" y1="{my(y1):.3f}" x2="{tx(x2):.3f}" y2="{my(y2):.3f}" '
           + ('stroke="#d62728" stroke-width="0.6"/>' if drv else 'stroke="#000000" stroke-width="0.3"/>')
           for x1, y1, x2, y2, drv in sorted(t["seg"], key=lambda s: s[4])]
    F.add("tree", "".join(seg))
    lead, rows, heat, ticks = [], [], [], []
    for k in range(n):
        car = k in t["carriers"]
        y = ry(k) + rowh / 2
        lead.append(f'<line x1="{tx(t["tips"][k]):.3f}" y1="{y:.3f}" x2="{P.LEAD_X1}" y2="{y:.3f}" '
                    f'stroke="{"#d62728" if car else "#9e9e9e"}" stroke-width="0.2"/>')
        rows.append(f'<rect x="{P.MSA_X0}" y="{ry(k):.3f}" width="{P.MSA_X1 - P.MSA_X0}" height="{rowh:.4f}" '
                    f'fill="#ededed"/>')
        heat.append(f'<rect x="{P.HEAT_X0}" y="{300.7 + k * pitch:.4f}" width="{P.HEAT_X1 - P.HEAT_X0}" '
                    f'height="{pitch:.4f}" fill="{t["heat"][k]}"/>')
    cw = t["col_w"] * (P.MSA_X1 - P.MSA_X0) / (P.T_MSA[1] - P.T_MSA[0])
    for k, p, x, b in t["var"]:
        ticks.append(f'<rect x="{mx(x) - cw / 2:.3f}" y="{ry(k):.3f}" width="{cw:.4f}" height="{rowh:.4f}" '
                     f'fill="{P.BASE_C[b]}"/>')
    F.add("leaders", "".join(lead))
    F.add("msa-rows", "".join(rows))
    F.add("msa-variants", "".join(ticks))
    F.add("heatmap", "".join(heat) + f'<rect x="{P.HEAT_X0}" y="300.7" width="{P.HEAT_X1 - P.HEAT_X0}" '
          f'height="{n * pitch:.3f}" fill="none" stroke="{P.INK}" stroke-width="0.4"/>')
    dx = mx(t["drv_x"])
    cols = [e["msa_col"] for e in getattr(L, "events", []) if e["kind"] == "driver" and e["msa_col"] is not None]
    xs = sorted({mx(t["drv_x"] + (c - round(t["drv_pos"])) * t["col_w"]) for c in set(cols)}) or [dx]
    arrows = "".join(f'<line x1="{x:.3f}" y1="294.2" x2="{x:.3f}" y2="298.1" stroke="{P.INK}" stroke-width="0.6"/>'
                     f'<path d="M{x - 1:.3f} 297.9 L{x:.3f} 300.1 L{x + 1:.3f} 297.9 Z" fill="{P.INK}"/>' for x in xs)
    lab = "Driver variant" if len(xs) == 1 else f"Driver variants ({len(xs)}, linked)"
    lx = min(max(dx, P.MSA_X0 + 14), P.MSA_X1 - 14)
    F.add("driver-arrow-top", arrows + P.text(lx, 292.7, lab, 5.5, "middle"))
    hc = (P.HEAT_X0 + P.HEAT_X1) / 2
    F.add("fire-column-label", P.text(hc, 290.99, "%", 5.5, "middle") + P.text(hc, 295.48, "FIRE", 5.5, "middle"))
    cb = "".join(f'<rect x="{267.4 + 0.96 * i:.2f}" y="359.6" width="0.96" height="1.8" fill="{h}"/>'
                 for i, h in enumerate(P.REDS))
    F.add("fire-scale", cb + f'<rect x="267.4" y="359.6" width="9.6" height="1.8" fill="none" stroke="{P.INK}" '
          f'stroke-width="0.3"/>' + P.text(266.4, 361.4, "0", 5, "end") + P.text(278.0, 361.4, "100", 5))


def load(peak: str, pk: pd.Series, rank: int) -> Locus:
    L = Locus()
    L.key = L.peak = peak
    L.rank, L.B1, L.B2 = rank, float(pk.B1), float(pk.B2)
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").assign(code=lambda t: t.role.map(CODE))
    al = ix[ix.peak_id == peak].set_index("code")
    assert set(al.index) == set(CODES)
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as fa:
        L.ins = {c: fa.fetch(al.loc[c, "contig"]).upper()[al.loc[c, "insert_start"]:al.loc[c, "insert_end"]] for c in CODES}
        full = fa.fetch(al.loc["dbw", "contig"]).upper()
    i0, i1 = int(al.loc["dbw", "insert_start"]), int(al.loc["dbw", "insert_end"])
    L.flank = {k: full[i0 + k] if k < 0 else full[i1 + k - (i1 - i0)] for k in list(range(-PAD, 0)) +
               list(range(i1 - i0, i1 - i0 + PAD))}                        # insert index -> plasmid flank base
    L.ins0c = {c: int(al.loc[c, "insert_start"]) for c in CODES}
    L.ins0, L.n = L.ins0c["dbw"], len(L.ins["dbw"])
    L.contig = {c: al.loc[c, "contig"] for c in CODES}
    L.m = {c: amap(L.ins["dbw"], L.ins[c]) for c in CODES}            # dbw insert index -> allele insert index
    da, _, _, L.drv_class = diff_positions(L.ins["dbw"], L.ins["dbo"])
    L.drv = sorted(da)
    L.snv = L.drv[0]
    L.bgdiff = sorted(diff_positions(L.ins["dbw"], L.ins["obw"])[0])
    # plasmid profiles -> dbw contig coordinates
    pf = pd.read_csv(EX / f"haplotype_outliers/{peak}/plasmid_full_profiles.tsv.gz", sep="\t")
    L.plasmid, L.bb = {}, {}
    for c, g in pf.groupby("allele"):
        g = g.sort_values("pos1").reset_index(drop=True)
        fire, tf = g.fire_share.to_numpy(), g.tf_share.to_numpy()
        L.bb[c] = float(np.nanmean(fire[2081:2273]))              # backbone tile L08 (s112: pos1 2082-2273)
        n_c, i0 = len(L.ins[c]), L.ins0c[c]
        pos0 = np.arange(i0 - 400, i0 + L.n + 400)              # dbw contig positions (0-based) to fill
        src = np.full(len(pos0), -1)
        for k, p0 in enumerate(pos0):
            if p0 < L.ins0:
                src[k] = p0 - L.ins0 + i0
            elif p0 >= L.ins0 + L.n:
                src[k] = p0 - (L.ins0 + L.n) + i0 + n_c
            else:
                j = L.m[c][p0 - L.ins0]
                src[k] = i0 + j if j >= 0 else -1
        ok = (src >= 0) & (src < len(fire))
        f_, t_ = np.full(len(pos0), np.nan), np.full(len(pos0), np.nan)
        f_[ok], t_[ok] = fire[src[ok]], tf[src[ok]]
        L.plasmid[c] = pd.DataFrame({"fire_share": f_, "tf_share": t_}, index=pd.Index(pos0 + 1, name="pos1"))
    # genomic profiles -> dbw contig coordinates
    w = pd.read_csv(ROOT / "output/qc/hprc/windows_hg38.tsv", sep="\t").set_index("window_id").loc[peak]
    chrom, el0, el1 = w.contig, int(w.el_start), int(w.el_end)
    with pysam.FastaFile(HG38) as f:
        ref = f.fetch(chrom, el0, el1).upper()
    strand = 1 if AL.score(ref, L.ins["obo"]) >= AL.score(rc(ref), L.ins["obo"]) else -1
    ro = ref if strand == 1 else rc(ref)
    mr = amap(ro, L.ins["dbw"])
    to_dbw = {}
    for r_i, d_i in enumerate(mr):
        if d_i >= 0:
            to_dbw[el0 + r_i if strand == 1 else el1 - 1 - r_i] = L.ins0 + d_i
    gp = pd.read_csv(GEN / f"profiles_{peak}.tsv", sep="\t")
    p0 = gp.hg38_pos1.to_numpy() - 1
    if strand == 1:
        q = np.where(p0 < el0, L.ins0 - (el0 - p0), np.where(p0 >= el1, L.ins0 + L.n + (p0 - el1), -1))
    else:
        q = np.where(p0 >= el1, L.ins0 - (p0 - el1 + 1), np.where(p0 < el0, L.ins0 + L.n + (el0 - 1 - p0), -1))
    inside = (p0 >= el0) & (p0 < el1)
    q[inside] = [to_dbw.get(int(x), -1) for x in p0[inside]]
    gp["dbw_pos1"] = q + 1
    gp = gp[q >= 0].drop_duplicates("dbw_pos1").set_index("dbw_pos1").sort_index()
    L.strand, L.hg38 = strand, f"{chrom}:{el0 + 1:,}-{el1:,}"
    L.genomic = {"dbw": gp.rename(columns={"plus_fire_share": "fire_share", "plus_tf_share": "tf_share",
                                           "plus_coverage": "coverage"}),
                 "obo": gp.rename(columns={"minus_fire_share": "fire_share", "minus_tf_share": "tf_share",
                                           "minus_coverage": "coverage"})}
    L.gsum = pd.read_csv(GEN / f"summary_{peak}.tsv", sep="\t").set_index("group")
    # tool PDF: tree / MSA / % FIRE. Variant lines (2026-11-24, replaces the MSA-consensus / fallback rule, whose
    # fallback put background lines on the non-driver tracks even where the driver haplotype carries the rare allele):
    # each dbw-vs-obo event (s118.place_events) is drawn in the tracks carrying the allele fewer of the tool haplotypes
    # carry (= the master's "differs from the MSA consensus" for SNVs); events the MSA cannot place, or loci without a
    # readable tool PDF, are drawn in all four tracks
    import s118_driver_vs_background_population as s118
    L.tool = None
    fire = None
    try:
        import s53_c_left_from_tool_pdf as s53
        L.tool = s53.read_tool(PDFS / f"{peak}.pdf", rows=None)
        fire = s118.heat_fire(PDFS / f"{peak}.pdf", len(L.tool["names"]))
    except Exception as e:                                   # noqa: BLE001
        print(f"  {peak}: tool PDF not drawn ({type(e).__name__}: {e})")
        L.tool = None
    L.events = s118.place_events(L.ins, L.contig, L.tool, fire)
    carry_d = {"driver": ("dbw", "obw"), "background": ("dbw", "dbo")}       # tracks with the driver-haplotype allele
    L.lines = {c: [] for c in CODES}
    n_all = 0
    for e in L.events:
        minor = None
        if e["msa_col"] is not None and e["n_hap_driver_allele"] != e["n_hap_other"]:
            minor = "d" if e["n_hap_driver_allele"] < e["n_hap_other"] else "o"
        n_all += minor is None
        for c in CODES:
            hasd = c in carry_d[e["kind"]]
            if minor is None or (minor == "d") == hasd:
                a = e["dbw_allele"] if hasd else e["obo_allele"]
                L.lines[c].append((L.ins0 + e["dbw_index"], a[0] if a != "-" else "-"))
    L.line_rule = (f"rarer allele (population); {n_all} of {len(L.events)} events in all tracks" if L.tool is not None
                   else "no tool PDF: all events in all four tracks")
    L.n_drv_events = sum(e["kind"] == "driver" for e in L.events)
    L.L08 = (2081, 2273)
    return L


def driver_motif(L: Locus):
    mp = pd.read_csv(mdb.MOTIF_SCREEN / "motif_pairs.tsv.gz", sep="\t", low_memory=False)
    mp = mp[(mp.locus == L.peak) & (mp.db == "HOCOMOCO") & (mp.pair == "dbw_dbo") & mp.change_primary]
    if mp.empty:
        return None
    r = mp.loc[mp.log10_fold.abs().idxmax()]
    carrier = "dbw" if r.p_with <= r.p_without else "dbo"
    full = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").assign(code=lambda t: t.role.map(CODE))
    sname = {(x.peak_id, x.code): f"s{i}" for i, x in enumerate(full.itertuples())}[(L.peak, carrier)]
    h = pd.read_csv(mdb.MOTIF_SCREEN / "fimo_HOCOMOCO.tsv.gz", sep="\t", dtype={"sequence_name": str},
                    usecols=["motif_id", "sequence_name", "start", "stop", "strand", "p-value"])
    h = h[(h.sequence_name == sname) & (h.motif_id == r.motif_id)]
    dpos = set(diff_positions(L.ins["dbw"], L.ins["dbo"])[0 if carrier == "dbw" else 1])
    h = h[[any(s - 1 - PAD <= i < e - PAD for i in dpos) for s, e in zip(h.start, h.stop)]].sort_values("p-value")
    x = h.iloc[0]
    s0 = int(x.start) - 1 - PAD                                 # carrier insert index
    s0 = s0 if carrier == "dbw" else int(np.where(L.m["dbo"] == s0)[0][0]) if (L.m["dbo"] == s0).any() else s0
    return dict(kind="driver", motif=r.motif_id, gene=r.gene, strand=x.strand, s=s0, e=s0 + int(x.stop - x.start + 1),
                p_a=r.p_with, p_b=r.p_without, rows=("dbw", "dbo"), fold=r.log10_fold)


def background_motif(L: Locus):
    mc = pd.read_csv(HM / "motif_changes_HOCOMOCO.tsv", sep="\t")
    mc = mc[mc.peak == L.peak]
    if mc.empty:
        return None
    # the motif named for this peak in the question-1 grouping (unexplained_outliers_groups.tsv), else the strongest
    grp = HM / "unexplained_outliers_groups.tsv"
    g = pd.read_csv(grp, sep="\t").set_index("peak") if grp.exists() else pd.DataFrame()
    if L.peak in g.index and isinstance(g.loc[L.peak, "motif"], str):
        sel = mc[(mc.gene == g.loc[L.peak, "motif"]) & (mc.motif_hap == g.loc[L.peak, "motif_hap"])]
        mc = sel if len(sel) else mc
    sp = pd.read_csv(HM / "peaks_specificity.tsv", sep="\t").set_index("locus")
    if L.peak in sp.index and sp.loc[L.peak, "specific"]:
        # the 23 peaks with a footprinted background motif (s116; --all, 2026-11-25): show that site, not the
        # strongest change: the cluster's top motif, or the CTCF / CTCFL motif overlapping it (CTCF first)
        cl = pd.read_csv(HM / "clusters_specificity_HOCOMOCO.tsv", sep="\t").set_index("cluster")
        cl = cl.loc[sp.loc[L.peak, "spec_cluster"]]
        m = mc[mc.motif_hap == cl.motif_hap]
        top = m[m.motif_id == cl.top_motif]
        top = top.loc[[(top.log10_fold_W - cl.log10_fold_W).abs().idxmin()]]
        s, e = int(top.start0_W.iat[0]), int(top.start0_W.iat[0] + top.w_W.iat[0])
        ov = m[(m.start0_W < e) & (m.start0_W + m.w_W > s)]
        mc = next((ov[ov.gene == x] for x in ("CTCF", "CTCFL") if (ov.gene == x).any()), top)
    r = mc.loc[mc.log10_fold_W.abs().idxmax()]
    s0 = int(r.start0_W) - PAD                                  # insert index on the motif-haplotype allele (W pair)
    if r.motif_hap == "o":
        hit = np.where(L.m["obw"] == s0)[0]
        s0 = int(hit[0]) if len(hit) else s0
    return dict(kind="background", motif=r.motif_id, gene=r.gene, strand=r.strand_W, s=s0, e=s0 + int(r.w_W),
                p_a=r.p_d_W, p_b=r.p_o_W, rows=("dbw", "obw"), fold=r.log10_fold_W, hap=r.motif_hap)


def panel(L: Locus, motifs: list[dict], out: Path) -> None:
    F = P.Fig()
    sc = (P.MSA_X1 - P.MSA_X0) / L.n
    X = lambda p0: P.MSA_X0 + (p0 - L.ins0) * sc                             # noqa: E731
    lo = int(np.ceil(L.ins0 - (P.MSA_X0 - P.TX0) / sc))
    hi = int(np.floor(L.ins0 + (P.TX1 - P.MSA_X0) / sc))
    zero = L.ins0 + L.snv
    if L.tool is not None:
        left_block_n(F, L)
    band = [(L.ins0 + m["s"], L.ins0 + m["e"]) for m in motifs]
    lines = lambda c: [(p, P.BASE_C.get(b, P.BASE_C["-"])) for p, b in L.lines[c]]   # noqa: E731
    win = lambda d: d.loc[lo + 1:hi]                                                  # noqa: E731
    vmax = max([np.nanmax(win(L.plasmid[c])[["fire_share", "tf_share"]].to_numpy()) for c in CODES] +
               [np.nanmax(np.r_[win(L.genomic[c])[["fire_share", "tf_share"]].to_numpy().ravel(), 0])
                for c in ("dbw", "obo")])
    ymax = float(min(1.0, max(0.7, np.ceil(vmax * 1.04 * 10) / 10)))
    ser = lambda d, c: (d[c].index.to_numpy(), d[c].fire_share.to_numpy(), d[c].tf_share.to_numpy(), None)  # noqa
    y = P.GEN_TOP
    g_top = y
    for gid, c in (("genomic-plus", "dbw"), ("genomic-minus", "obo")):
        n_reads = int(L.gsum.loc["+" if c == "dbw" else "-", "reads"])
        has = np.isfinite(L.genomic[c].fire_share.loc[lo + 1:hi]).any()
        P.track(F, f"track-{gid}", y, X, lo, hi, [ser(L.genomic, c)] if has else [], ymax, band,
                lines(c) if has else [],                         # 0-read track: no lines through its text
                icons=[(c, False)], label=None if has else f"no reads with this exact haplotype")
        F.add(f"{gid}-n", P.text(P.TX1 - 1, y + 3.42 + P.CAP / 2 * 4.5, f"{n_reads} reads", 4.5, "end", fill="#777777",
                                      extra=' paint-order="stroke" stroke="#ffffff" stroke-width="1.5" '
                                            'stroke-linejoin="round"'))      # white halo over variant lines
        y += P.TRACK_DY
    g_bot = y - P.TRACK_DY + P.TRACK_H
    P.frame(F, "Genomic", g_top - P.FR_TOP, g_bot + P.FR_BOT_G)
    P.key(F, g_top - P.FR_TOP)
    arrow_top = g_bot + P.FR_BOT_G + 2
    P.insert_arrow(F, arrow_top, P.MSA_X0, P.MSA_X1 + 4, "Inserted FIRE peak sequence")
    p_top = arrow_top + 8 + 4.7 + P.FR_TOP
    y = p_top
    for c in CODES:
        P.track(F, f"track-plasmid-{c}", y, X, lo, hi, [ser(L.plasmid, c)], ymax, band, lines(c), L.bb[c],
                icons=[(c, False)])
        y += P.TRACK_DY
    p_bot = y - P.TRACK_DY + P.TRACK_H
    P.frame(F, "Plasmid", p_top - P.FR_TOP, p_bot + P.FR_BOT_P)
    yt_c = (g_top + p_bot) / 2
    F.add("y-title", P.text(P.YT_X, yt_c, "Reads with FIRE / TF footprint (%)", 5.5, "middle",
                            extra=f' transform="rotate(-90 {P.YT_X} {yt_c:.3f})"'))
    ax_y = p_bot + P.FR_BOT_P + 3.0
    P.bp_axis(F, ax_y, X, zero, lo, hi, 50 if L.n <= 260 else 100)
    # title (review figures only)
    ch, a, b = L.peak.split("_")
    mi = lambda v: f"{v:+.2f}".replace("-", "−")                                      # noqa: E731
    title = (f"#{L.rank} of 48 · {ch}:{int(a) + 1:,}–{int(b):,} (CHM13) · haplotype ΔFIRE {mi(L.B1)} (+), "
             f"{mi(L.B2)} (−)")
    F.add("title", P.text(62.5, 279.5, title, 5.5, "start", True))
    if L.n_drv_events > 1:                    # linked-block driver: all its variants were swapped together
        pos = ", ".join(f"{e['bp_from_driver']:+d}".replace("+0", "0").replace("-", "−")
                        for e in L.events if e["kind"] == "driver")
        F.add("title-driver", P.text(62.5, 285.0, f"Driver = {L.n_drv_events} linked variants, swapped together "
                                     f"(at {pos} bp)", 4.5, "start", fill="#555555"))
    # motif boxes
    FL, GAP = 1, 5.0
    mtop = ax_y + 14
    fy1 = mtop
    if motifs:
        ncols = [m["e"] - m["s"] + 2 * FL for m in motifs]
        fixed = sum(15 + 3 + 14 + 3.5 for _ in motifs) + GAP * (len(motifs) - 1)
        BW = min(5.0, (293 - 62 - 4 - fixed) / sum(ncols))
        widths = [15 + BW * k + 3 + 14 + 3.5 for k in ncols]
        total = sum(widths) + GAP * (len(motifs) - 1)
        fx = max(63.0, min((P.TX0 + P.FR_R) / 2 - total / 2, 292.0 - total))     # inside the canvas (62-293)
        assert fx + total <= 292.01, (L.peak, fx, total)
        for m, k, wdt in zip(motifs, ncols, widths):
            w0, w1 = m["s"] - FL, m["e"] + FL
            def row(c):                                  # outside the insert: the plasmid flank (same in all alleles)
                return "".join(L.ins[c][L.m[c][i]] if 0 <= i < L.n and L.m[c][i] >= 0 else
                               "-" if 0 <= i < L.n else L.flank[i] for i in range(w0, w1))
            mat = matrix(mdb.DBS["HOCOMOCO"], m["motif"])
            if m["strand"] == "-":
                mat = mat[::-1, ::-1]
            mat = mat[:m["e"] - m["s"]]
            lab = f"{m['gene']} · {'driver variant' if m['kind'] == 'driver' else 'background'}"
            (la, lb_), fy1 = P.motif_block(F, mtop, list(range(w0, w1)), [row(c) for c in m["rows"]], mat,
                                           (FL, FL + m["e"] - m["s"]), lab, None, None, list(m["rows"]), bw=BW,
                                           fx0=fx, gid=f"motif-{m['kind']}",
                                           vbox=[i - w0 for i in L.drv if w0 <= i < w1] if m["kind"] == "driver" else ())
            P.wedge(F, p_bot, mtop, X(L.ins0 + m["s"]), X(L.ins0 + m["e"]), la, lb_, f"motif-{m['kind']}-highlight")
            fx += wdt + GAP
    F.write(out.with_suffix(".svg"), (62, 272, 293, fy1 + 4))
    src = []
    for c in CODES:
        d = win(L.plasmid[c])
        src.append(pd.DataFrame({"track": f"plasmid_{c}", "dbw_pos1": d.index, "bp_from_driver": d.index - 1 - zero,
                                 "fire_share": d.fire_share, "tf_share": d.tf_share, "backbone_L08_mean": L.bb[c]}))
    for c, g in (("dbw", "genomic_driver_plus"), ("obo", "genomic_nondriver_minus")):
        d = win(L.genomic[c])
        src.append(pd.DataFrame({"track": g, "dbw_pos1": d.index, "bp_from_driver": d.index - 1 - zero,
                                 "fire_share": d.fire_share, "tf_share": d.tf_share, "coverage": d.coverage,
                                 "hg38_pos1": d.hg38_pos1}))
    for m in motifs:
        src.append(pd.DataFrame([{"track": f"motif_{m['kind']}_{m['motif']}", "gene": m["gene"],
                                  "insert_start0": m["s"], "insert_end0": m["e"], "strand": m["strand"],
                                  "p_first_row": m["p_a"], "p_second_row": m["p_b"], "log10_fold": m["fold"]}]))
    src.append(pd.DataFrame([{"track": f"event_{e['kind']}", **{k: v for k, v in e.items() if k != "kind"}}
                             for e in L.events]))
    src.append(pd.DataFrame([{"track": "info", "variant_lines": L.line_rule, "tool_pdf": L.tool is not None,
                              "tool_haplotypes": len(L.tool["names"]) if L.tool is not None else 0,
                              "hg38_element": L.hg38, "strand_vs_hg38": L.strand, "driver_class": L.drv_class,
                              "y_max": ymax}]))
    pd.concat(src).to_csv(out.with_name(out.name + "_source.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"  {L.peak}: y max {ymax:.1f}, lines {L.line_rule}, tool {'yes' if L.tool is not None else 'no'}, "
          f"motifs {[m['gene'] + '/' + m['kind'] for m in motifs]}")


def main() -> int:
    pk = pd.read_csv(HM / "peaks_specificity.tsv", sep="\t").set_index("locus")
    o = pk[pk.outlier].sort_values("hap_distance", ascending=False)
    rank = {p: i + 1 for i, p in enumerate(o.index)}
    args = sys.argv[1:]
    full = args == ["--all"]
    peaks = o.index.tolist() if full else (args or o[~o.specific].index.tolist())
    OUT.mkdir(parents=True, exist_ok=True)
    pngs = []
    for p in peaks:
        print(p, flush=True)
        ensure_inputs(p)
        L = load(p, pk.loc[p], rank[p])
        motifs = [m for m in (driver_motif(L), background_motif(L)) if m]
        motifs.sort(key=lambda m: m["s"])
        out = OUT / f"{rank[p]:02d}_{p}"
        panel(L, motifs, out)
        pngs.append(out.with_suffix(".png"))
    if full or not args:
        import pymupdf
        doc = pymupdf.open()
        for png in pngs:
            img = pymupdf.open(png)
            r = img[0].rect
            page = doc.new_page(width=r.width, height=r.height)
            page.insert_image(r, filename=str(png))
        name = "all_48_panels.pdf" if full else "all_panels.pdf"
        doc.save(OUT / name, garbage=4, deflate=True)        # compressed (571 MB for 25 without)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
