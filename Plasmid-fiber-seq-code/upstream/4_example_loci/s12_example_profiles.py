#!/usr/bin/env python3
"""Panels c/d: per-base FIRE profiles for the example loci, genomic (HPRC) and plasmid (four alleles).

Usage: s12_example_profiles.py <peak_id> <label>     e.g. chr5_181888137_181888327 c_CTCF
Run with the `general` env (Biopython 1.83, pysam 0.22.0); needs fibertools (ft 0.13 wrapper) for `ft extract`.

Plasmid: output/realign/plasmid.alleles.fire.bam, the four allele contigs of the locus; core read filter as Figure A
  (xt assigned; xs full_intact / full_defect / partial_insert; whole-read m6A/AT 0.02-0.3 from plasmid.reads.tsv.gz).
  FIRE share per base = reads with a FIRE element over the base / reads whose aligned blocks cover it.
  Locus readout (asserted = Figure BG loci.tsv): FIRE+ = >= 1 FIRE element overlapping the insert by >= 1 bp.
  Backbone reference: mean per-base FIRE share over tile L08 (luciferase, 2081-2273), same reads.
Genomic: the 20 HPRC samples (PS00971-PS00990; hg38 slices re-called with ft 0.13, output/qc/hprc/work_*/fire.bam),
  primary reads spanning the hg38 element +/- 100 bp (check4a definition). Each read is split by its base at the driver
  SNV: "+" = the dbw base, "-" = the dbo base; any other base or a deletion is excluded and counted.
  The insert is placed on hg38 by global alignment of the dbw insert (both strands) to the element +/- 50 bp, and all
  coordinates are shown in insert orientation (position 0 = first insert base).
Outputs output/plasmid_background/examples/<label>/{profiles.tsv, summary.tsv, <label>_profiles.png}
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam
from Bio import Align

ROOT = Path(__file__).resolve().parents[2]
FT = "/mmfs1/gscratch/stergachislab/bin/fibertools-rs/ft-wrapper.sh"
HG38 = "/mmfs1/gscratch/stergachislab/assemblies/simple-names/hg38.fa"
BAM = ROOT / "output/realign/plasmid.alleles.fire.bam"
LO, HI = 0.02, 0.3
KEEP_XS = {"full_intact", "full_defect", "partial_insert"}
L08 = (2081, 2273)
FLANK, HPRC_PAD = 100, 100
CODE = {"driver_bg_with": "dbw", "driver_bg_without": "dbo", "outgroup_bg_with": "obw", "outgroup_bg_without": "obo"}
COMP = str.maketrans("ACGTN", "TGCAN")
AL = Align.PairwiseAligner()
AL.mode = "global"
AL.match_score, AL.mismatch_score = 1, -1
AL.open_gap_score, AL.extend_gap_score = -2, -0.5
AL.end_gap_score = 0                                  # free end gaps: the insert sits inside the padded element


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def ints(v: str) -> list[int]:
    return [int(x) for x in v.split(",") if x not in ("", ".")]


def ft_rows(bam: Path):
    p = subprocess.Popen([FT, "extract", "--all", "-", str(bam)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                         text=True)
    H = {k: i for i, k in enumerate(p.stdout.readline().rstrip("\n").split("\t"))}
    for line in p.stdout:
        r = line.rstrip("\n").split("\t")
        yield r, H
    assert p.wait() == 0


def fire_intervals(r, H) -> list[tuple[int, int]]:
    return [(s, s + l) for s, l in zip(ints(r[H["ref_fire_starts"]]), ints(r[H["ref_fire_lengths"]])) if s >= 0 and l > 0]


def main(peak: str, label: str) -> None:
    out = ROOT / "output/plasmid_background/examples" / label
    out.mkdir(parents=True, exist_ok=True)
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    al = ix[ix.peak_id == peak].assign(code=lambda t: t.role.map(CODE)).set_index("code")
    assert len(al) == 4, peak
    seqs = {}
    with pysam.FastaFile(str(ROOT / "output/realign/refs/alleles.fa")) as fa:
        for c, r in al.iterrows():
            seqs[c] = fa.fetch(r.contig).upper()
    ins = {c: seqs[c][r.insert_start:r.insert_end] for c, r in al.iterrows()}
    L = len(ins["dbw"])
    assert {len(v) for v in ins.values()} == {L}, "examples are SNV loci: all four inserts have one length"
    snv = [i for i in range(L) if ins["dbw"][i] != ins["dbo"][i]]
    assert len(snv) == 1 and snv == [i for i in range(L) if ins["obw"][i] != ins["obo"][i]], snv
    snv = snv[0]
    plus, minus = ins["dbw"][snv], ins["dbo"][snv]
    assert ins["obw"][snv] == plus and ins["obo"][snv] == minus
    x = np.arange(-FLANK, L + FLANK)                  # insert coordinates shown
    rows, summ = [], []

    # ------------------------------------------------------------ plasmid
    m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                     usecols=["read_name", "n_at", "n_m6a", "allele"])
    m6 = m6[m6.allele.isin(al.contig)]
    m6a = dict(zip(m6.read_name, m6.n_m6a / m6.n_at.where(m6.n_at > 0)))
    loci = pd.read_csv(ROOT / "output/bg/draft/loci.tsv", sep="\t").set_index("locus").loc[peak]
    with pysam.AlignmentFile(BAM) as src:
        for code, r in al.iterrows():
            tmp = out / f"tmp_{code}.bam"
            n = dict(primary=0, kept=0)
            with pysam.AlignmentFile(tmp, "wb", template=src) as dst:
                for rec in src.fetch(r.contig):
                    if rec.flag & 0x904:
                        continue
                    n["primary"] += 1
                    f = m6a.get(rec.query_name)
                    if rec.get_tag("xt") != "assigned" or rec.get_tag("xs") not in KEEP_XS or f is None or not LO <= f <= HI:
                        continue
                    n["kept"] += 1
                    dst.write(rec)
            Lc = len(seqs[code])
            cov, fire = np.zeros(Lc), np.zeros(Lc)
            with pysam.AlignmentFile(tmp) as f:
                for rec in f:
                    for s, e in rec.get_blocks():
                        cov[s:e] += 1
            n_ft = n_pos = 0
            for rr, H in ft_rows(tmp):
                n_ft += 1
                iv = fire_intervals(rr, H)
                for s, e in iv:
                    fire[s:min(e, Lc)] += 1
                n_pos += any(s < r.insert_end and e > r.insert_start for s, e in iv)
            tmp.unlink()
            assert n_ft == n["kept"], (code, n_ft, n["kept"])
            assert n["kept"] == loci[f"reads_{code}"] and n_pos == loci[f"fire_{code}"], (code, n, n_pos)
            share = np.divide(fire, cov, out=np.full(Lc, np.nan), where=cov > 0)
            pos = r.insert_start + x
            rows.append(pd.DataFrame({"track": f"plasmid_{code}", "x": x, "coverage": cov[pos], "fire_share": share[pos]}))
            summ.append(dict(track=f"plasmid_{code}", reads=n["kept"], fire_pos=n_pos, fire_plus_share=n_pos / n["kept"],
                             backbone_L08_mean_share=float(np.nanmean(share[L08[0]:L08[1]])), primary=n["primary"]))

    # ------------------------------------------------------------ genomic (HPRC)
    w = pd.read_csv(ROOT / "output/qc/hprc/windows_hg38.tsv", sep="\t").set_index("window_id").loc[peak]
    with pysam.FastaFile(HG38) as fa:
        ref = fa.fetch(w.contig, w.el_start - 50, w.el_end + 50).upper()
    best = max(((AL.align(ref, q)[0], strand) for q, strand in ((ins["dbw"], 1), (rc(ins["dbw"]), -1))),
               key=lambda t: t[0].score)
    aln, strand = best
    q2r = {}
    for (r0, r1), (q0, q1) in zip(*aln.aligned):
        for k in range(r1 - r0):
            q2r[q0 + k] = w.el_start - 50 + r0 + k
    to_ref = (lambda i: q2r[i]) if strand == 1 else (lambda i: q2r[L - 1 - i])
    snv_ref = to_ref(snv)
    ref_plus = plus if strand == 1 else rc(plus)
    ref_minus = minus if strand == 1 else rc(minus)
    ins_ref = sorted([to_ref(0), to_ref(L - 1)])
    print(f"insert on hg38: {w.contig}:{ins_ref[0]}-{ins_ref[1] + 1} strand {strand}; alignment score {aln.score} / {L}; "
          f"SNV at {w.contig}:{snv_ref + 1} ({ref_plus} = +, {ref_minus} = -; hg38 base {ref[snv_ref - (w.el_start - 50)]})")
    span = (w.el_start - HPRC_PAD, w.el_end + HPRC_PAD)
    lo_ref = min(to_ref(0), to_ref(L - 1)) - FLANK - 50
    hi_ref = max(to_ref(0), to_ref(L - 1)) + FLANK + 50
    gcount = {"+": 0, "-": 0, "other_base": 0, "deletion": 0}
    G = {g: (np.zeros(hi_ref - lo_ref), np.zeros(hi_ref - lo_ref), [0]) for g in "+-"}
    samples = sorted((ROOT / "output/qc/hprc").glob("work_PS009*/fire.bam"))
    assert len(samples) == 20
    for bam in samples:
        if not Path(str(bam) + ".bai").exists():
            pysam.index(str(bam))
        sub = out / f"tmp_{bam.parent.name}.bam"
        group = {}
        with pysam.AlignmentFile(bam) as f, pysam.AlignmentFile(sub, "wb", template=f) as dst:
            for rec in f.fetch(w.contig, span[0], span[1]):
                if rec.flag & 0x904 or rec.reference_start > span[0] or rec.reference_end < span[1]:
                    continue
                base = None
                for qp, rp in rec.get_aligned_pairs():
                    if rp == snv_ref:
                        base = "del" if qp is None else rec.query_sequence[qp]
                        break
                g = "+" if base == ref_plus else "-" if base == ref_minus else None
                if g is None:
                    gcount["deletion" if base == "del" else "other_base"] += 1
                    continue
                gcount[g] += 1
                group[rec.query_name] = g
                dst.write(rec)
        for rr, H in ft_rows(sub):
            g = group[rr[H["fiber"]]]
            cov, fire, npos = G[g]
            rs, re_ = int(rr[H["st"]]), int(rr[H["en"]])
            cov[max(rs - lo_ref, 0):max(min(re_ - lo_ref, hi_ref - lo_ref), 0)] += 1
            iv = fire_intervals(rr, H)
            for s, e in iv:
                fire[max(s - lo_ref, 0):max(min(e - lo_ref, hi_ref - lo_ref), 0)] += 1
            npos[0] += any(s < w.el_end and e > w.el_start for s, e in iv)
        sub.unlink()
    print("HPRC reads spanning element +/- 100 bp, by base at the SNV:", gcount)
    hp = pd.read_csv(ROOT / "output/figA/stats/panel_b_loci.tsv", sep="\t").set_index("locus").loc[peak]
    for g, (cov, fire, npos) in G.items():
        share = np.divide(fire, cov, out=np.full(len(cov), np.nan), where=cov > 0)
        idx = np.array([to_ref(i) if 0 <= i < L else (to_ref(0) + strand * i if i < 0 else to_ref(L - 1) + strand * (i - L + 1))
                        for i in x]) - lo_ref
        rows.append(pd.DataFrame({"track": f"genomic_{g}", "x": x, "coverage": cov[idx], "fire_share": share[idx]}))
        summ.append(dict(track=f"genomic_{g}", reads=gcount[g], fire_pos=npos[0], fire_plus_share=npos[0] / gcount[g],
                         design_source_act_mean=hp.hprc_open_d if g == "+" else hp.hprc_open_o))
    for k in ("other_base", "deletion"):
        summ.append(dict(track=f"genomic_excluded_{k}", reads=gcount[k]))
    prof = pd.concat(rows, ignore_index=True)
    prof.to_csv(out / "profiles.tsv", sep="\t", index=False, float_format="%.5g")
    sm = pd.DataFrame(summ)
    sm["peak"], sm["snv_insert_pos0"], sm["plus_base"], sm["minus_base"] = peak, snv, plus, minus
    sm["hg38_snv_1based"], sm["hg38_strand"] = f"{w.contig}:{snv_ref + 1}", strand
    sm.to_csv(out / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    print(sm.to_string(index=False))

    # ------------------------------------------------------------ first-look figure (exploratory, not the panel)
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 11})
    tracks = [("genomic_+", "Genomic, driver variant +", "#D97836", "-"),
              ("genomic_-", "Genomic, driver variant −", "#D97836", "--"),
              ("plasmid_dbw", "Plasmid, driver hap +", "#1F6F8B", "-"),
              ("plasmid_dbo", "Plasmid, driver hap −", "#1F6F8B", "--"),
              ("plasmid_obw", "Plasmid, outgroup hap +", "#1F6F8B", "-"),
              ("plasmid_obo", "Plasmid, outgroup hap −", "#1F6F8B", "--")]
    s = sm.set_index("track")
    bb = s.loc[[t for t in s.index if t.startswith("plasmid")], "backbone_L08_mean_share"].mean()
    fig, axes = plt.subplots(len(tracks), 1, figsize=(8, 9), sharex=True, dpi=200)
    for ax, (t, lab, col, ls) in zip(axes, tracks):
        p = prof[prof.track == t]
        ax.axvspan(0, L, color="#FBE5D6", lw=0, zorder=0)
        ax.axvline(snv, color="#999999", lw=0.8, zorder=1)
        ax.plot(p.x, p.fire_share, color=col, ls=ls, lw=1.6, zorder=2)
        if t.startswith("plasmid"):
            ax.axhline(bb, color="#2E2E2E", lw=0.8, ls=":", zorder=1)
        ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
        ax.spines[["top", "right"]].set_visible(False)
        ax.text(1.01, 0.5, f"{lab}\nFIRE+ {s.loc[t, 'fire_plus_share']:.0%} (n = {int(s.loc[t, 'reads']):,})",
                transform=ax.transAxes, va="center", fontsize=9)
    axes[-1].set_xlabel("Position relative to insert start (bp)")
    fig.supylabel("FIRE share of reads")
    fig.suptitle(f"{label}: {peak}  (SNV at insert position {snv}, + = {plus}, − = {minus}); "
                 f"dotted = plasmid backbone (L08) FIRE {bb:.2f}", fontsize=10)
    fig.subplots_adjust(left=0.1, right=0.72, top=0.94, bottom=0.07, hspace=0.25)
    fig.savefig(out / f"{label}_profiles.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
