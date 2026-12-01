#!/usr/bin/env python3
"""Realign: assign each plasmid read a locus and allele, and a structure class, from its alignment.

Input is a pbmm2 BAM of plasmid reads against the per-allele references (build_allele_refs.py), in pbmm2's
output order (all records of a read adjacent; do not sort first).

Per read
  structure (from the primary alignment; see STRUCTURE below)
  assignment
    - the read must cover the insert +/- COVER bp, otherwise nothing is assigned ('no_insert')
    - its insert window (insert +/- FLANK bp, located through the alignment) is globally aligned to the same
      window of every candidate allele: all alleles of the primary contig's locus, their other-locus near
      neighbours (refs/neighbours.tsv) and every secondary-alignment contig
    - best score wins; margin = best - best score of any other allele. margin 0 against another locus =
      'ambiguous_locus', against another allele of the same locus = 'ambiguous_allele'
  Scoring: match +1, mismatch -1, gap open -2, extend -0.5 (build_superset_refs.aligner()).

Output: a per-read TSV (--tsv); optionally the input BAM with tags added (--bam-out):
  xl locus, xa allele (assigned reads only), xm margin, xs structure class, xt assignment status,
  xc 1 if the assigned allele differs from the contig the read is aligned to.

Usage: assign.py <in.bam> --tsv out.tsv.gz [--bam-out out.bam] [--threads N]
"""
from __future__ import annotations

import argparse
import gzip
import sys
from itertools import groupby
from multiprocessing import Pool
from pathlib import Path

import pandas as pd
import pysam
from Bio import Align

ROOT = Path(__file__).resolve().parents[2]
REFS = ROOT / "output/realign/refs"
COVER, FLANK = 100, 50
END_SLACK, MAX_INDEL, JUNCTION_EDITS, MAX_CLIP = 50, 20, 2, 100
# STRUCTURE classes
#   full_intact   primary spans the contig to within END_SLACK bp of both ends, no supplementary, no indel
#                 > MAX_INDEL bp, <= JUNCTION_EDITS edits in each 28-bp cloning junction, and <= MAX_CLIP bp
#                 of read sequence left unaligned (soft-clipped) in total
#   full_defect   full span but fails one of the other full_intact conditions (reason recorded)
#   partial_insert  covers the insert +/- COVER bp but not the whole contig
#   no_insert     does not cover the insert +/- COVER bp (fragment)
#   multimer      has a supplementary alignment or is > 1.5x the contig length
#   unmapped
COLS = ["read_name", "read_len", "primary_contig", "mapq", "ref_start", "ref_end", "contig_len", "n_secondary",
        "has_supplementary", "soft_clip", "max_indel", "junction_edits_l", "junction_edits_r", "structure", "structure_detail",
        "status", "assigned_contig", "assigned_locus", "margin", "best_score", "second_contig", "n_candidates",
        "reassigned"]

IDX = SEQ = NB = BY_LOCUS = None
AL = None


def init() -> None:
    global IDX, SEQ, NB, BY_LOCUS, AL
    IDX = pd.read_csv(REFS / "allele_index.tsv", sep="\t").set_index("contig")
    SEQ = {}
    name = None
    buf: list[str] = []
    for line in open(REFS / "alleles.fa"):
        if line.startswith(">"):
            if name:
                SEQ[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    SEQ[name] = "".join(buf)
    nb = pd.read_csv(REFS / "neighbours.tsv", sep="\t", keep_default_na=False)
    NB = {c: (s.split(",") if s else []) for c, s in zip(nb.contig, nb.neighbours)}
    BY_LOCUS = IDX.reset_index().groupby("peak_id").contig.apply(list).to_dict()
    AL = Align.PairwiseAligner()
    AL.mode = "global"
    AL.match_score, AL.mismatch_score = 1, -1
    AL.open_gap_score, AL.extend_gap_score = -2, -0.5


def qpos_at(pairs: list[tuple], ref_pos: int, after: bool) -> int | None:
    """Query position aligned at (or nearest after/before) a reference position."""
    best = None
    for q, r in pairs:
        if r is None or q is None:
            continue
        if after and r >= ref_pos:
            return q
        if not after and r <= ref_pos:
            best = q
        if not after and r > ref_pos:
            break
    return best


def process(recs: list[tuple]) -> dict:
    """recs: (flag, contig, ref_start, ref_end, mapq, cigartuples, query_sequence, read_len, pairs) per record."""
    prim = [r for r in recs if not r["flag"] & 0x900]
    assert len(prim) == 1, recs[0]["name"]
    p = prim[0]
    row = dict.fromkeys(COLS, "")
    row.update(read_name=p["name"], read_len=p["read_len"], n_secondary=sum(1 for r in recs if r["flag"] & 0x100),
               has_supplementary=int(any(r["flag"] & 0x800 for r in recs)), reassigned=0)
    if p["flag"] & 0x4:
        row.update(structure="unmapped", status="unmapped")
        return row
    c = p["contig"]
    info = IDX.loc[c]
    ref = SEQ[c]
    row.update(primary_contig=c, mapq=p["mapq"], ref_start=p["ref_start"], ref_end=p["ref_end"],
               contig_len=int(info.contig_len))
    max_indel = max((l for op, l in p["cigar"] if op in (1, 2)), default=0)
    clip = sum(l for op, l in p["cigar"] if op == 4)
    pairs = p["pairs"]
    seq = p["seq"]

    def edits(lo: int, hi: int) -> int:
        n = 0
        for q, r in pairs:
            if r is not None and not (lo <= r < hi):
                continue
            if r is None:
                continue  # insertions counted below via neighbours
            if q is None or seq[q] != ref[r]:
                n += 1
        # insertions strictly inside the window
        prev_r = None
        for q, r in pairs:
            if r is not None:
                prev_r = r
            elif prev_r is not None and lo <= prev_r < hi - 1:
                n += 1
        return n

    covers_junctions = p["ref_start"] <= info.arm_l_start and p["ref_end"] >= info.arm_r_end
    jl = edits(int(info.arm_l_start), int(info.insert_start)) if covers_junctions else ""
    jr = edits(int(info.insert_end), int(info.arm_r_end)) if covers_junctions else ""
    row.update(soft_clip=clip, max_indel=max_indel, junction_edits_l=jl, junction_edits_r=jr)
    full = p["ref_start"] <= END_SLACK and p["ref_end"] >= info.contig_len - END_SLACK
    covers = p["ref_start"] <= info.insert_start - COVER and p["ref_end"] >= info.insert_end + COVER
    if row["has_supplementary"] or p["read_len"] > 1.5 * info.contig_len:
        row["structure"] = "multimer"
    elif full:
        why = [w for w, bad in (("indel", max_indel > MAX_INDEL), ("extra_sequence", clip > MAX_CLIP),
                                ("junction", (jl or 0) > JUNCTION_EDITS or (jr or 0) > JUNCTION_EDITS)) if bad]
        row["structure"] = "full_defect" if why else "full_intact"
        row["structure_detail"] = ",".join(why)
    elif covers:
        row["structure"] = "partial_insert"
    else:
        row["structure"] = "no_insert"
    if not covers:
        row["status"] = "no_insert"
        return row

    q0 = qpos_at(pairs, int(info.insert_start) - FLANK, after=True)
    q1 = qpos_at(pairs, int(info.insert_end) + FLANK - 1, after=False)
    window = seq[q0:q1 + 1]
    cands = set(BY_LOCUS[info.peak_id])
    for a in list(cands):
        cands.update(NB.get(a, []))
    cands.update(r["contig"] for r in recs if r["flag"] & 0x100 and not r["flag"] & 0x4)
    scores = {}
    for a in cands:
        ai = IDX.loc[a]
        tw = SEQ[a][int(ai.insert_start) - FLANK:int(ai.insert_end) + FLANK]
        scores[a] = AL.score(window, tw)
    ranked = sorted(scores.items(), key=lambda kv: -kv[1])
    best_c, best_s = ranked[0]
    second_c, second_s = ranked[1] if len(ranked) > 1 else ("", float("-inf"))
    margin = best_s - second_s
    locus = IDX.loc[best_c].peak_id
    if margin <= 0:
        tied_loci = {IDX.loc[a].peak_id for a, s in ranked if s == best_s}
        status = "ambiguous_locus" if len(tied_loci) > 1 else "ambiguous_allele"
    else:
        status = "assigned"
    row.update(status=status, assigned_contig=best_c if status == "assigned" else "",
               assigned_locus=locus if status != "ambiguous_locus" else "", margin=margin, best_score=best_s,
               second_contig=second_c, n_candidates=len(cands), reassigned=int(status == "assigned" and best_c != c))
    return row


def records(bam: str):
    with pysam.AlignmentFile(bam, "rb", check_sq=False) as f:
        for name, grp in groupby(f, key=lambda r: r.query_name):
            out = []
            for r in grp:
                d = dict(name=name, flag=r.flag, contig=r.reference_name, ref_start=r.reference_start,
                         ref_end=r.reference_end, mapq=r.mapping_quality, cigar=r.cigartuples or [],
                         read_len=r.infer_read_length() or len(r.query_sequence or ""), seq=None, pairs=None)
                if not r.flag & 0x904:
                    d["seq"] = r.query_sequence
                    d["pairs"] = r.get_aligned_pairs()
                out.append(d)
            yield out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("bam")
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    with Pool(a.threads, initializer=init) as pool, gzip.open(a.tsv, "wt") as fh:
        fh.write("\t".join(COLS) + "\n")
        n = 0
        for row in pool.imap(process, records(a.bam), chunksize=200):
            fh.write("\t".join(str(row[k]) for k in COLS) + "\n")
            n += 1
            if n % 100_000 == 0:
                print(f"{n:,} reads", file=sys.stderr, flush=True)
    print(f"{n:,} reads -> {a.tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
