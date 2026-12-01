#!/usr/bin/env python3
"""Per-read Fiber-seq features inside a window and at an element, from `ft extract --all` (reference coordinates).

Reads ft extract output on stdin. Windows file (TSV, header): contig, win_start, win_end, el_start, el_end, window_id
(0-based, half-open). Each read is scored against every window on its contig that it overlaps:
  spans_window       read aligned span covers the whole window
  win_at             A+T bases of the reference inside the window (needs --fasta; blank without it)
  win_m6a            m6A calls (qual >= 125) at reference positions inside the window
  win_nuc / win_msp / win_fire   calls whose reference start lies inside the window
  win_msp_mean_len   mean length of those MSPs
  el_fire            1 if any FIRE element overlaps the element by >= 1 bp
  el_msp_bp          element bp covered by the union of MSPs
  el_fire_bp         element bp covered by the union of FIRE elements
  el_fire_maxq       highest FIRE quality among FIRE elements overlapping the element (0 if none)
  el_m6a / el_at     m6A calls (qual >= 125) / reference A+T bases inside the element (el_at needs --fasta)
Whole-read columns (for the HPRC production rule: >= 1 m6A, >= 10 MSPs, mean MSP >= 10 bp):
  read_len, total_at, total_m6a, n_msp, msp_mean_len, n_nuc, n_fire, prod_filter_pass

Usage: ft extract --all - in.bam | window_features.py <windows.tsv> <out.tsv.gz> [--fasta ref.fa] [--threads N]
"""
from __future__ import annotations

import argparse
import bisect
import collections
import csv
import gzip
import sys
from multiprocessing import Pool

csv.field_size_limit(sys.maxsize)
ML_MIN = 125
COLS = ["read_name", "contig", "window_id", "strand", "hp", "read_len", "ref_start", "ref_end", "total_at", "total_m6a",
        "n_msp", "msp_mean_len", "n_nuc", "n_fire", "prod_filter_pass", "spans_window", "win_at", "win_m6a",
        "win_nuc", "win_msp", "win_msp_mean_len", "win_fire", "el_fire", "el_msp_bp", "el_fire_bp",
        "el_fire_maxq", "el_m6a", "el_at"]
H: dict = {}
WIN: dict = {}
AT: dict = {}
ELAT: dict = {}


def ints(v: str) -> list[int]:
    return [int(x) for x in v.split(",") if x not in ("", ".")]


def union_len(iv):
    tot, a0, b0 = 0, None, None
    for a, b in sorted(iv):
        if b0 is None or a > b0:
            tot += (b0 - a0) if b0 is not None else 0
            a0, b0 = a, b
        else:
            b0 = max(b0, b)
    return tot + ((b0 - a0) if b0 is not None else 0)


def init(header, windows, at, elat):
    global H, WIN, AT, ELAT
    H, WIN, AT, ELAT = header, windows, at, elat


def one(line: str) -> list[list]:
    f = line.rstrip("\n").split("\t")
    ct, st, en = f[H["#ct"]], int(f[H["st"]]), int(f[H["en"]])
    flag = int(f[H["sam_flag"]])
    if flag & 0x904 or ct not in WIN:
        return []
    msp_len = ints(f[H["msp_lengths"]])
    n_msp = len(msp_len)
    msp_mean = sum(msp_len) / n_msp if n_msp else 0.0
    total_m6a = int(f[H["total_m6a_bp"]])
    whole = [f[H["fiber"]], ct, "", f[H["strand"]], f[H["HP"]], int(f[H["fiber_length"]]), st, en,
             int(f[H["total_AT_bp"]]), total_m6a, n_msp, round(msp_mean, 1), len(ints(f[H["nuc_starts"]])),
             len(ints(f[H["fire_starts"]])), int(total_m6a > 0 and n_msp >= 10 and msp_mean >= 10)]
    starts, wins = WIN[ct]
    i = bisect.bisect_right(starts, en) - 1
    hits = []
    while i >= 0 and wins[i][1] > st - 200_000:   # windows are short; scan back a bounded distance
        ws, we, es, ee, wid = wins[i]
        if we > st and ws < en:
            hits.append((ws, we, es, ee, wid))
        i -= 1
    if not hits:
        return []
    m6a = [p for p, q in zip(ints(f[H["ref_m6a"]]), ints(f[H["m6a_qual"]])) if p >= 0 and q >= ML_MIN]
    nuc = [(s, s + l) for s, l in zip(ints(f[H["ref_nuc_starts"]]), ints(f[H["ref_nuc_lengths"]])) if s >= 0 and l > 0]
    msp = [(s, s + l) for s, l in zip(ints(f[H["ref_msp_starts"]]), ints(f[H["ref_msp_lengths"]])) if s >= 0 and l > 0]
    fq = ints(f[H["fire_qual"]])
    fire, fireq = [], []
    for j, (s, l) in enumerate(zip(ints(f[H["ref_fire_starts"]]), ints(f[H["ref_fire_lengths"]]))):
        if s >= 0 and l > 0:
            fire.append((s, s + l))
            fireq.append(fq[j] if j < len(fq) else 0)
    out = []
    for ws, we, es, ee, wid in hits:
        wm = [(a, b) for a, b in msp if ws <= a < we]
        el_msp = [(max(a, es), min(b, ee)) for a, b in msp if a < ee and b > es]
        out.append(whole[:2] + [wid] + whole[3:] + [
            int(st <= ws and en >= we), AT.get(wid, ""), sum(1 for p in m6a if ws <= p < we),
            sum(1 for a, _ in nuc if ws <= a < we), len(wm),
            round(sum(b - a for a, b in wm) / len(wm), 1) if wm else 0.0,
            sum(1 for a, _ in fire if ws <= a < we), int(any(a < ee and b > es for a, b in fire)), union_len(el_msp),
            union_len([(max(a, es), min(b, ee)) for a, b in fire if a < ee and b > es]),
            max((q for (a, b), q in zip(fire, fireq) if a < ee and b > es), default=0),
            sum(1 for p in m6a if es <= p < ee), ELAT.get(wid, "")])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("windows")
    ap.add_argument("out")
    ap.add_argument("--fasta")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    by = collections.defaultdict(list)
    at, elat = {}, {}
    fa = None
    if a.fasta:
        import pysam
        fa = pysam.FastaFile(a.fasta)
    for r in csv.DictReader(open(a.windows), delimiter="\t"):
        w = (int(r["win_start"]), int(r["win_end"]), int(r["el_start"]), int(r["el_end"]), r["window_id"])
        by[r["contig"]].append(w)
        if fa is not None:
            s = fa.fetch(r["contig"], w[0], w[1]).upper()
            at[w[4]] = s.count("A") + s.count("T")
            e = fa.fetch(r["contig"], w[2], w[3]).upper()
            elat[w[4]] = e.count("A") + e.count("T")
    windows = {c: ([w[0] for w in sorted(v)], sorted(v)) for c, v in by.items()}
    header = {k: i for i, k in enumerate(sys.stdin.readline().rstrip("\n").split("\t"))}
    n = 0
    with Pool(a.threads, initializer=init, initargs=(header, windows, at, elat)) as pool, gzip.open(a.out, "wt") as fh:
        fh.write("\t".join(COLS) + "\n")
        for rows in pool.imap(one, sys.stdin, chunksize=500):
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
                n += 1
    print(f"{n:,} read x window rows -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
