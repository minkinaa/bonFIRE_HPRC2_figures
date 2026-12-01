#!/usr/bin/env python3
"""Plasmid background: paired per-read FIRE+ status, test window vs backbone reference, per contig.

Pairs (test window vs reference window, both on the same read):
  insert vs L08m / L16m  reference = a window the length of that contig's insert, centred on tile L08 (luciferase,
                         backbone 2081-2273) or L16 (ori, 545-737); both lie left of the insert, so backbone
                         coordinates = contig coordinates
  L14 vs L08 / L16       SV40 enhancer tile vs the 192 bp tiles (positive control; all 192 bp)
Same reads and rule as the Figure A readout and s2_tile_counts.py (core reads; FIRE+ = >= 1 FIRE element
overlapping the window by >= 1 bp). Only reads spanning both windows of a pair are counted.
Per contig and pair: n (reads spanning both), both (FIRE+ in both), b (test only), c (reference only).
Usage: ft extract --all - in.bam | s4_paired_counts.py <threads>
Output output/plasmid_background/paired_counts.tsv
"""
from __future__ import annotations

import collections
import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/plasmid_background"
LO, HI = 0.02, 0.3
KEEP_XS = ["full_intact", "full_defect", "partial_insert"]
TILE = {"L08": (2081, 2273), "L16": (545, 737), "L14": (929, 1121)}

m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                 usecols=["read_name", "n_at", "n_m6a", "structure", "status"])
m6 = m6[(m6.status == "assigned") & m6.structure.isin(KEEP_XS)]
KEEP = frozenset(m6.read_name[(m6.n_m6a / m6.n_at).between(LO, HI)])
del m6
PAIRS = {}
for r in pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t").itertuples():
    L = r.insert_len
    ins = (r.insert_start, r.insert_end)
    m = {}
    for t in ("L08", "L16"):
        c = (TILE[t][0] + TILE[t][1]) // 2
        m[t] = (c - L // 2, c - L // 2 + L)
        assert m[t][1] <= r.insert_start and m[t][0] >= 0
    PAIRS[r.contig] = [("insert_vs_L08m", ins, m["L08"]), ("insert_vs_L16m", ins, m["L16"]),
                       ("L14_vs_L08", TILE["L14"], TILE["L08"]), ("L14_vs_L16", TILE["L14"], TILE["L16"])]
H: dict = {}


def ints(v):
    return [int(x) for x in v.split(",") if x not in ("", ".")]


def one(line):
    f = line.rstrip("\n").split("\t")
    if int(f[H["sam_flag"]]) & 0x904 or f[H["fiber"]] not in KEEP or f[H["#ct"]] not in PAIRS:
        return None
    ct, st, en = f[H["#ct"]], int(f[H["st"]]), int(f[H["en"]])
    fire = [(s, s + l) for s, l in zip(ints(f[H["ref_fire_starts"]]), ints(f[H["ref_fire_lengths"]])) if s >= 0 and l > 0]
    hit = lambda w: any(a < w[1] and b > w[0] for a, b in fire)
    out = []
    for name, tw, rw in PAIRS[ct]:
        if st <= min(tw[0], rw[0]) and en >= max(tw[1], rw[1]):
            out.append((name, hit(tw), hit(rw)))
    return ct, out


def main():
    global H
    H = {k: i for i, k in enumerate(sys.stdin.readline().rstrip("\n").split("\t"))}
    cnt = collections.defaultdict(lambda: [0, 0, 0, 0])
    nreads = 0
    with Pool(int(sys.argv[1])) as pool:
        for res in pool.imap_unordered(one, sys.stdin, chunksize=200):
            if res is None:
                continue
            nreads += 1
            ct, out = res
            for name, t, r in out:
                c = cnt[(ct, name)]
                c[0] += 1; c[1] += t and r; c[2] += t and not r; c[3] += r and not t
    rows = [(ct, p, *v) for (ct, p), v in cnt.items()]
    pd.DataFrame(rows, columns=["contig", "pair", "n", "both", "b", "c"]).sort_values(["contig", "pair"]) \
        .to_csv(OUT / "paired_counts.tsv", sep="\t", index=False)
    print(f"{nreads:,} core reads counted", file=sys.stderr)


if __name__ == "__main__":
    main()
