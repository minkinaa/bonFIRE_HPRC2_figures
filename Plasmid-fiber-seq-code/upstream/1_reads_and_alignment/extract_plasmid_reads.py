#!/usr/bin/env python3
"""Realign step 0: every non-host read of the SMRT cell, kinetics dropped, MM/ML kept.

Plasmid vs host is the Stage 0 backbone 31-mer split (scripts/stage0_triage.py), unchanged: a read is
host if it is in output/stage0/raw/host_read_names.txt.gz (the names in output/host/host.bam). Everything
else -- locus-assigned reads, fragments, junction-altered reads, unassigned inserts -- goes to the
plasmid alignment, which decides what each read is. No arm matching, no locus lookup.

Output output/realign/plasmid_reads.bam (+ .json with counts). Asserts 12,272,973 - 4,861,441 = 7,411,532.
Usage: extract_plasmid_reads.py [threads]
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
RAW = Path("/mmfs1/gscratch/stergachislab/data/mallory/2026.10.21/PS01892_HPRC_Plasmid_Fiberseq/"
           "r84046_20260916_211514_1_C01/hifi_reads/m84046_260917_014220_s4.hifi_reads.bc2004.bam")
OUT = ROOT / "output/realign/plasmid_reads.bam"
DROP_TAGS = ("fi", "ri", "fp", "rp", "ip", "pw")  # as scripts/split_plasmid_reads.py
N_TOTAL, N_HOST = 12_272_973, 4_861_441


def main() -> None:
    threads = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    with gzip.open(ROOT / "output/stage0/raw/host_read_names.txt.gz", "rt") as fh:
        host = {l.rstrip("\n") for l in fh}
    assert len(host) == N_HOST, len(host)
    seen = kept = 0
    with pysam.AlignmentFile(str(RAW), "rb", threads=threads, check_sq=False) as src, \
            pysam.AlignmentFile(str(OUT), "wb", template=src, threads=threads) as dst:
        for rec in src:
            if not rec.query_sequence:
                continue
            seen += 1
            if rec.query_name in host:
                continue
            for t in DROP_TAGS:
                if rec.has_tag(t):
                    rec.set_tag(t, None)
            dst.write(rec)
            kept += 1
            if seen % 1_000_000 == 0:
                print(f"{seen:,} seen, {kept:,} kept", file=sys.stderr, flush=True)
    summ = {"source": str(RAW), "reads_seen": seen, "plasmid_reads": kept, "host_reads_skipped": seen - kept,
            "dropped_tags": list(DROP_TAGS)}
    json.dump(summ, open(OUT.with_suffix(".json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))
    assert seen == N_TOTAL and kept == N_TOTAL - N_HOST, summ


if __name__ == "__main__":
    main()
