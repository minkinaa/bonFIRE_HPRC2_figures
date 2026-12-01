#!/usr/bin/env python3
"""Realign: copy each read's assignment (assign.py ledger) onto every one of its alignment records.

Tags: xl locus, xa allele contig (assigned reads only), xm score margin, xs structure class, xt status.
Reads whose assigned allele differs from the contig they are aligned to (ledger reassigned == 1) are NOT
written; their names and target contigs go to --reassigned so they can be re-aligned to their own allele.
With --header-from, records are re-encoded against that BAM's header (to merge single-contig alignments of
the reassigned reads back into the pooled 6,000-contig frame).

Usage: tag_bam.py <in.bam> <ledger.tsv.gz> <out.bam> [--reassigned names.tsv] [--header-from pooled.bam]
"""
from __future__ import annotations

import argparse
import gzip

import pysam


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("bam")
    ap.add_argument("ledger")
    ap.add_argument("out")
    ap.add_argument("--reassigned")
    ap.add_argument("--header-from")
    a = ap.parse_args()
    led = {}
    with gzip.open(a.ledger, "rt") as fh:
        h = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            led[f[h["read_name"]]] = (f[h["assigned_locus"]], f[h["assigned_contig"]], f[h["margin"]],
                                      f[h["structure"]], f[h["status"]], f[h["reassigned"]] == "1")
    src = pysam.AlignmentFile(a.bam, "rb", check_sq=False)
    hdr = pysam.AlignmentFile(a.header_from, "rb", check_sq=False).header if a.header_from else src.header
    out = pysam.AlignmentFile(a.out, "wb", header=hdr, threads=4)
    moved = {}
    n = 0
    for r in src:
        locus, allele, margin, structure, status, reassigned = led[r.query_name]
        if reassigned:
            moved[r.query_name] = allele
            continue
        if a.header_from:
            r = pysam.AlignedSegment.fromstring(r.to_string(), hdr)
        if locus:
            r.set_tag("xl", locus, "Z")
        if allele:
            r.set_tag("xa", allele, "Z")
        if margin:
            r.set_tag("xm", float(margin), "f")
        r.set_tag("xs", structure, "Z")
        r.set_tag("xt", status, "Z")
        out.write(r)
        n += 1
    out.close()
    if a.reassigned:
        with open(a.reassigned, "w") as fh:
            for k, v in moved.items():
                fh.write(f"{k}\t{v}\n")
    print(f"records written {n:,}; reads set aside for re-alignment {len(moved):,}")


if __name__ == "__main__":
    main()
