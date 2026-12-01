#!/usr/bin/env python3
"""Extract the non-plasmid (host genomic) reads for the endogenous arm.

Stage 0 wrote a per-read row only for reads that are backbone-positive AND
carry both Gibson arms in order. So "absent from the Stage 0 table" is not the
same as "host": it also covers backbone-positive partials that lost an arm.
Rather than infer the class, this re-applies Stage 0's backbone k-mer test --
it is cheap, and it is the same test, so the two passes cannot disagree.

Kinetics are dropped: m6A is already called (jasmine; see
output/m6a_pilot/DECISION.md) and MM/ML are read-space, so they survive
alignment. That is most of the file size.

These reads are not contamination. They are a matched endogenous Fiber-seq
dataset from the same cells, transfection, Hia5 treatment, instrument and m6A
caller as the plasmid arm -- the comparator the plasmid assay exists to
validate. They also answer the mtDNA question, once aligned to hg38.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

import pysam

from stage0_triage import (
    K,
    PLASMID_MIN_FRAC,
    STRIDE,
    backbone_seq,
    kmers_circular,
    rc,
)

DROP_TAGS = ("fi", "ri", "fp", "rp", "ip", "pw")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("bam", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--progress", type=int, default=1_000_000)
    args = ap.parse_args()

    bset = kmers_circular(backbone_seq())
    bset |= {rc(x) for x in bset}
    print(f"[host] backbone kmers {len(bset):,}", file=sys.stderr)

    src = pysam.AlignmentFile(str(args.bam), "rb", threads=args.threads, check_sq=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out = pysam.AlignmentFile(str(args.out), "wb", template=src)

    counts: collections.Counter = collections.Counter()
    lens: list[int] = []
    seen = 0
    for rec in src:
        seq = rec.query_sequence
        if not seq:
            counts["no_sequence"] += 1
            continue
        seen += 1
        if args.progress and seen % args.progress == 0:
            print(
                f"[host] {seen:,} read / {counts['host']:,} kept",
                file=sys.stderr,
                flush=True,
            )
        seq = seq.upper()
        sampled = [seq[i : i + K] for i in range(0, max(1, len(seq) - K + 1), STRIDE)]
        frac = sum(km in bset for km in sampled) / len(sampled)
        if frac >= PLASMID_MIN_FRAC:
            counts["plasmid_like"] += 1
            continue
        for tag in DROP_TAGS:
            if rec.has_tag(tag):
                rec.set_tag(tag, None)
        out.write(rec)
        counts["host"] += 1
        lens.append(len(seq))
    out.close()
    src.close()

    lens.sort()
    summary = {
        "source_bam": str(args.bam),
        "reads_seen": seen,
        "host_reads": counts["host"],
        "plasmid_like_reads": counts["plasmid_like"],
        "host_total_bp": sum(lens),
        "host_len_median": lens[len(lens) // 2] if lens else 0,
        "host_len_mean": round(sum(lens) / len(lens), 1) if lens else 0,
        "backbone_min_frac": PLASMID_MIN_FRAC,
    }
    Path(str(args.out) + ".summary.json").write_text(json.dumps(summary, indent=1))
    print(
        f"[host] {counts['host']:,} host reads, {sum(lens)/1e9:.2f} Gbp "
        f"({sum(lens)/3.1e9:.2f}x hg38); {counts['plasmid_like']:,} plasmid-like skipped",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
