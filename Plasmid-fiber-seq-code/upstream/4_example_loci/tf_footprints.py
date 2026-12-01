#!/usr/bin/env python3
"""TF footprints for the c / d occupancy tracks (user 2026-10-18: a second line with TF occupancy; TFs = 20-60 bp
footprints).

FiberHMM (`fiberhmm-call`, general env; the lab plasmid pipeline's settings: --enzyme hia5 --seq pacbio, linear mode,
--min-mapq 0) is run on exactly the reads a FIRE profile uses (s13 plasmid filter, s41 genomic grouping). Footprints
are read from its MA tag (molecular annotation; `<read length>;nuc+Q:start-len,...;msp+:...;tf+QQQ:start-len,...`,
1-based starts in the BAM-stored read orientation, checked: m6A is enriched 4.7x inside its MSPs read as-is on forward
and reverse reads alike). A TF footprint = any footprint (tf+ track, or a short nuc+ piece) 20-60 bp long; the tf+
track carries most of them (on chr2 dbw: 8.1 tf+ calls / read, 26% within 20-60 bp; 0.8 nuc+ pieces < 85 bp / read).
Footprints are placed on the reference through the read's aligned pairs (first to last aligned base inside them).
"""
import subprocess
from pathlib import Path

import numpy as np

FHMM = "/mmfs1/home/bmallo/miniconda3/envs/general/bin/fiberhmm-call"
TF_MIN, TF_MAX = 20, 60


def call(in_bam: Path, out_bam: Path, cores: int = 4) -> None:
    subprocess.run([FHMM, "-i", str(in_bam), "-o", str(out_bam), "--enzyme", "hia5", "--seq", "pacbio",
                    "--min-mapq", "0", "-c", str(cores)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def tf_footprints(rec, lo: int = TF_MIN, hi: int = TF_MAX) -> list[tuple[int, int]] | None:
    """Reference intervals (0-based, half-open) of the read's 20-60 bp footprints; None if FiberHMM left no MA tag."""
    if not rec.has_tag("MA"):
        return None
    q2r = np.full(rec.query_length, -1, dtype=np.int64)
    for qp, rp in rec.get_aligned_pairs(matches_only=True):
        q2r[qp] = rp
    out = []
    for part in rec.get_tag("MA").split(";")[1:]:
        kind, vals = part.split(":", 1)
        if kind.startswith("msp"):
            continue
        for x in vals.split(","):
            if not x:
                continue
            s, length = map(int, x.split("-"))
            if not lo <= length <= hi:
                continue
            r_ = q2r[s - 1:s - 1 + length]
            r_ = r_[r_ >= 0]
            if len(r_):
                out.append((int(r_.min()), int(r_.max()) + 1))
    return out
