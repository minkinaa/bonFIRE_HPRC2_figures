#!/usr/bin/env python3
"""QC: one row per read with length, A+T count and m6A calls, for three read sources.

  plasmid   output/realign/plasmid.alleles.fire.bam, primary + unmapped records (all 7,411,215 kept reads),
            with structure (xs), status (xt) and fibertools nucleosome / MSP / FIRE counts (for later QC)
  host      output/host/host.bam: this run's genomic reads (unaligned, all 4,861,441)
  ps01332   separate HEK293T whole-genome Fiber-seq (PS01332, Kopah, production 'filtered' CRAM): primary reads
            starting in N_WIN random 50-kb autosomal windows (seed 1), read through a presigned URL

m6A per read = jasmine calls with ML >= 125 on A (A+a) and T (T-a) / A+T bases in the read (scripts/lib/fiberseq.py).
Outputs output/qc/m6a/<source>.reads.tsv.gz
Usage: per_read_m6a.py {plasmid,host,ps01332} [threads]
"""
from __future__ import annotations

import gzip
import random
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/lib"))
from fiberseq import n_at, n_m6a, parse_ma  # noqa: E402

OUT = ROOT / "output/qc/m6a"
HG38 = "/mmfs1/gscratch/stergachislab/assemblies/simple-names/hg38.fa"
REMOTE = ("k_stergachis_reader:userprod/production/fibertools-pipeline/PacBio-Fiber-seq/"
          "PS01332/hg38/results/pipelines/fire-run/results/PS01332")   # as scripts/hek_slice.py
CRAM = "PS01332-fire-v0.1-filtered.cram"
CRAI = ROOT / "output/hek293t/ps01332" / f"{CRAM}.crai"
N_WIN, WIN = 1500, 50_000


def row(r, extra=()):
    n, hi = n_m6a(r)
    return [r.query_name, r.infer_read_length() or len(r.query_sequence or ""), n_at(r), hi, n, *extra]


def plasmid() -> None:
    with pysam.AlignmentFile(ROOT / "output/realign/plasmid.alleles.fire.bam", "rb", threads=4) as f, \
            gzip.open(OUT / "plasmid.reads.tsv.gz", "wt") as out:
        out.write("read_name\tread_len\tn_at\tn_m6a\tn_m6a_any_ml\tstructure\tstatus\tallele\tn_nuc\tn_msp\tn_fire\n")
        for r in f.fetch(until_eof=True):
            if r.flag & 0x900:
                continue
            c = parse_ma(r)
            ex = (r.get_tag("xs") if r.has_tag("xs") else "", r.get_tag("xt") if r.has_tag("xt") else "",
                  r.get_tag("xa") if r.has_tag("xa") else "", c["nuc"], c["msp"], c["fire"])
            out.write("\t".join(map(str, row(r, ex))) + "\n")


def host() -> None:
    with pysam.AlignmentFile(ROOT / "output/host/host.bam", "rb", check_sq=False, threads=4) as f, \
            gzip.open(OUT / "host.reads.tsv.gz", "wt") as out:
        out.write("read_name\tread_len\tn_at\tn_m6a\tn_m6a_any_ml\n")
        for r in f:
            if r.flag & 0x900:
                continue
            out.write("\t".join(map(str, row(r))) + "\n")


def windows() -> list[tuple[str, int, int]]:
    fai = [l.split("\t")[:2] for l in open(HG38 + ".fai")]
    auto = [(c, int(n)) for c, n in fai if c in {f"chr{i}" for i in range(1, 23)}]
    tot = sum(n for _, n in auto)
    rng = random.Random(1)
    out = []
    for _ in range(N_WIN):
        x = rng.randrange(tot)
        for c, n in auto:
            if x < n:
                s = min(x, n - WIN)
                out.append((c, s, s + WIN))
                break
            x -= n
    return out


def one_window(args):
    url, (c, s, e) = args
    rows = []
    with pysam.AlignmentFile(url, "rc", reference_filename=HG38, index_filename=str(CRAI)) as f:
        for r in f.fetch(c, s, e):
            if r.flag & 0x904 or not (s <= r.reference_start < e):
                continue
            rows.append(row(r, (f"{c}:{s}-{e}", r.mapping_quality)))
    return rows


def ps01332(threads: int) -> None:
    url = subprocess.run(["rclone", "link", "--expire", "12h", f"{REMOTE}/{CRAM}"], check=True,
                         capture_output=True, text=True).stdout.strip()
    with Pool(threads) as p, gzip.open(OUT / "ps01332.reads.tsv.gz", "wt") as out:
        out.write("read_name\tread_len\tn_at\tn_m6a\tn_m6a_any_ml\twindow\tmapq\n")
        for i, rows in enumerate(p.imap_unordered(one_window, [(url, w) for w in windows()])):
            for r in rows:
                out.write("\t".join(map(str, r)) + "\n")
            if (i + 1) % 100 == 0:
                print(f"{i + 1} windows", file=sys.stderr, flush=True)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    src = sys.argv[1]
    {"plasmid": plasmid, "host": host}.get(src, lambda: ps01332(int(sys.argv[2]) if len(sys.argv) > 2 else 8))()
