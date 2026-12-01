#!/usr/bin/env python3
"""Stage 0 -- junction-anchored triage of a plasmid Fiber-seq run.

One streaming pass over the unaligned HiFi BAM. For every read it decides
plasmid vs host from *backbone* 31-mers (the backbone is non-human, so any
match is diagnostic), and for plasmid reads it extracts the insert core
between the Gibson arms, assigns a locus by locus-unique 31-mer, assigns an
allele by nearest designed core, and records the structural QC that the
downstream filters need.

Why this runs before any alignment: the element reference is 2,501 contigs of
human genomic sequence with 56 bp of arm glued on, and ~92% of the reads are
host human genomic DNA at ~16x genome coverage. Aligned against that
reference, ~16 host reads per locus cover each element end to end at >99%
identity, pass every coverage/identity filter, and get silently assigned --
carrying real endogenous chromatin and the host line's genotype, i.e. one
specific allele per locus. That manufactures an allelic chromatin difference
at essentially every locus, in a consistent direction. Anchoring on the arms
and backbone is the only thing that separates the two populations, and it
costs a string match.

Emits a gzipped per-read TSV plus a JSON summary.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import re
import sys
from pathlib import Path

import pysam

import config as cfg

K = 31
STRIDE = 40           # backbone class: sample every 40th k-mer of the read
CORE_STRIDE = 5       # locus assignment: denser, cores are only ~200 bp
PLASMID_MIN_FRAC = 0.30
CORE_LEN_RANGE = (50, 400)
SV40_REPEAT = (
    "GGGAGCCTGGGGACTTTCCACACCTGGTTGCTGACTAATTGAGATGCATGCTTTGCATACTTCTGCCTGCTG"
)
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def backbone_seq() -> str:
    """Designed backbone, from the GenBank ORIGIN block."""
    text = open(cfg.ROOT / "output" / "backbone_design.gb").read()
    return "".join(re.findall(r"[acgtACGT]+", text.split("ORIGIN")[1])).upper()


def kmers_circular(seq: str, k: int = K) -> set[str]:
    doubled = seq + seq[: k - 1]
    return {doubled[i : i + k] for i in range(len(seq))}


def build_indexes():
    """Backbone k-mer set, and a locus-unique k-mer -> peak_id map."""
    bb = backbone_seq()
    bset = kmers_circular(bb)
    bset |= {rc(x) for x in bset}

    pool = read_fasta(cfg.POOL_AMPLICON_FASTA)
    peak_of = {
        r["order_name"]: r["peak_id"]
        for r in csv.DictReader(open(cfg.LOCUS_MAP_TSV), delimiter="\t")
    }
    arm_l, arm_r = cfg.SELECTED_ARM_LEFT, cfg.SELECTED_ARM_RIGHT
    cores = {
        n: v[len(arm_l) : len(v) - len(arm_r)].upper() for n, v in pool.items()
    }

    owners: dict[str, set[str]] = collections.defaultdict(set)
    for name, core in cores.items():
        peak = peak_of[name]
        for i in range(len(core) - K + 1):
            owners[core[i : i + K]].add(peak)
    locus_idx: dict[str, str] = {}
    for km, peaks in owners.items():
        if len(peaks) == 1:
            peak = next(iter(peaks))
            locus_idx[km] = peak
            locus_idx[rc(km)] = peak

    members: dict[str, list[str]] = collections.defaultdict(list)
    for name in cores:
        members[peak_of[name]].append(name)
    return bb, bset, locus_idx, cores, members, peak_of


def core_distance(a: str, b: str) -> int:
    """Hamming when lengths match, else an alignment-free edit proxy."""
    if len(a) == len(b):
        return sum(x != y for x, y in zip(a, b))
    import difflib

    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    matched = sum(block.size for block in sm.get_matching_blocks())
    return max(len(a), len(b)) - matched


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("bam", type=Path, help="unaligned HiFi BAM")
    ap.add_argument("--out-prefix", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0, help="0 = whole file")
    ap.add_argument(
        "--progress", type=int, default=500_000, help="log every N reads to stderr"
    )
    args = ap.parse_args()

    bb, bset, locus_idx, cores, members, peak_of = build_indexes()
    arm_l, arm_r = cfg.SELECTED_ARM_LEFT, cfg.SELECTED_ARM_RIGHT
    arm_l_rc, arm_r_rc = rc(arm_l), rc(arm_r)
    # NotI's site is palindromic, so one strand's count is the whole count.
    noti = cfg.NOTI_SITE
    assert rc(noti) == noti, "NOTI_SITE is no longer palindromic"
    sv40_rc = rc(SV40_REPEAT)
    print(
        f"[stage0] backbone {len(bb)} bp | backbone kmers {len(bset)} | "
        f"locus-unique kmers {len(locus_idx)} | loci {len(members)}",
        file=sys.stderr,
        flush=True,
    )

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    tsv_path = args.out_prefix.with_suffix(".reads.tsv.gz")
    json_path = args.out_prefix.with_suffix(".summary.json")

    cls_count: collections.Counter = collections.Counter()
    locus_count: collections.Counter = collections.Counter()
    allele_count: collections.Counter = collections.Counter()
    len_by_cls: dict[str, list[int]] = collections.defaultdict(list)
    sv40_count: collections.Counter = collections.Counter()
    arm_count: collections.Counter = collections.Counter()
    noti_count: collections.Counter = collections.Counter()
    n_total = 0

    bam = pysam.AlignmentFile(
        str(args.bam), "rb", threads=args.threads, check_sq=False
    )
    with gzip.open(tsv_path, "wt") as out:
        out.write(
            "read_name\tlength\tclass\tpeak_id\torder_name\tn_arm_l\tn_arm_r\t"
            "orientation\tcore_len\tflank_left\tflank_right\tinternal_noti\t"
            "sv40_copies\tallele_margin\n"
        )
        for rec in bam:
            seq = rec.query_sequence
            if not seq:
                continue
            n_total += 1
            if args.progress and n_total % args.progress == 0:
                print(
                    f"[stage0] {n_total:,} reads | plasmid {cls_count['plasmid']:,}",
                    file=sys.stderr,
                    flush=True,
                )
            seq = seq.upper()
            n = len(seq)

            sampled = [seq[i : i + K] for i in range(0, max(1, n - K + 1), STRIDE)]
            frac = sum(km in bset for km in sampled) / len(sampled)
            if frac < PLASMID_MIN_FRAC:
                cls_count["host"] += 1
                len_by_cls["host"].append(n)
                continue

            # orient so ARM_L precedes ARM_R
            n_l = seq.count(arm_l) + seq.count(arm_l_rc)
            n_r = seq.count(arm_r) + seq.count(arm_r_rc)
            arm_count[(min(n_l, 9), min(n_r, 9))] += 1
            oriented, orientation = seq, "+"
            a, b = seq.find(arm_l), seq.find(arm_r)
            if not (0 <= a < b):
                revc = rc(seq)
                a2, b2 = revc.find(arm_l), revc.find(arm_r)
                if 0 <= a2 < b2:
                    oriented, orientation, a, b = revc, "-", a2, b2
                else:
                    cls_count["plasmid_no_core"] += 1
                    len_by_cls["plasmid_no_core"].append(n)
                    continue

            core = oriented[a + len(arm_l) : b]
            n_noti = oriented.count(noti)
            n_sv40 = oriented.count(SV40_REPEAT) + oriented.count(sv40_rc)
            sv40_count[min(n_sv40, 9)] += 1
            noti_count[min(n_noti, 9)] += 1
            flank_left = a
            flank_right = n - (b + len(arm_r))

            peak = order = ""
            margin = -1
            if CORE_LEN_RANGE[0] <= len(core) <= CORE_LEN_RANGE[1]:
                hits = {
                    locus_idx.get(core[i : i + K])
                    for i in range(0, max(1, len(core) - K + 1), CORE_STRIDE)
                }
                hits.discard(None)
                if len(hits) == 1:
                    peak = hits.pop()
                    locus_count[peak] += 1
                    scored = sorted(
                        (core_distance(core, cores[m]), m) for m in members[peak]
                    )
                    if len(scored) == 1 or scored[0][0] < scored[1][0]:
                        order = scored[0][1]
                        allele_count[order] += 1
                        margin = (
                            scored[1][0] - scored[0][0] if len(scored) > 1 else 999
                        )
                    else:
                        cls_count["allele_ambiguous"] += 1
                        margin = 0
                    cls_count["plasmid"] += 1
                    len_by_cls["plasmid"].append(n)
                elif not hits:
                    cls_count["plasmid_locus_unassigned"] += 1
                    len_by_cls["plasmid_locus_unassigned"].append(n)
                else:
                    cls_count["plasmid_locus_conflict"] += 1
                    len_by_cls["plasmid_locus_conflict"].append(n)
            else:
                cls_count["plasmid_bad_core"] += 1
                len_by_cls["plasmid_bad_core"].append(n)

            out.write(
                f"{rec.query_name}\t{n}\t{'plasmid' if peak else 'plasmid_unassigned'}\t"
                f"{peak}\t{order}\t{n_l}\t{n_r}\t{orientation}\t{len(core)}\t"
                f"{flank_left}\t{flank_right}\t{n_noti}\t{n_sv40}\t{margin}\n"
            )
            if args.limit and n_total >= args.limit:
                break
    bam.close()

    def pct(x: int) -> str:
        return f"{100 * x / n_total:.4f}%" if n_total else "NA"

    summary = {
        "bam": str(args.bam),
        "reads_total": n_total,
        "classes": {k: {"n": v, "pct": pct(v)} for k, v in cls_count.items()},
        "loci_detected": len(locus_count),
        "loci_ge5": sum(1 for v in locus_count.values() if v >= 5),
        "loci_ge20": sum(1 for v in locus_count.values() if v >= 20),
        "loci_ge100": sum(1 for v in locus_count.values() if v >= 100),
        "elements_detected": len(allele_count),
        "sv40_copy_hist": dict(sorted(sv40_count.items())),
        "internal_noti_hist": dict(sorted(noti_count.items())),
        "arm_copy_hist": {f"{k[0]}L_{k[1]}R": v for k, v in arm_count.most_common(12)},
        "top_loci": locus_count.most_common(80),
        "per_element": allele_count.most_common(),
    }
    for cls, lens in len_by_cls.items():
        lens.sort()
        if not lens:
            continue
        summary.setdefault("length_by_class", {})[cls] = {
            "n": len(lens),
            "p05": lens[len(lens) // 20],
            "median": lens[len(lens) // 2],
            "p95": lens[19 * len(lens) // 20],
            "mean": round(sum(lens) / len(lens), 1),
            "total_bp": sum(lens),
        }
    json_path.write_text(json.dumps(summary, indent=1))
    print(f"[stage0] wrote {tsv_path} and {json_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
