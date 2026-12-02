#!/usr/bin/env python3
"""Build a gene-level expression matrix from unfiltered Pigeon classifications.

For each donor and haplotype, retain classification rows on contigs present
in the corresponding prepared GTF. Sum fl_assoc by associated_gene and
normalize by the total assigned FLNC count for that donor and haplotype.
Numbered novel gene labels (e.g. novelGene_1) are retained.
"""
import argparse
import csv
import math
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile

HAPLOTYPES = ("hap1", "hap2")
COLUMNS = ("sample", "hap", "gene_id", "method", "reads", "cpm", "n_isoforms")
UNASSIGNED_GENES = {"", "NA", "novelGene", "intergenic"}


def samples_from_fofn(path):
    """Read unique donor IDs from a tab-separated FOFN."""
    samples = set()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "sample" not in (reader.fieldnames or ()):
            raise ValueError(f"{path}: FOFN requires a sample column")
        for row in reader:
            sample = (row["sample"] or "").strip()
            if sample.startswith("#"):
                continue
            if (sample in {"", ".", "..", "NA"} or "/" in sample
                    or "\\" in sample):
                raise ValueError(f"{path}:{reader.line_num}: invalid sample ID {sample!r}")
            samples.add(sample)
    if not samples:
        raise ValueError(f"{path}: no donors")
    return samples


def read_contigs(gtf):
    """Collect contig names from the prepared annotation features."""
    contigs = set()
    with gtf.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, separator, _ = line.partition("\t")
            if not separator or not chrom:
                raise ValueError(f"{gtf}: invalid GTF feature")
            contigs.add(chrom)
    if not contigs:
        raise ValueError(f"{gtf}: no annotated contigs")
    return contigs


def summarize_haplotype(classification, gtf, sample, hap):
    contigs = read_contigs(gtf)
    counts = defaultdict(float)
    isoforms = defaultdict(int)
    seen = set()
    total = off_haplotype = unassigned = 0
    with classification.open(encoding="utf-8-sig", newline="") as handle:
        header = handle.readline()
        delimiter = "\t" if "\t" in header else ","
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        required = ("chrom", "associated_gene", "isoform", "fl_assoc")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{classification}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            total += 1
            if any(row[column] is None for column in required):
                raise ValueError(f"{classification}:{reader.line_num}: truncated row")
            if row["chrom"].strip() not in contigs:
                off_haplotype += 1
                continue
            gene = row["associated_gene"].strip()
            if gene in UNASSIGNED_GENES:
                unassigned += 1
                continue
            isoform = row["isoform"].strip()
            if not isoform or isoform in seen:
                raise ValueError(
                    f"{classification}:{reader.line_num}: missing or duplicate isoform {isoform!r}"
                )
            seen.add(isoform)
            raw_count = row["fl_assoc"].strip()
            try:
                count = float(raw_count)
            except ValueError as exc:
                raise ValueError(f"{classification}: invalid fl_assoc {raw_count!r} for {isoform}") from exc
            if not math.isfinite(count) or count < 0:
                raise ValueError(f"{classification}: invalid fl_assoc {raw_count!r} for {isoform}")
            counts[gene] += count
            isoforms[gene] += 1

    denominator = sum(counts.values())
    if not math.isfinite(denominator) or denominator <= 0:
        raise ValueError(f"{classification}: expected a positive, finite total assigned FLNC count")
    rows = [
        (sample, hap, gene, "pigeon", f"{count:.12g}",
         f"{count / denominator * 1_000_000:.12g}", isoforms[gene])
        for gene, count in sorted(counts.items())
    ]
    return rows, (total, off_haplotype, unassigned)


def process_haplotype(job):
    root, gtf_dir, sample, hap = job
    classification = root / sample / "pigeon" / hap / f"{sample}_{hap}_classification.txt"
    gtf = gtf_dir / f"{sample}_{hap}.cat.clean_filtered.gtf"
    try:
        rows, qc = summarize_haplotype(classification, gtf, sample, hap)
    except (OSError, ValueError, csv.Error) as exc:
        return sample, hap, None, None, str(exc)
    return sample, hap, rows, qc, None


def write_matrix(output, jobs, workers, strict):
    output.parent.mkdir(parents=True, exist_ok=True)
    completed = failures = 0
    temporary = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=output.parent,
            prefix=f".{output.stem}.", suffix=".tmp", delete=False,
        ) as handle:
            temporary = Path(handle.name)
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(COLUMNS)
            with ProcessPoolExecutor(max_workers=workers) as pool:
                # Process batches in manifest-independent order with bounded buffering.
                for start in range(0, len(jobs), workers):
                    for sample, hap, rows, qc, error in pool.map(
                        process_haplotype, jobs[start:start + workers]
                    ):
                        if error is not None:
                            failures += 1
                            print(f"{sample}/{hap}: {error}", file=sys.stderr, flush=True)
                            continue
                        writer.writerows(rows)
                        completed += 1
                        total, off_haplotype, unassigned = qc
                        print(
                            f"{sample}/{hap}: {len(rows)} genes, {total} classification rows, "
                            f"{off_haplotype} off-haplotype, {unassigned} unassigned",
                            flush=True,
                        )
        if failures and strict:
            raise RuntimeError(f"{failures} sample-haplotypes failed; matrix was not replaced")
        if not completed:
            raise RuntimeError("No sample-haplotypes succeeded; matrix was not replaced")
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)

    print(f"Wrote {output} ({completed}/{len(jobs)} sample-haplotypes)", flush=True)
    if failures:
        print(f"WARNING: {failures} sample-haplotypes omitted", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("collapse_pigeon_results"),
                        help="Donor output directory from run_isoseq_collapse_pigeon.py")
    parser.add_argument("--gtf-dir", type=Path, required=True,
                        help="Directory of prepared haplotype GTFs used for Pigeon classification")
    parser.add_argument("--fofn", type=Path,
                        help="Tab-separated donor FOFN (recommended for cohort runs)")
    parser.add_argument("--sample", action="append", help="Restrict to this donor (repeatable)")
    parser.add_argument("--workers", type=int, help="Processes (default: SLURM_CPUS_PER_TASK or 1)")
    parser.add_argument("--strict", action="store_true",
                        help="Require successful results for both haplotypes of every selected donor")
    args = parser.parse_args()

    root = args.outdir.expanduser().resolve()
    gtf_dir = args.gtf_dir.expanduser().resolve()
    for directory in (root, gtf_dir):
        if not directory.is_dir():
            parser.error(f"directory does not exist: {directory}")

    if args.fofn:
        samples = samples_from_fofn(args.fofn.expanduser())
    else:
        samples = {path.name for path in root.iterdir() if (path / "pigeon").is_dir()}
        print("WARNING: without --fofn, donors with no Pigeon directory cannot be detected",
              file=sys.stderr)
    if args.sample:
        requested = set(args.sample)
        unknown = requested - samples
        if unknown:
            parser.error(f"unknown donor(s): {', '.join(sorted(unknown))}")
        samples = requested
    if not samples:
        parser.error("no donors selected")

    workers = args.workers
    if workers is None:
        workers = int(os.environ.get("SLURM_CPUS_PER_TASK") or "1")
    if workers < 1:
        parser.error("--workers must be positive")
    jobs = [(root, gtf_dir, sample, hap) for sample in sorted(samples) for hap in HAPLOTYPES]
    output = root / "expression_unfiltered" / "matrix_gene_nofilter.tsv"
    write_matrix(output, jobs, min(workers, len(jobs)), args.strict)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, csv.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
