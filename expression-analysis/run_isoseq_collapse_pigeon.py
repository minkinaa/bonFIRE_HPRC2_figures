#!/usr/bin/env python3
"""Donor-level FLNC alignment, Iso-Seq Collapse, and unfiltered Pigeon classification.

Inputs: a tab-separated FOFN with one hap1 and one hap2 row per donor.
Required columns: sample, haplotype, flnc_bams, and assembly or diploid_assembly
(diploid_fasta is also accepted). Use --gtf-dir for the prepared haplotype GTFs.
A one-row-per-donor manifest with sample, diploid_fasta, hap1_gtf, hap2_gtf,
and flnc_bams is also supported.

Each flnc_bams cell contains one or more comma-separated FLNC BAM paths.
Paths can be absolute or relative to the manifest. Reference GTFs must already
be prepared/cleaned CAT/ImmuAnnot annotations compatible with the diploid FASTA.
The FASTA must have a .fai index. FLNC BAMs are assumed to be already generated.

For each donor:
  1. Align each FLNC BAM to the full diploid genome using pbmm2 (ISOSEQ preset).
  2. Merge alignments, if necessary; retain alignment records for Collapse.
  3. Merge original FLNC BAMs, if necessary; run Iso-Seq Collapse exactly once.
  4. Pigeon prepare the collapsed GFF, and classify it against hap1 and hap2
     annotations independently.

Requires: pbmm2, samtools, pbindex, isoseq, pigeon, and pbmerge if >1 FLNC BAM.
Outputs: <outdir>/<sample>/alignment, collapse, pigeon/hap1, pigeon/hap2.
A SLURM array should call --sample for one donor per task.

Example: python run_isoseq_collapse_pigeon.py \
  --manifest HPRC_integrated.fofn \
  --gtf-dir updated_gtfs \
  --outdir collapse_pigeon_results \
  --sample HG00438
"""

import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

HAPS = ("hap1", "hap2")
REQUIRED = ("sample", "diploid_fasta", "hap1_gtf", "hap2_gtf", "flnc_bams")


def require_file(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(f"Missing or empty file: {path}")
    return path


def current(output, inputs, force=False):
    """Whether a nonempty output is at least as new as its dependencies."""
    output = Path(output)
    if force or not output.is_file() or output.stat().st_size == 0:
        return False
    return all(output.stat().st_mtime_ns >= Path(p).stat().st_mtime_ns
               for p in inputs)


def execute(command, log, cwd=None):
    command = [str(arg) for arg in command]
    print("+", " ".join(command), flush=True)
    with log.open("a", encoding="utf-8") as handle:
        handle.write("+ " + " ".join(command) + "\n")
        handle.flush()
        subprocess.run(command, cwd=cwd, stdout=handle,
                       stderr=subprocess.STDOUT, check=True)


def resolve_input(value, base):
    path = Path(value).expanduser()
    return (path if path.is_absolute() else base / path).resolve()


def read_manifest(filename, gtf_dir=None):
    filename = require_file(Path(filename).expanduser().resolve())
    donors = {}
    with filename.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or ())
        paired = "haplotype" in columns and not set(REQUIRED) <= columns
        reference_columns = [
            key for key in ("assembly", "diploid_assembly", "diploid_fasta")
            if key in columns
        ]
        required = ("sample", "haplotype", "flnc_bams") if paired else REQUIRED
        missing = set(required) - columns
        if missing:
            raise ValueError(f"Manifest is missing columns: {sorted(missing)}")
        if paired and not reference_columns:
            raise ValueError("FOFN needs assembly, diploid_assembly, or diploid_fasta")
        if paired and gtf_dir is None:
            raise ValueError("Use --gtf-dir with a haplotype-row FOFN")
        if paired:
            gtf_dir = gtf_dir.expanduser().resolve()

        for line_no, row in enumerate(reader, 2):
            cells = {key: (row.get(key) or "").strip() for key in columns}
            if not any(cells.values()) or cells["sample"].startswith("#"):
                continue
            sample = cells["sample"]
            if not sample or "/" in sample or chr(92) in sample or sample in (".", ".."):
                raise ValueError(f"Manifest line {line_no}: invalid sample ID")
            if any(cells[key] in ("", ".", "NA") for key in required):
                raise ValueError(f"Manifest line {line_no}: missing required value")
            bam_values = [value.strip() for value in cells["flnc_bams"].split(",")]
            bams = list(dict.fromkeys(
                resolve_input(value, filename.parent)
                for value in bam_values if value
            ))
            if not bams or any(value in (".", "NA") for value in bam_values):
                raise ValueError(f"Manifest line {line_no}: invalid FLNC BAM list")
            if not paired:
                if sample in donors:
                    raise ValueError(f"Manifest line {line_no}: duplicate donor {sample}")
                donors[sample] = {
                    "genome": resolve_input(cells["diploid_fasta"], filename.parent),
                    "gtfs": {hap: resolve_input(cells[f"{hap}_gtf"], filename.parent)
                             for hap in HAPS},
                    "flncs": bams,
                }
                continue

            hap = cells["haplotype"]
            if hap not in HAPS:
                raise ValueError(f"Manifest line {line_no}: expected hap1 or hap2 for {sample}")
            references = [
                resolve_input(cells[key], filename.parent)
                for key in reference_columns if cells[key] not in ("", ".", "NA")
            ]
            if not references:
                raise ValueError(f"Manifest line {line_no}: missing diploid FASTA for {sample}")
            # The first populated reference column supplies the donor FASTA.
            genome = references[0]
            entry = donors.setdefault(sample, {"genome": genome, "gtfs": {}, "flncs": bams})
            if hap in entry["gtfs"]:
                raise ValueError(f"Manifest line {line_no}: duplicate {sample}/{hap}")
            if genome != entry["genome"] or set(bams) != set(entry["flncs"]):
                raise ValueError(
                    f"Manifest line {line_no}: haplotype rows for {sample} "
                    "disagree on the diploid FASTA or FLNC BAMs"
                )
            entry["gtfs"][hap] = gtf_dir / f"{sample}_{hap}.cat.clean_filtered.gtf"

    for sample, entry in donors.items():
        missing_haps = set(HAPS) - entry["gtfs"].keys()
        if missing_haps:
            raise ValueError(f"{sample}: missing haplotype row {', '.join(sorted(missing_haps))}")
    if not donors:
        raise ValueError("Manifest has no donors")
    return donors


def ensure_bam_index(bam, log, threads):
    bai = Path(str(bam) + ".bai")
    if not current(bai, [bam]):
        execute(["samtools", "index", "-@", threads, bam], log)
    require_file(bai)


def ensure_pbi(bam, log):
    pbi = Path(str(bam) + ".pbi")
    if not current(pbi, [bam]):
        execute(["pbindex", bam], log)
    require_file(pbi)


def align_one(source, genome, target, threads, sort_memory, log, force):
    if not current(target, [source, genome], force):
        temporary = target.with_name(target.stem + ".partial.bam")
        temporary_bai = Path(str(temporary) + ".bai")
        temporary.unlink(missing_ok=True)
        temporary_bai.unlink(missing_ok=True)
        try:
            execute(["pbmm2", "align", genome, source, temporary,
                     "--preset", "ISOSEQ", "--sort", "-j", threads,
                     "--sort-memory", sort_memory, "--log-level", "INFO"], log)
            execute(["samtools", "quickcheck", "-v", temporary], log)
            require_file(temporary)
            temporary.replace(target)
            if temporary_bai.is_file():
                temporary_bai.replace(Path(str(target) + ".bai"))
        finally:
            temporary.unlink(missing_ok=True)
            temporary_bai.unlink(missing_ok=True)
    ensure_bam_index(target, log, threads)


def align_donor(sample, sources, genome, out, args, log):
    alignment_dir = out / "alignment"
    alignment_dir.mkdir(parents=True, exist_ok=True)
    final = alignment_dir / f"{sample}.diploid.aligned.bam"
    if len(sources) == 1:
        align_one(sources[0], genome, final, args.threads,
                  args.sort_memory, log, args.force)
    else:
        libraries = []
        for i, source in enumerate(sources, 1):
            bam = alignment_dir / f"{sample}.lib{i:03d}.aligned.bam"
            align_one(source, genome, bam, args.threads,
                      args.sort_memory, log, args.force)
            libraries.append(bam)
        if not current(final, libraries, args.force):
            temporary = alignment_dir / f"{sample}.diploid.partial.bam"
            temporary.unlink(missing_ok=True)
            try:
                execute(["samtools", "merge", "-@", args.threads,
                         "-o", temporary, *libraries], log)
                execute(["samtools", "quickcheck", "-v", temporary], log)
                require_file(temporary).replace(final)
            finally:
                temporary.unlink(missing_ok=True)
        ensure_bam_index(final, log, args.threads)
    ensure_pbi(final, log)
    return final


def prepare_flnc(sample, sources, out, args, log):
    """Provide the original (unaligned) FLNC reads with a PacBio index."""
    if len(sources) == 1:
        source = sources[0]
        pbi = Path(str(source) + ".pbi")
        if current(pbi, [source]) and not args.force:
            return source

    inputs_dir = out / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    merged = inputs_dir / f"{sample}.flnc.bam"
    if not current(merged, sources, args.force):
        temporary = inputs_dir / f"{sample}.flnc.partial.bam"
        temporary.unlink(missing_ok=True)
        try:
            if len(sources) == 1:
                shutil.copyfile(sources[0], temporary)
            else:
                execute(["pbmerge", "-o", temporary, *sources], log)
            require_file(temporary).replace(merged)
        finally:
            temporary.unlink(missing_ok=True)
    ensure_pbi(merged, log)
    return merged


def gff_has_features(gff):
    if not gff.is_file() or gff.stat().st_size == 0:
        return False
    with gff.open(encoding="utf-8") as handle:
        return any(line.strip() and not line.startswith("#") and
                   len(line.rstrip("\n").split("\t")) == 9 for line in handle)


def collapse_donor(sample, aligned, flnc, out, args, log):
    destination = out / "collapse"
    destination.mkdir(parents=True, exist_ok=True)
    prefix = destination / f"{sample}.collapsed"
    gff = Path(str(prefix) + ".gff")
    counts = Path(str(prefix) + ".flnc_count.txt")
    read_stat = Path(str(prefix) + ".read_stat.txt")
    marker = destination / ".collapse.complete"
    signature = (f"aligned={aligned}\nflnc={flnc}\n"
                 f"max_fuzzy_junction={args.max_fuzzy_junction}\n"
                 f"max_5p_diff={args.max_5p_diff}\n"
                 f"max_3p_diff={args.max_3p_diff}\n"
                 "do_not_collapse_extra_5exons=yes\nalignment_filter=none\n")
    valid = (current(gff, [aligned, flnc], args.force)
             and all(p.is_file() and p.stat().st_size > 0
                     for p in (counts, read_stat))
             and gff_has_features(gff) and marker.is_file()
             and marker.read_text(encoding="utf-8") == signature)
    if not valid:
        marker.unlink(missing_ok=True)
        execute(["isoseq", "collapse", "--do-not-collapse-extra-5exons",
                 "--max-fuzzy-junction", args.max_fuzzy_junction,
                 "--max-5p-diff", args.max_5p_diff,
                 "--max-3p-diff", args.max_3p_diff,
                 "-j", args.threads, aligned, flnc, gff], log)
        for path in (gff, counts, read_stat):
            require_file(path)
        if not gff_has_features(gff):
            raise RuntimeError(f"{sample}: collapsed GFF contains no isoforms: {gff}")
        marker.write_text(signature, encoding="utf-8")
    return gff, counts


def pigeon_classify(sample, gff, counts, genome, gtfs, out, args, log):
    sorted_gff = gff.with_name(gff.stem + ".sorted.gff")
    if not current(sorted_gff, [gff], args.force):
        execute(["pigeon", "prepare", gff], log)
    require_file(sorted_gff)

    for hap in HAPS:
        destination = out / "pigeon" / hap
        destination.mkdir(parents=True, exist_ok=True)
        prefix = f"{sample}_{hap}"
        classification = destination / f"{prefix}_classification.txt"
        if not current(classification, [sorted_gff, counts, genome, gtfs[hap]], args.force):
            execute(["pigeon", "classify", "-j", args.threads, sorted_gff,
                     gtfs[hap], genome, "--flnc", counts,
                     "--min-ref-length", "100", "-o", prefix],
                    log, cwd=destination)
        require_file(classification)
        print(f"{sample}/{hap}: {classification}", flush=True)
    # Intentionally no `pigeon filter`.


def process(sample, entry, args):
    out = args.outdir.resolve() / sample
    out.mkdir(parents=True, exist_ok=True)
    log = out / "run.log"
    genome = require_file(entry["genome"])
    require_file(str(genome) + ".fai")
    sources = [require_file(bam) for bam in entry["flncs"]]
    gtfs = {hap: require_file(path) for hap, path in entry["gtfs"].items()}
    print(f"{sample}: {len(sources)} FLNC BAM(s), one diploid genome, two GTFs", flush=True)
    aligned = align_donor(sample, sources, genome, out, args, log)
    flnc = prepare_flnc(sample, sources, out, args, log)
    gff, counts = collapse_donor(sample, aligned, flnc, out, args, log)
    pigeon_classify(sample, gff, counts, genome, gtfs, out, args, log)
    (out / "PIPELINE.COMPLETE").write_text(
        "full diploid alignments -> one Collapse -> two unfiltered Pigeon classifications\n",
        encoding="utf-8")
    print(f"COMPLETE: {sample}", flush=True)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, required=True,
                        help="Tab-separated FOFN or donor manifest")
    parser.add_argument("--gtf-dir", type=Path,
                        help="Directory of prepared GTFs for a haplotype-row FOFN")
    parser.add_argument("--outdir", type=Path, default=Path("collapse_pigeon_results"))
    parser.add_argument("--sample", help="Process one donor (recommended for SLURM arrays)")
    parser.add_argument("--threads", type=int,
                        default=int(os.environ.get("SLURM_CPUS_PER_TASK", "8")))
    parser.add_argument("--sort-memory", default="4G",
                        help="pbmm2 sort-memory setting")
    parser.add_argument("--max-fuzzy-junction", type=int, default=5)
    parser.add_argument("--max-5p-diff", type=int, default=50)
    parser.add_argument("--max-3p-diff", type=int, default=100)
    parser.add_argument("--force", action="store_true", help="Recompute all stages")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    donors = read_manifest(args.manifest, args.gtf_dir)
    if args.sample and args.sample not in donors:
        parser.error(f"Donor not in manifest: {args.sample}")
    for sample, entry in sorted(donors.items()):
        if args.sample is None or args.sample == sample:
            process(sample, entry, args)


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
