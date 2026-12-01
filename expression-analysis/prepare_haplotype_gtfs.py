#!/usr/bin/env python3
"""Prepare haplotype GTFs from original CAT GFF3 and ImmuAnnot GTF annotations.

For each sample and haplotype:
  1. Convert CAT GFF3 (optionally gzip-compressed) to GTF with gffread -T.
  2. Construct strand-consistent CAT gene models from transcript/exon records.
  3. Replace CAT gene models by gene_name when ImmuAnnot provides that name.
  4. Remove explicitly selected genes, irrespective of annotation source.
  5. Retain gene, transcript, and exon features and reconcile gene boundaries.

Manifest columns (tab-separated): sample, haplotype, cat_gff3, immuannot_gtf
Output GTF: <sample>_<haplotype>.cat.clean_filtered.gtf
QC tables: selected_pairs.tsv and update_report.tsv

Requires Python >=3.9 and gffread on PATH; no third-party Python packages.
Source annotations are read-only. Output GTFs are written atomically.

Example:
  python prepare_haplotype_gtfs.py HPRC_integrated.fofn updated_gtfs 8 --remove-genes HLA-DRB9 HLA-DPA3 MICB HLA-DRB5 HLA-DRB6
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

KEEP = {"gene", "transcript", "exon"}
COLS = ("seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attribute")
PREFERRED_ATTRS = (
    "gene_id", "transcript_id", "gene_type", "gene_name", "transcript_type",
    "transcript_name", "gene_biotype", "transcript_biotype",
)
NAME_RE = re.compile(r"_(?:hap1|hap2|pat|mat)(?:[._-]|$)", re.IGNORECASE)
ATTR_RE = re.compile(r'^([A-Za-z0-9_.:-]+)\s*(?:=|\s)\s*(?:"([^"]*)"|([^;]+))$')
MISSING = {"", ".", "unknown", "NA"}


@dataclass
class GTFRecord:
    seqname: str
    source: str
    feature: str
    start: str
    end: str
    score: str
    strand: str
    frame: str
    attribute: str

    def line(self) -> str:
        return "\t".join(getattr(self, col) for col in COLS) + "\n"


def attrs_from_text(raw: str) -> dict[str, str]:
    """Read quoted GTF and key=value attributes without changing their values."""
    values = {}
    for field in raw.split(";"):
        field = field.strip()
        if not field:
            continue
        match = ATTR_RE.match(field)
        if match:
            values[match.group(1)] = match.group(2) if match.group(2) is not None else match.group(3).strip()
    return values


def value(attributes: dict[str, str], key: str) -> str | None:
    raw = attributes.get(key)
    return None if raw is None or raw in MISSING else raw


def as_gtf_attributes(attributes: dict[str, str]) -> str:
    order = [k for k in PREFERRED_ATTRS if k in attributes]
    order.extend(k for k in attributes if k not in PREFERRED_ATTRS)
    return "; ".join(f'{k} "{attributes[k].replace(chr(34), "")}"' for k in order) + ";"


def cat_gene_attrs(gid: str, name: str) -> str:
    return as_gtf_attributes({"gene_id": gid, "gene_type": "unknown",
                              "gene_name": name, "gene_biotype": "unknown"})


def cat_child_attrs(gid: str, tid: str, name: str) -> str:
    return as_gtf_attributes({
        "gene_id": gid, "transcript_id": tid, "gene_type": "unknown",
        "gene_name": name, "transcript_type": "unknown", "transcript_name": tid,
        "gene_biotype": "unknown", "transcript_biotype": "unknown",
    })


def immuannot_attrs(raw: str, canonical_name: str | None, feature: str) -> str:
    attrs = attrs_from_text(raw)
    if value(attrs, "gene_id") is None:
        attrs["gene_id"] = "unknown"
    if value(attrs, "gene_name") is None:
        attrs["gene_name"] = canonical_name or attrs["gene_id"]
    if feature != "gene":
        if value(attrs, "transcript_id") is None:
            attrs["transcript_id"] = "unknown"
        if value(attrs, "transcript_name") is None:
            attrs["transcript_name"] = attrs["transcript_id"]
    attrs.setdefault("gene_type", "unknown")
    attrs.setdefault("gene_biotype", "unknown")
    if feature != "gene":
        attrs.setdefault("transcript_type", "unknown")
        attrs.setdefault("transcript_biotype", "unknown")
    return as_gtf_attributes(attrs)


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix.lower() == ".gz" else path.open("rt", encoding="utf-8")


def iter_gtf(path: Path, qc: dict[str, int] | None = None,
             comments: list[str] | None = None) -> Iterator[GTFRecord]:
    """Read GTF rows and count missing or irregular tab-delimited fields."""
    before_data = True
    with open_text(path) as handle:
        for lineno, raw in enumerate(handle, 1):
            if not raw.strip():
                continue
            if raw.lstrip().startswith("#"):
                if before_data and comments is not None:
                    comments.append(raw if raw.endswith("\n") else raw + "\n")
                continue
            before_data = False
            parts = raw.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                if qc is not None:
                    qc["invalid"] += 1
                continue
            if len(parts) != 9:
                if qc is not None:
                    qc["repaired"] += 1
                if len(parts) == 8:
                    parts.append('gene_id "unknown"; gene_name "unknown";')
                else:
                    parts = parts[:8] + [" ".join(parts[8:])]
            if not parts[8].strip() or parts[8] == ".":
                parts[8] = 'gene_id "unknown"; gene_name "unknown";'
            if qc is not None:
                qc["features"] += 1
            yield GTFRecord(*parts)


def coordinates(record: GTFRecord) -> tuple[int, int]:
    try:
        start, end = int(record.start), int(record.end)
    except ValueError as exc:
        raise ValueError(f"Invalid coordinates for {record.seqname}: {record.start}-{record.end}") from exc
    if start < 1 or end < start:
        raise ValueError(f"Invalid coordinates for {record.seqname}: {start}-{end}")
    return start, end


def resolve_input(raw: str, manifest: Path) -> Path:
    path = Path(raw).expanduser()
    # Prefer paths relative to the manifest; accept working-directory paths
    # when no manifest-relative file exists.
    candidates = [manifest.parent / path, path]
    for candidate in candidates:
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate.resolve()
    raise FileNotFoundError(f"Input missing or empty: {raw} (manifest: {manifest})")


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: ("TRUE" if row.get(key) is True else
                                   "FALSE" if row.get(key) is False else
                                   row.get(key, "NA")) for key in fields})


def select_pairs(manifest: Path, outdir: Path) -> list[dict]:
    required = ("sample", "haplotype", "cat_gff3", "immuannot_gtf")
    with manifest.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not set(required).issubset(reader.fieldnames):
            raise ValueError(f"FOFN needs columns: {', '.join(required)}")
        complete = []
        for row in reader:
            if not all(isinstance(row.get(col), str) and row[col].strip() not in {"", "NA"}
                       for col in required):
                continue
            entry = {col: row[col].strip() for col in required}
            for field in ("sample", "haplotype"):
                if (entry[field] in {".", ".."} or
                        not re.fullmatch(r"[A-Za-z0-9_.-]+", entry[field])):
                    raise ValueError(f"Unsafe {field} in manifest: {entry[field]!r}")
            complete.append(entry)

    # Resolve duplicate sample/haplotype pairs deterministically: prefer
    # haplotype-labelled ImmuAnnot files, then shorter paths, then filename.
    distinct = {tuple(row[col] for col in required): row for row in complete}
    options = list(distinct.values())
    for row in options:
        row["key"] = row["sample"].lower() + "::" + row["haplotype"].lower()
        row["preferred"] = bool(NAME_RE.search(Path(row["immuannot_gtf"]).name))
        row["path_depth"] = row["immuannot_gtf"].count("/")
    options.sort(key=lambda r: (r["key"], not r["preferred"], r["path_depth"], r["immuannot_gtf"]))
    selected_keys = set()
    for row in options:
        row["selected"] = row["key"] not in selected_keys
        selected_keys.add(row["key"])
    if not options:
        raise ValueError("No complete CAT/ImmuAnnot manifest rows")
    write_tsv(outdir / "selected_pairs.tsv", list(required) + ["key", "preferred", "path_depth", "selected"], options)

    pairs = []
    used_outputs = set()
    for row in options:
        if not row["selected"]:
            continue
        label = row["sample"] + "_" + row["haplotype"]
        if label.lower() in used_outputs:
            raise ValueError(f"Duplicate output filename after FOFN selection: {label}")
        used_outputs.add(label.lower())
        pair = {col: row[col] for col in required}
        pair["cat_gff3"] = str(resolve_input(row["cat_gff3"], manifest))
        pair["immuannot_gtf"] = str(resolve_input(row["immuannot_gtf"], manifest))
        pairs.append(pair)
    return pairs


def convert_cat_gff3(original: Path, tmpdir: Path, gffread: str) -> Path:
    source = original
    if original.suffix.lower() == ".gz":
        source = tmpdir / "cat.gff3"
        with gzip.open(original, "rb") as src, source.open("wb") as dst:
            shutil.copyfileobj(src, dst, length=1024 * 1024)
    converted = tmpdir / "cat.converted.gtf"
    log = tmpdir / "gffread.log"
    with log.open("w", encoding="utf-8") as handle:
        result = subprocess.run([gffread, str(source), "-T", "-o", str(converted)],
                                stdout=handle, stderr=subprocess.STDOUT, check=False)
    if result.returncode != 0 or not converted.is_file() or converted.stat().st_size == 0:
        details = log.read_text(encoding="utf-8", errors="replace")[-3000:]
        raise RuntimeError(f"gffread -T failed for {original} (exit={result.returncode}):\n{details}")
    return converted


def prepare_cat_db(gtf: Path, db_path: Path) -> tuple[sqlite3.Connection, dict[str, int], list[str]]:
    """Build CAT gene models without loading all GTF features into memory."""
    db = sqlite3.connect(db_path)
    db.execute("PRAGMA journal_mode=OFF")  # Temporary database, never reused.
    db.execute("PRAGMA synchronous=OFF")
    db.execute("""CREATE TABLE cat_rows (
        rowno INTEGER PRIMARY KEY, seqname TEXT, source TEXT, feature TEXT,
        start INTEGER, end INTEGER, score TEXT, strand TEXT, frame TEXT,
        original_gid TEXT, model_id TEXT, tid TEXT, gname TEXT)""")
    qc = {"invalid": 0, "repaired": 0, "features": 0}
    comments: list[str] = []
    # CAT gene records are regenerated from transcript/exon extents;
    # child coordinates and strand are preserved, while child attributes are
    # standardized for downstream transcript classification.
    counts = {"raw_cat_discarded_other_features": 0, "raw_cat_skipped_unstranded": 0,
              "raw_cat_skipped_missing_ids": 0}
    batch = []
    rowno = 0
    for record in iter_gtf(gtf, qc, comments):
        if record.feature not in ("transcript", "exon"):
            counts["raw_cat_discarded_other_features"] += 1
            continue
        if record.strand not in ("+", "-"):
            counts["raw_cat_skipped_unstranded"] += 1
            continue
        attrs = attrs_from_text(record.attribute)
        gid, tid = value(attrs, "gene_id"), value(attrs, "transcript_id")
        if not gid or not tid:
            counts["raw_cat_skipped_missing_ids"] += 1
            continue
        start, end = coordinates(record)
        rowno += 1
        batch.append((rowno, record.seqname, record.source, record.feature,
                      start, end, record.score, record.strand, record.frame,
                      gid, gid, tid, value(attrs, "gene_name") or gid))
        if len(batch) >= 10000:
            db.executemany("INSERT INTO cat_rows VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", batch)
            batch.clear()
    if batch:
        db.executemany("INSERT INTO cat_rows VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", batch)
    if rowno == 0 or not db.execute("SELECT 1 FROM cat_rows WHERE feature='transcript' LIMIT 1").fetchone():
        raise ValueError(f"No usable CAT transcript rows after gffread conversion: {gtf}")

    db.execute("CREATE INDEX cat_orig ON cat_rows(seqname, original_gid)")
    # A gene identifier with transcripts on both strands is split locally
    # within its contig, rather than across unrelated sequences.
    mixed = db.execute("""SELECT seqname, original_gid FROM cat_rows
        WHERE feature='transcript' GROUP BY seqname, original_gid
        HAVING COUNT(DISTINCT strand) > 1""").fetchall()
    for seqname, gid in mixed:
        db.execute("""UPDATE cat_rows SET model_id = original_gid ||
            CASE strand WHEN '+' THEN '_plus' ELSE '_minus' END
            WHERE seqname=? AND original_gid=?""", (seqname, gid))

    models = {}
    for seqname, model_id, strand, original_gid, source, start, end, name in db.execute(
        """SELECT seqname,model_id,strand,original_gid,source,start,end,gname
        FROM cat_rows ORDER BY rowno"""):
        key = (seqname, model_id, strand)
        if key not in models:
            models[key] = [start, end, source, name, original_gid]
        else:
            model = models[key]
            if model[4] != original_gid:
                raise ValueError(f"CAT gene ID collision after strand splitting: {key}")
            model[0] = min(model[0], start)
            model[1] = max(model[1], end)

    # A model ID must identify a single strand on a given contig. Report
    # residual inconsistencies rather than producing ambiguous gene models.
    duplicated_strands = db.execute("""SELECT seqname,model_id FROM cat_rows
        GROUP BY seqname,model_id HAVING COUNT(DISTINCT strand) > 1
        LIMIT 1""").fetchone()
    if duplicated_strands:
        raise ValueError(f"CAT model spans multiple strands after splitting: {duplicated_strands}")

    db.execute("""CREATE TABLE models (seqname TEXT, model_id TEXT, strand TEXT,
        gstart INTEGER, gend INTEGER, gene_source TEXT, gene_name TEXT,
        PRIMARY KEY(seqname,model_id,strand))""")
    db.executemany("INSERT INTO models VALUES (?,?,?,?,?,?,?)", [
        (seq, gid, strand, metadata[0], metadata[1], metadata[2], metadata[3])
        for (seq, gid, strand), metadata in models.items()
    ])
    db.commit()
    counts.update({"raw_cat_input_features": qc["features"],
                   "raw_cat_mixed_strand_gene_ids": len(mixed),
                   "raw_cat_synthetic_gene_features": len(models),
                   "malformed_cat_rows": qc["invalid"], "repaired_cat_rows": qc["repaired"]})
    return db, counts, comments


def scan_immuannot(gtf: Path):
    """Collect gene-level names and transcript extents for ImmuAnnot models."""
    canonical: dict[tuple[str, str], str] = {}
    gene_priority: set[tuple[str, str]] = set()
    transcript_bounds: dict[tuple[str, str, str], tuple[int, int]] = {}
    qc = {"invalid": 0, "repaired": 0, "features": 0}
    for record in iter_gtf(gtf, qc):
        seqname = record.seqname.rsplit("#", 1)[-1]
        attrs = attrs_from_text(record.attribute)
        gid, name = value(attrs, "gene_id"), value(attrs, "gene_name")
        if gid and name:
            key = (seqname, gid)
            if record.feature == "gene":
                if key not in gene_priority:
                    canonical[key] = name
                    gene_priority.add(key)
            elif key not in canonical:
                canonical[key] = name
        if gid and record.feature == "transcript":
            start, end = coordinates(record)
            key = (seqname, gid, record.strand)
            if key in transcript_bounds:
                a, b = transcript_bounds[key]
                transcript_bounds[key] = (min(a, start), max(b, end))
            else:
                transcript_bounds[key] = (start, end)
    if not qc["features"]:
        raise ValueError(f"Empty ImmuAnnot GTF: {gtf}")
    names = set(canonical.values())
    # Named rows without a gene ID also contribute to the replacement set.
    for record in iter_gtf(gtf):
        attrs = attrs_from_text(record.attribute)
        gid = value(attrs, "gene_id")
        name = value(attrs, "gene_name")
        if gid:
            names.add(canonical.get((record.seqname.rsplit("#", 1)[-1], gid), name or gid))
        elif name:
            names.add(name)
    return canonical, transcript_bounds, names, qc


def cat_rows_for_output(db: sqlite3.Connection):
    """Write synthetic CAT genes followed by their transcripts and exons."""
    query = """SELECT m.seqname,m.model_id,m.strand,m.gstart,m.gend,
        m.gene_source,m.gene_name,r.source,r.feature,r.start,r.end,
        r.score,r.frame,r.tid,r.gname
      FROM cat_rows r JOIN models m ON
        r.seqname=m.seqname AND r.model_id=m.model_id AND r.strand=m.strand
      ORDER BY m.seqname,m.gstart,m.gend,m.model_id,m.strand,r.tid,
        CASE WHEN r.feature='transcript' THEN 1 ELSE 2 END,
        r.start,r.end,r.rowno"""
    previous = None
    for (seqname, gid, strand, gstart, gend, gene_source, gene_name,
         source, feature, start, end, score, frame, tid, gname) in db.execute(query):
        key = (seqname, gid, strand)
        if previous != key:
            yield GTFRecord(seqname, gene_source, "gene", str(gstart), str(gend),
                            ".", strand, ".", cat_gene_attrs(gid, gene_name)), gene_name, True
            previous = key
        yield GTFRecord(seqname, source, feature, str(start), str(end), score,
                        strand, frame, cat_child_attrs(gid, tid, gname)), gene_name, False


def run_pair(pair: dict, outdir_str: str, genes: tuple[str, ...], gffread: str) -> dict:
    """Produce a combined GTF and summary metrics for one haplotype."""
    sample, hap = pair["sample"], pair["haplotype"]
    label = f"{sample}_{hap}"
    outdir = Path(outdir_str)
    target = outdir / f"{label}.cat.clean_filtered.gtf"
    cat_path, imm_path = Path(pair["cat_gff3"]), Path(pair["immuannot_gtf"])
    report = dict(pair, output_gtf=str(target), status="FAILED", error="")
    try:
        if target.resolve() in {cat_path.resolve(), imm_path.resolve()}:
            raise ValueError("Output would overwrite an input annotation")
        with tempfile.TemporaryDirectory(prefix=f".{label}.", dir=outdir) as directory:
            work = Path(directory)
            converted = convert_cat_gff3(cat_path, work, gffread)
            db, cat_qc, comments = prepare_cat_db(converted, work / "cat.sqlite")
            canonical, bounds, imm_names, imm_qc = scan_immuannot(imm_path)
            tmp_output = work / "final.gtf"
            removed_cat = 0
            removed_genes = 0
            removed_models = set()
            non_gtf_features = 0
            inserted_imm = 0
            emitted = {feature: 0 for feature in KEEP}
            cat_names = set()
            with tmp_output.open("w", encoding="utf-8", newline="") as handle:
                handle.writelines(comments)
                for record, name, is_gene in cat_rows_for_output(db):
                    if is_gene:
                        cat_names.add(name)
                    if name in imm_names:
                        removed_cat += 1
                        continue
                    if name in genes:
                        removed_genes += 1
                        gid = value(attrs_from_text(record.attribute), "gene_id")
                        removed_models.add(("CAT", record.seqname, gid or name))
                        continue
                    handle.write(record.line())
                    emitted[record.feature] += 1

                for record in iter_gtf(imm_path):
                    record.seqname = record.seqname.rsplit("#", 1)[-1]
                    attrs = attrs_from_text(record.attribute)
                    gid = value(attrs, "gene_id")
                    name = canonical.get((record.seqname, gid), value(attrs, "gene_name") or gid) if gid else value(attrs, "gene_name")
                    if name in genes:
                        removed_genes += 1
                        removed_models.add(("ImmuAnnot", record.seqname, gid or name))
                        continue
                    if record.feature not in KEEP:
                        non_gtf_features += 1
                        continue
                    if record.feature == "gene" and gid:
                        tx = bounds.get((record.seqname, gid, record.strand))
                        if tx:
                            start, end = coordinates(record)
                            record.start, record.end = str(min(start, tx[0])), str(max(end, tx[1]))
                    record.attribute = immuannot_attrs(record.attribute, name, record.feature)
                    handle.write(record.line())
                    emitted[record.feature] += 1
                    inserted_imm += 1
            db.close()
            if not all(emitted[feature] for feature in KEEP):
                raise ValueError("Final GTF must have gene, transcript, and exon features")
            if tmp_output.stat().st_size == 0:
                raise ValueError("Empty output GTF")
            os.replace(tmp_output, target)
            report.update(cat_qc)
            report.update({
                "cat_input_format": "GFF3",
                "matched_gene_names": len(cat_names & imm_names),
                "removed_cat_features": removed_cat,
                # Count all incoming ImmuAnnot rows and the subset retained
                # after gene deletion and feature-type filtering.
                "inserted_immuannot_features": imm_qc["features"],
                "retained_immuannot_features": inserted_imm,
                "removed_named_gene_models": len(removed_models),
                "removed_named_gene_features": removed_genes,
                "removed_non_gene_tx_exon_features": non_gtf_features,
                "output_gene_features": emitted["gene"],
                "output_transcript_features": emitted["transcript"],
                "output_exon_features": emitted["exon"],
                "malformed_imm_rows": imm_qc["invalid"],
                "repaired_imm_rows": imm_qc["repaired"],
                "status": "PROCESSED", "error": "",
            })
        print(f"DONE {label}: CAT rows replaced={removed_cat}; "
              f"named-gene rows removed={removed_genes}; "
              f"other features removed={non_gtf_features}", flush=True)
    except Exception as exc:
        report["error"] = str(exc)
        print(f"FAILED {label}: {exc}", file=sys.stderr, flush=True)
    return report


def run_donor(pairs: list[dict], outdir: str, genes: tuple[str, ...], gffread: str) -> list[dict]:
    return [run_pair(pair, outdir, genes, gffread) for pair in pairs]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("manifest", type=Path, help="Tab-separated sample/haplotype/CAT GFF3/ImmuAnnot GTF pairs")
    parser.add_argument("output_dir", type=Path, help="Directory for final GTFs and QC tables")
    parser.add_argument("workers", nargs="?", type=int, default=None,
                        help="Parallel donor workers (default: SLURM_CPUS_PER_TASK or 1)")
    parser.add_argument("--remove-genes", action="append", default=[], metavar="GENE[,GENE...]",
                        help="Exact gene names to delete irrespective of source; repeatable")
    args = parser.parse_args()
    manifest = args.manifest.expanduser().resolve(strict=True)
    outdir = args.output_dir.expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    allocated = os.getenv("SLURM_CPUS_PER_TASK", "")
    cores = int(allocated) if allocated.isdigit() and int(allocated) > 0 else None
    workers = args.workers if args.workers is not None else min(20, cores) if cores else 1
    if workers < 1:
        parser.error("workers must be positive")
    if cores and workers > cores:
        print(f"WARNING: capping workers at SLURM_CPUS_PER_TASK={cores}", file=sys.stderr)
        workers = cores
    gffread = shutil.which("gffread")
    if not gffread:
        parser.error("gffread is not available on PATH")
    genes = tuple(sorted({gene.strip() for item in args.remove_genes
                          for gene in item.split(",") if gene.strip()}))
    pairs = select_pairs(manifest, outdir)
    donors = {}
    for pair in pairs:
        donors.setdefault(pair["sample"], []).append(pair)
    workers = min(workers, len(donors))
    print(f"Processing {len(pairs)} sample/haplotype pairs from {len(donors)} donors "
          f"with {workers} worker(s)")
    print("CAT input: GFF3 (gffread -T, followed by CAT model preparation)")
    print("Remove genes (all sources): " + (", ".join(genes) if genes else "(none)"))
    results = []
    if workers == 1:
        for donor_pairs in donors.values():
            results.extend(run_donor(donor_pairs, str(outdir), genes, gffread))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(run_donor, donor_pairs, str(outdir), genes, gffread)
                       for donor_pairs in donors.values()]
            for future in as_completed(futures):
                results.extend(future.result())
    fields = ["sample", "haplotype", "cat_gff3", "immuannot_gtf", "output_gtf",
              "cat_input_format", "matched_gene_names", "removed_cat_features",
              "inserted_immuannot_features", "retained_immuannot_features", "removed_named_gene_models",
              "removed_named_gene_features", "removed_non_gene_tx_exon_features",
              "output_gene_features", "output_transcript_features", "output_exon_features",
              "raw_cat_input_features", "raw_cat_discarded_other_features",
              "raw_cat_skipped_unstranded", "raw_cat_skipped_missing_ids",
              "raw_cat_mixed_strand_gene_ids", "raw_cat_synthetic_gene_features",
              "malformed_cat_rows", "malformed_imm_rows", "repaired_cat_rows",
              "repaired_imm_rows", "status", "error"]
    results.sort(key=lambda r: (r["sample"], r["haplotype"]))
    write_tsv(outdir / "update_report.tsv", fields, results)
    failed = sum(row["status"] == "FAILED" for row in results)
    print(f"PROCESSED={len(results) - failed}; FAILED={failed}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
