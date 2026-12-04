#!/usr/bin/env python3
"""Supplementary Table: the designed oligo pool (Twist Bioscience).

Builds one row per ordered oligo (6,000) and one row per locus (2,501) from the
design files that were used to place the order and to build the alignment
references. Nothing is recomputed from the sequencing data.

Inputs (all read-only):
  output/twist_order_pool.csv            the order as submitted: name, sequence, pool
  output/oligo_name_map.tsv              per-oligo design annotation (role, lengths, GC)
  output/refs/locus_map.tsv              element GC, max homopolymer, variants per locus
  output/realign/refs/inserts.fa         element (insert) sequence, arms removed
  output/realign/refs/allele_index.tsv   QC flags used in the analysis
  output/hek293t/locus_hg38.tsv          CHM13 coordinates and the hg38 projection
  plasmid_constructs_ge50bp.tsv          HPRC side: driver_beta, clade FIRE+ fraction

Outputs: output/supp_tables/
  supp_table_oligo_pool.oligos.tsv
  supp_table_oligo_pool.loci.tsv
  supp_table_oligo_pool.xlsx             README + Oligos + Loci
"""

import csv
import collections
import hashlib
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "output", "supp_tables")

ARM_L = "GCTTACTTAGATCGCAGATCTCGAGCCC"
ARM_R = "CGGCCAGTTAGGCCAGAGAAATGTTCTG"

ROLE_LABEL = {
    "driver_bg_with": "driver background, driver variant present",
    "driver_bg_without": "driver background, driver variant absent",
    "outgroup_bg_with": "outgroup background, driver variant present",
    "outgroup_bg_without": "outgroup background, driver variant absent",
}


def p(*a):
    return os.path.join(ROOT, *a)


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def chrom_key(c):
    c = c.replace("chr", "")
    return (0, int(c)) if c.isdigit() else (1, c)


def main():
    os.makedirs(OUT, exist_ok=True)

    order = {r["Name"]: r["Sequence"] for r in csv.DictReader(open(p("output/twist_order_pool.csv")))}
    name_map = read_tsv(p("output/oligo_name_map.tsv"))
    locus_map = {r["order_name"]: r for r in read_tsv(p("output/refs/locus_map.tsv"))}
    inserts = read_fasta(p("output/realign/refs/inserts.fa"))
    allele_idx = {r["contig"]: r for r in read_tsv(p("output/realign/refs/allele_index.tsv"))}
    coords = {r["peak_id"]: r for r in read_tsv(p("output/hek293t/locus_hg38.tsv"))}
    constructs = {
        (r["peak_id"], r["role"], r["source_leaf"]): r
        for r in read_tsv(p("plasmid_constructs_ge50bp.tsv"))
    }

    # --- assertions: every oligo must be present in every source, exactly once -----
    names = set(order)
    assert len(order) == 6000, len(order)
    assert len(name_map) == 6000 and {r["order_name"] for r in name_map} == names
    assert set(locus_map) == names and set(inserts) == names and set(allele_idx) == names
    for n, s in order.items():
        assert s.startswith(ARM_L) and s.endswith(ARM_R), n
        assert s[len(ARM_L):-len(ARM_R)] == inserts[n], n

    per_locus = collections.Counter(r["peak_id"] for r in name_map)
    assert len(per_locus) == 2501, len(per_locus)
    assert collections.Counter(per_locus.values()) == {2: 2002, 4: 499}
    assert set(per_locus) <= set(coords)
    lens = [len(s) for s in order.values()]
    assert (min(lens), max(lens)) == (152, 350), (min(lens), max(lens))

    # coordinate convention: end - start equals the locus core length
    # CHM13 coordinates come from the locus id itself (chrom_start_end), which is how
    # the locus is defined everywhere in the analysis. They agree with the chm13_*
    # columns of locus_hg38.tsv at 2,469 of 2,501 loci; at the rest those columns hold a
    # slightly wider re-derived span, so the id is used as the single source of truth.
    chm13 = {}
    for lid in per_locus:
        chrom, start, end = lid.rsplit("_", 2)
        chm13[lid] = (chrom, int(start), int(end))
        assert chm13[lid][1] < chm13[lid][2], lid
    # the peak span equals one allele's element length wherever no indel separates them
    el_by_locus = collections.defaultdict(set)
    for r in locus_map.values():
        el_by_locus[r["peak_id"]].add(int(r["core_len"]))
    span_matches = sum(1 for lid, (_, s, e) in chm13.items() if (e - s) in el_by_locus[lid])
    # 3 peaks sit on an HG002 paternal contig rather than CHM13 (flag peak_not_chm13),
    # and 13 carry chm13_unplaced: the element could not be re-placed in CHM13 itself.
    def assembly(lid):
        fl = coords[lid]["flags"].split(",")
        return ("HG002 paternal contig (not in CHM13)" if "peak_not_chm13" in fl
                else "CHM13 v2.0")
    def coord_flags(lid):
        fl = [x for x in coords[lid]["flags"].split(",")
              if x in ("peak_not_chm13", "chm13_unplaced")]
        return ",".join(fl)

    # --- per-oligo rows ------------------------------------------------------------
    oligo_rows = []
    for r in name_map:
        n = r["order_name"]
        lm, ai = locus_map[n], allele_idx[n]
        co = coords[r["peak_id"]]
        pc = constructs[(r["peak_id"], r["role"], r["source_leaf"])]
        placed = co["hg38_chrom"] != ""
        oligo_rows.append({
            "oligo_id": n,
            "locus_id": r["peak_id"],
            "coordinate_assembly": assembly(r["peak_id"]),
            "chm13_chrom": chm13[r["peak_id"]][0],
            "chm13_start": chm13[r["peak_id"]][1],
            "chm13_end": chm13[r["peak_id"]][2],
            "hg38_chrom": co["hg38_chrom"] if placed else "unplaced",
            "hg38_start": int(co["hg38_start"]) if placed else "",
            "hg38_end": int(co["hg38_end"]) if placed else "",
            "hg38_strand": co["strand"] if placed else "",
            "n_alleles_at_locus": per_locus[r["peak_id"]],
            "allele_role": r["role"],
            "allele_description": ROLE_LABEL[r["role"]],
            "background": r["background"],
            "carries_driver_variant": "yes" if r["carries_driver"] == "True" else "no",
            "allele_type": "synthetic" if r["is_synthetic"] == "True" else "natural",
            "source_haplotype": r["source_leaf"],
            "driver_id": r["driver_id"],
            "driver_edit": "" if r["edit"] in ("NA", "") else r["edit"],
            "element_len_nt": int(r["insert_len"]),
            "element_gc": round(float(lm["core_gc"]), 4),
            "element_max_homopolymer_nt": int(lm["max_homopolymer"]),
            "oligo_len_nt": int(r["oligo_len"]),
            "hprc_driver_beta": round(float(pc["driver_beta"]), 6),
            "hprc_clade_fire_fraction": round(float(pc["source_act_mean"]), 6),
            "hprc_clade_n_haplotypes": int(pc["source_n_haps"]),
            "qc_paralog_blocklisted": "yes" if ai["blocklisted"] == "True" else "no",
            "qc_low_comparable": "yes" if ai["low_comparable"] == "True" else "no",
            "element_sequence": inserts[n],
            "oligo_sequence_as_ordered": order[n],
        })
    oligo_rows.sort(key=lambda d: (chrom_key(d["chm13_chrom"]), d["chm13_start"],
                                   d["locus_id"], d["allele_role"]))

    # --- per-locus rows -----------------------------------------------------------
    by_locus = collections.defaultdict(list)
    for d in oligo_rows:
        by_locus[d["locus_id"]].append(d)
    locus_rows = []
    for lid, ds in by_locus.items():
        co = coords[lid]
        placed = co["hg38_chrom"] != ""
        locus_rows.append({
            "locus_id": lid,
            "coordinate_assembly": assembly(lid),
            "chm13_chrom": chm13[lid][0],
            "chm13_start": chm13[lid][1],
            "chm13_end": chm13[lid][2],
            "chm13_len_nt": chm13[lid][2] - chm13[lid][1],
            "coordinate_flags": coord_flags(lid),
            "hg38_chrom": co["hg38_chrom"] if placed else "unplaced",
            "hg38_start": int(co["hg38_start"]) if placed else "",
            "hg38_end": int(co["hg38_end"]) if placed else "",
            "hg38_strand": co["strand"] if placed else "",
            "hg38_projection_flags": co["flags"],
            "n_alleles": len(ds),
            "driver_id": ds[0]["driver_id"],
            "hprc_driver_beta": ds[0]["hprc_driver_beta"],
            "n_variants_at_locus": int(locus_map[ds[0]["oligo_id"]]["n_variants_at_locus"]),
            "element_len_range_nt": (str(min(d["element_len_nt"] for d in ds)) if
                                     len({d["element_len_nt"] for d in ds}) == 1 else
                                     "%d-%d" % (min(d["element_len_nt"] for d in ds),
                                                max(d["element_len_nt"] for d in ds))),
            "alleles_present": ", ".join(sorted(d["allele_role"] for d in ds)),
            "qc_paralog_blocklisted": "yes" if any(d["qc_paralog_blocklisted"] == "yes" for d in ds) else "no",
        })
    locus_rows.sort(key=lambda d: (chrom_key(d["chm13_chrom"]), d["chm13_start"], d["locus_id"]))

    # every row's coordinates must reconstruct its own locus id, on both sheets
    for rows in (oligo_rows, locus_rows):
        for d in rows:
            assert d["locus_id"] == "%s_%d_%d" % (
                d["chm13_chrom"], d["chm13_start"], d["chm13_end"]), d["locus_id"]
    # and the ordered sequence must be arm + element + arm
    for d in oligo_rows:
        assert d["oligo_sequence_as_ordered"] == ARM_L + d["element_sequence"] + ARM_R
        assert d["oligo_len_nt"] == len(d["oligo_sequence_as_ordered"])
        assert d["element_len_nt"] == len(d["element_sequence"])

    # --- write TSVs ---------------------------------------------------------------
    def write_tsv(path, rows):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    tsv_o = os.path.join(OUT, "supp_table_oligo_pool.oligos.tsv")
    tsv_l = os.path.join(OUT, "supp_table_oligo_pool.loci.tsv")
    write_tsv(tsv_o, oligo_rows)
    write_tsv(tsv_l, locus_rows)

    # --- workbook -----------------------------------------------------------------
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font
    from openpyxl.utils import get_column_letter

    COLDEF = [
        ("oligo_id", "Name of the oligo as submitted to Twist Bioscience: locus, driver id, allele role, source haplotype."),
        ("locus_id", "FIRE peak the element was taken from, named chrom_start_end in CHM13 v2.0."),
        ("coordinate_assembly", "CHM13 v2.0 for 2,498 loci. Three peaks were called on an HG002 paternal contig that has no CHM13 equivalent, and their coordinates are on that contig."),
        ("chm13_chrom / chm13_start / chm13_end", "Position of the FIRE peak in CHM13 v2.0, 0-based half-open (BED convention), as encoded in locus_id. Element lengths differ between haplotypes by indels, so an individual element is not always exactly this wide."),
        ("hg38_chrom / hg38_start / hg38_end / hg38_strand", "Projection of the same element onto GRCh38 by alignment of the element plus flanks; 'unplaced' where the flanks gave no confident single hit (17 loci). Analyses use the CHM13 coordinates."),
        ("n_alleles_at_locus", "2 or 4. Four where the two haplotypes also differ outside the driver variant, so each background was ordered with and without the variant."),
        ("allele_role", "driver_bg_with, driver_bg_without, outgroup_bg_with or outgroup_bg_without: which haplotype background the element came from and whether it carries the driver variant."),
        ("allele_description", "allele_role in words."),
        ("background", "driver or outgroup: the HPRC haplotype clade the background sequence came from."),
        ("carries_driver_variant", "Whether this element carries the candidate driver variant."),
        ("allele_type", "natural = the element as it occurs in the source haplotype; synthetic = the same background with the driver variant added or removed in silico (four-allele loci only)."),
        ("source_haplotype", "HPRC sample and haplotype the background sequence was taken from."),
        ("driver_id", "Candidate driver variant at the locus (d1, d2, ...)."),
        ("driver_edit", "The edit applied to make a synthetic allele; empty for natural alleles."),
        ("element_len_nt", "Length of the genomic element, excluding the homology arms (96-294 nt)."),
        ("element_gc", "GC fraction of the element."),
        ("element_max_homopolymer_nt", "Longest single-base run in the element; elements with a run of 14 nt or more were excluded at design."),
        ("oligo_len_nt", "Length of the ordered oligo, element plus the two 28-bp homology arms (152-350 nt)."),
        ("hprc_driver_beta", "Effect of the driver variant on FIRE peak accessibility estimated across the 39 HPRC Fiber-seq samples; the same value for every allele of a locus."),
        ("hprc_clade_fire_fraction", "Fraction of HPRC fibers with a FIRE element at this locus, averaged over the haplotypes of this allele's clade."),
        ("hprc_clade_n_haplotypes", "Number of HPRC haplotypes in this allele's clade."),
        ("qc_paralog_blocklisted", "Set where the element could not be told apart from another library element by alignment; these loci were excluded from the analyses."),
        ("qc_low_comparable", "Set where the two alleles of the locus are hard to compare directly (large length or sequence difference)."),
        ("element_sequence", "Genomic element sequence as designed, 5' to 3', without the homology arms."),
        ("oligo_sequence_as_ordered", "Full synthesized sequence: 5' arm GCTTACTTAGATCGCAGATCTCGAGCCC, element, 3' arm CGGCCAGTTAGGCCAGAGAAATGTTCTG, for insertion into pGL4.11c_SV40."),
    ]

    wb = Workbook()
    ws = wb.active
    ws.title = "README"
    bold = Font(bold=True)
    wrap = Alignment(wrap_text=True, vertical="top")

    readme = [
        ("Supplementary Table X. Plasmid Fiber-seq oligo library design.", None),
        ("", None),
        ("The oligo pool (Twist Bioscience) comprised 6,000 oligos of 152-350 nt (mean 254 nt) across "
         "2,501 loci: 2,002 loci with two alleles and 499 with four. Each oligo is a genomic element "
         "from one HPRC haplotype, flanked by 28-bp homology arms for insertion into pGL4.11c_SV40.", None),
        ("", None),
        ("Sheets", None),
        ("Oligos", "One row per ordered oligo (6,000). Element sequence, ordered sequence, allele role and CHM13 coordinates."),
        ("Loci", "One row per locus (2,501). Coordinates, number of alleles and the HPRC effect estimate."),
        ("", None),
        ("Library composition", None),
        ("Oligos ordered", 6000),
        ("Loci", 2501),
        ("Loci with two alleles", 2002),
        ("Loci with four alleles", 499),
        ("Natural alleles", sum(1 for d in oligo_rows if d["allele_type"] == "natural")),
        ("Synthetic alleles (four-allele loci)", sum(1 for d in oligo_rows if d["allele_type"] == "synthetic")),
        ("Oligo length, nt", "152-350 (mean %.0f)" % (sum(lens) / len(lens))),
        ("Element length, nt", "%d-%d (mean %.0f)" % (
            min(d["element_len_nt"] for d in oligo_rows),
            max(d["element_len_nt"] for d in oligo_rows),
            sum(d["element_len_nt"] for d in oligo_rows) / len(oligo_rows))),
        ("Loci placed in GRCh38", "%d of 2501" % sum(1 for d in locus_rows if d["hg38_chrom"] != "unplaced")),
        ("", None),
        ("Notes", None),
        ("Coordinates", "Loci are named and given in CHM13 v2.0, 0-based half-open; see coordinate_assembly for "
                        "the three loci on an HG002 paternal contig instead. GRCh38 positions are a projection "
                        "for reference only, and 17 loci have no confident one; all analyses use the locus as named."),
        ("Coordinate flags (Loci sheet)", "chm13_unplaced marks 13 loci whose element could not be re-placed in "
                                          "CHM13 itself, so their peak coordinates are nominal; peak_not_chm13 "
                                          "marks the three HG002 paternal-contig loci."),
        ("Four of the 2,501 loci", "lack a natural allele pair (all on chr19 and paralog-blocklisted): they carry "
                                   "one natural allele plus a synthetic one, or two synthetic ones. This is why the "
                                   "per-role counts are 2,498 / 501 / 502 / 2,499 rather than 2,501 / 499 / 499 / 2,501."),
        ("Backbone", "pGL4.11c_SV40, linearized at the unique NotI site for PacBio library preparation."),
    ]
    for i, (a, b) in enumerate(readme, start=1):
        ws.cell(i, 1, a)
        if b is not None:
            ws.cell(i, 2, b)
    for r in (1, 5, 9, 21):
        ws.cell(r, 1).font = bold
    ws.column_dimensions["A"].width = 42
    ws.column_dimensions["B"].width = 100
    for row in ws.iter_rows(min_col=2, max_col=2):
        for c in row:
            c.alignment = wrap
    ws.cell(3, 1).alignment = wrap

    r0 = len(readme) + 2
    ws.cell(r0, 1, "Column definitions (Oligos sheet)").font = bold
    for i, (col, desc) in enumerate(COLDEF, start=r0 + 1):
        ws.cell(i, 1, col)
        ws.cell(i, 2, desc).alignment = wrap

    for title, rows in (("Oligos", oligo_rows), ("Loci", locus_rows)):
        s = wb.create_sheet(title)
        head = list(rows[0])
        s.append(head)
        for d in rows:
            s.append([d[k] for k in head])
        for c in s[1]:
            c.font = bold
        s.freeze_panes = "A2"
        for j, k in enumerate(head, start=1):
            w = 46 if "sequence" in k else min(max(len(k) + 2, 10), 30)
            s.column_dimensions[get_column_letter(j)].width = w

    xlsx = os.path.join(OUT, "supp_table_oligo_pool.xlsx")
    wb.save(xlsx)

    # --- provenance ---------------------------------------------------------------
    inputs = ["output/twist_order_pool.csv", "output/oligo_name_map.tsv",
              "output/refs/locus_map.tsv", "output/realign/refs/inserts.fa",
              "output/realign/refs/allele_index.tsv", "output/hek293t/locus_hg38.tsv",
              "plasmid_constructs_ge50bp.tsv"]
    with open(os.path.join(OUT, "supp_table_oligo_pool.input_md5.txt"), "w") as fh:
        for rel in inputs:
            fh.write("%s  %s\n" % (md5(p(rel)), rel))

    print("oligos %d  loci %d  two-allele %d  four-allele %d" % (
        len(oligo_rows), len(locus_rows),
        sum(1 for d in locus_rows if d["n_alleles"] == 2),
        sum(1 for d in locus_rows if d["n_alleles"] == 4)))
    print("oligo len %d-%d mean %.1f; element len %d-%d mean %.1f" % (
        min(lens), max(lens), sum(lens) / len(lens),
        min(d["element_len_nt"] for d in oligo_rows),
        max(d["element_len_nt"] for d in oligo_rows),
        sum(d["element_len_nt"] for d in oligo_rows) / len(oligo_rows)))
    print("loci where the CHM13 peak span equals an allele element length: %d of %d"
          % (span_matches, len(chm13)))
    print("hg38 unplaced loci: %d" % sum(1 for d in locus_rows if d["hg38_chrom"] == "unplaced"))
    for f in (tsv_o, tsv_l, xlsx):
        print("wrote %s (%.1f MB)" % (f, os.path.getsize(f) / 1e6))
    return 0


if __name__ == "__main__":
    sys.exit(main())
