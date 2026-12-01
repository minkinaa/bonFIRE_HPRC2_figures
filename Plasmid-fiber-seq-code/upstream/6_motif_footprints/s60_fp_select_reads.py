#!/usr/bin/env python3
"""Motif x footprint analysis, step 1: the reads FiberHMM will be run on.

Reads = the frozen plasmid core filter (as Figure A / s4_paired_counts.py): xt == assigned (status), xs in
{full_intact, full_defect, partial_insert}, whole-read m6A/AT 0.02-0.3 (jasmine ML >= 125; plasmid.reads.tsv.gz),
primary alignments only. Alleles = every allele (2 or 4) of the peaks in the group: 'informative' = the 718 informative peaks
(panel_b_source.tsv in_scatter); 'not_informative' = the other 1,461 analysed peaks (added 2026-11-10).
Output output/plasmid_background/motif_footprint/reads.<group>.bam (+ .bai), select_counts[.<group>].tsv
Usage: s60_fp_select_reads.py [group] [max_reads_per_contig]   (the optional cap is for benchmarking only)
"""
import sys
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/plasmid_background/motif_footprint"
BAM = ROOT / "output/realign/plasmid.alleles.fire.bam"
LO, HI = 0.02, 0.3
KEEP_XS = ["full_intact", "full_defect", "partial_insert"]


def main() -> int:
    group = sys.argv[1] if len(sys.argv) > 1 else "informative"
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else None
    OUT.mkdir(parents=True, exist_ok=True)
    pb = pd.read_csv(ROOT / "output/plasmid_background/panel_b_two_categories/panel_b_source.tsv", sep="\t")
    inf = set(pb.locus[pb.in_scatter]) if group == "informative" else set(pb.locus[~pb.in_scatter])
    assert len(inf) == {"informative": 718, "not_informative": 1461}[group]
    ix = pd.read_csv(ROOT / "output/realign/refs/allele_index.tsv", sep="\t")
    contigs = ix.contig[ix.peak_id.isin(inf)].tolist()
    m6 = pd.read_csv(ROOT / "output/qc/m6a/plasmid.reads.tsv.gz", sep="\t", keep_default_na=False,
                     usecols=["read_name", "n_at", "n_m6a", "structure", "status"])
    m6 = m6[(m6.status == "assigned") & m6.structure.isin(KEEP_XS)]
    keep = frozenset(m6.read_name[(m6.n_m6a / m6.n_at).between(LO, HI)])
    del m6
    tag = f".cap{cap}" if cap else ""
    out_bam = OUT / f"reads.{group}{tag}.bam"
    rows = []
    with pysam.AlignmentFile(BAM) as f, pysam.AlignmentFile(out_bam, "wb", template=f) as o:
        for ct in contigs:
            n_all = n_keep = 0
            for r in f.fetch(ct):
                if r.flag & 0x904:
                    continue
                n_all += 1
                if r.query_name in keep and (cap is None or n_keep < cap):
                    o.write(r)
                    n_keep += 1
            rows.append((ct, n_all, n_keep))
    pysam.index(str(out_bam))
    c = pd.DataFrame(rows, columns=["contig", "primary_reads", "kept_reads"])
    if not cap:
        c.to_csv(OUT / ("select_counts.tsv" if group == "informative" else f"select_counts.{group}.tsv"), sep="\t",
                 index=False)
    print(f"contigs {len(c)}; primary reads {c.primary_reads.sum():,}; kept {c.kept_reads.sum():,}; "
          f"median kept per contig {c.kept_reads.median():.0f}; contigs with 0 kept {(c.kept_reads == 0).sum()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
