# Supplementary table: the designed oligo library

The oligo pool as submitted to Twist Bioscience: 6,000 oligos of 152–350 nt (mean 254 nt) across 2,501 FIRE peaks,
2,002 with two alleles and 499 with all four. Each oligo is one genomic element taken from one HPRC haplotype
(96–294 nt, mean 198 nt), flanked by two 28-bp homology arms (`GCTTACTTAGATCGCAGATCTCGAGCCC` and
`CGGCCAGTTAGGCCAGAGAAATGTTCTG`) for insertion into pGL4.11c_SV40.

This is design information only: nothing in it is derived from the sequencing data.

| File | Content |
|---|---|
| `oligo_pool.xlsx` | the table as submitted: a README sheet with the column definitions, `Oligos` (6,000 rows) and `Loci` (2,501 rows) |
| `oligo_pool.oligos.tsv` | the `Oligos` sheet, 30 columns |
| `oligo_pool.loci.tsv` | the `Loci` sheet, 19 columns |

Composition: 4,997 natural alleles and 1,003 synthetic ones; by role, 2,498 `driver_bg_with`, 2,499
`outgroup_bg_without`, 501 `driver_bg_without` and 502 `outgroup_bg_with`. (Four of the 2,501 loci, all on chr19 and
all paralog-blocklisted, have no natural allele pair, which is why the counts are not 2,501 / 2,501 / 499 / 499.)

## Oligos sheet

| Column | Content |
|---|---|
| `oligo_id` | the name submitted with the order, `<chr>_<pos>_d<n>_<role code>_<HPRC sample>_<haplotype>`; the same contig name as in `../references/PS01892_main_library/` |
| `locus_id` | the FIRE peak the element came from, `chrom_start_end` in CHM13 v2.0 |
| `coordinate_assembly`, `chm13_chrom`, `chm13_start`, `chm13_end` | peak position, 0-based half-open, as encoded in `locus_id`. CHM13 v2.0 for 2,498 loci; 3 peaks were called on an HG002 paternal contig with no CHM13 equivalent and are given on that contig. Elements differ in length between haplotypes by indels, so one element is not always exactly this wide. |
| `hg38_chrom`, `hg38_start`, `hg38_end`, `hg38_strand` | the same element projected onto GRCh38 by aligning it with its flanks, for reference only; `unplaced` where the flanks gave no confident single hit (17 loci). The analyses use the CHM13 coordinates. |
| `n_alleles_at_locus` | 2, or 4 where the two haplotypes also differ outside the driver variant, so each background was ordered with and without it |
| `allele_role`, `allele_description`, `background`, `carries_driver_variant`, `allele_type` | which haplotype background the element came from, whether it carries the candidate driver variant, and whether the allele is natural or synthetic (the background with the variant added or removed in silico) |
| `source_haplotype` | the HPRC sample and haplotype the background was taken from |
| `driver_id`, `driver_edit` | the candidate driver variant at the locus, and the edit made for a synthetic allele (empty for natural ones) |
| `element_len_nt`, `element_gc`, `element_max_homopolymer_nt`, `oligo_len_nt` | element length, GC fraction and longest single-base run, and the length of the ordered oligo. Elements with a run of 14 nt or more were dropped at design. |
| `hprc_driver_beta`, `hprc_clade_fire_fraction`, `hprc_clade_n_haplotypes` | the HPRC side of the design: the variant's estimated effect on peak accessibility across the 39 HPRC Fiber-seq samples (one value per locus), the mean share of HPRC fibers with a FIRE element at the locus in this allele's haplotype clade, and the number of haplotypes in that clade |
| `qc_paralog_blocklisted`, `qc_low_comparable` | the two filters used in the analyses: the element could not be told apart from another library element by alignment (21 loci), and the two alleles of the locus are hard to compare directly (a large length or sequence difference) |
| `element_sequence`, `oligo_sequence_as_ordered` | the element 5′ to 3′, and arm + element + arm as synthesized |

## Loci sheet

One row per locus: the same coordinates and HPRC columns, plus `chm13_len_nt`, `n_alleles`, `alleles_present`,
`n_variants_at_locus` (variants separating the two haplotypes over the element), `element_len_range_nt`,
`coordinate_flags` and `hg38_projection_flags`.

`coordinate_flags` marks the loci whose coordinates are nominal: `chm13_unplaced` for 13 whose element could not be
re-placed in CHM13 itself, `peak_not_chm13` for the 3 on the HG002 paternal contig. `hg38_projection_flags` records
why a projection is weak or missing (a rival secondary alignment, no haplotype equal to GRCh38, an off-target hit of
the element core).

## Relation to the rest of this folder

`element_sequence` is the same sequence, under the same name, as in `../references/PS01892_main_library/inserts.fa`,
and the two QC columns are the `blocklisted` and `low_comparable` flags of `allele_index.tsv` there (checked row for
row). This table covers all 2,501 designed loci; the figures analyse the 2,179 that passed the read and locus
filters (`../main_figure/data/peaks.tsv`).

Built by `../upstream/10_oligo_pool_table/s_oligo_pool.py` from the order file and the design tables, which are not
in this repository. That script checks every oligo against each source and that each row's coordinates rebuild its
own `locus_id`.
