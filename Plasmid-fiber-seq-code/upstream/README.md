# Upstream: from reads to the data tables

These are copies, as run, of the scripts that turned the sequencing data into the tables in
`main_figure/data/`, `supplementary_figure/data/` and `locus_figures/data/`, and the design files into the
supplementary table in `supplementary_table/` (two comments naming a journal were removed). They are here so every step can be read. They will not run
outside the lab's cluster: paths point to the original project folders, and the inputs are BAM files (see
"Raw data" in the main README). Script headers describe each script's inputs, outputs and rules. They also refer to
the project's analysis log, which is not included here.

The statistics shown in the figures are recomputed from the shipped tables by `main_figure/statistics.py` and
`supplementary_figure/statistics.py`. Their per-peak calls were checked row for row against the outputs of the
scripts below.

| Step | Scripts | Makes |
|---|---|---|
| 1. Reads and alignment | `stage0_triage.py`, `extract_host_reads.py` split plasmid from host-genome reads; `build_allele_refs.py`, `extract_plasmid_reads.py`, `realign.sbatch` (pbmm2, fibertools FIRE), `assign.py`, `tag_bam.py` align each plasmid read to the designed alleles and assign it a peak, allele and structure; `config.py` holds the design thresholds | plasmid BAM with per-read allele, nucleosome, MSP and FIRE calls |
| 2. Read and peak tables | `per_read_m6a.py`, `window_features.py` (per-read m6A and FIRE over the insert); `s1_2`–`s1_6` (design table with HPRC genomic FIRE per haplotype clade, allele index, read filters); `s3_2_locus_table.py` (per-allele read counts after filters); `s4_1_stats.py` (allelic Fisher test) | `peaks.tsv` (plasmid and genomic columns), `four_allele_peaks.tsv` |
| 3. Accessibility calls | `s4_paired_counts.py` (insert vs backbone FIRE on the same read), `s5_accessibility_calls.py` (McNemar, BH), `s9_panel_b_two_categories.py` (informative peaks) | McNemar columns of `peaks.tsv` |
| 4. Example loci (Fig. 4d, e) | `s13_example_plasmid_maps.py` (plasmid profiles, four alleles), `s57_exact_haplotype_genomic.py` (HPRC reads carrying the exact haplotype sequence), `tf_footprints.py` (FiberHMM footprints, 20–60 bp), with helpers `s12`, `s41`, `locus_view.py`; `s117_outlier_locus_panels.py` cut both to the plotted window (it also imports drawing modules not copied here) | `example_loci_tracks.tsv`, `example_loci_variants.tsv` |
| 5. HEK293T (Supp. b–e) | `s19_hek_genotype.py` (which library alleles each HEK293T read carries), `s20_hek_fire_readout.py` (FIRE per read), `s25_hek_natural_pair.py` (natural-allele reads per peak) | `hek293t_loci.tsv` |
| 6. Motifs and TF footprints (Supp. h, i) | `motif_db.py` (HOCOMOCO v14, JASPAR 2026), `s23_motif_screen.py` (FIMO on both alleles), `s60_fp_select_reads.py` + `s61_fp_call.sbatch` (FiberHMM 2.12.0), `s62_fp_motif_sites.py` (one motif site per peak, CTCF first), `s63_fp_occupancy.py` (footprint reads per site and allele), `s78_fp_figure_by_direction.py` (the 439 peaks shown) | `motif_footprint_peaks.tsv` |
| 7. Library optimisation (Supp. a) | `sv40_full_length_enrichment.py`, `sv40_chromatin_distribution.py` (per-construct full-length reads and nucleosome counts, PS01778 / PS01779), `s139_supp_panel_a_library_prep.py` (read counts per construct, PlasmidSafe digests; it also imports a page-layout module not copied here) | `library_*.tsv` |
| 8. Export | `export_main_tables.py`, `export_supp_tables.py`, `export_locus_tables.py`: select and rename the columns used, check them against their sources | the shipped tables |
| 9. XL9 and LTR13 locus figures | XL9: `s138_xl9_cooccupancy.py` (CTCF / NFI binding call of each molecule from the FiberHMM footprints of step 6; co-binding odds ratio), `s140_xl9_cooccupancy_stack.py` (molecule intervals and plotting order), `s143_supp_xl9_nfi_cobinding.py` (the single-molecule figure), `s113_xl9_nondriver_motif_gain.py` (the NFI motif created by the non-driver haplotype). LTR13: `s109_ltr13_plasmid_profiles.py` (plasmid profiles of the LTR13 construct, PS01779), `s110_ltr13_motifs.py` (motif scan), `s114_ltr13_genomic_profiles.py` (HPRC reads re-aligned to an assembly contig holding the non-reference insertion). `s112_locus_panels_master_style.py` cut the LTR13 profiles and the XL9 profiles of step 4 to the plotted windows; it imports drawing and haplotype-tool modules not copied here | `locus_figures/data/*.tsv` |
| 10. Oligo library table | `s_oligo_pool.py`: builds the supplementary table from the order file as submitted and the design tables (no sequencing data). It is the only script here that needs none of the reads | `supplementary_table/oligo_pool.*` |
