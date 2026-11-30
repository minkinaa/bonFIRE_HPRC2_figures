#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Individual-variant haplotype-specific expression (no cis-set aggregation)
#
# Test unit:
# BED interval x heterozygous variant x protein-coding gene. All phased
# heterozygous variants are included, not only nominated driver variants;
# variants in overlapping BED intervals are evaluated for each interval.
#
# Analysis: paired two-sided Student's t-tests on Pigeon gene-level CPM,
# followed by BH correction across all variant-gene tests (FDR < 0.05).
# There is NO five-paired-donor filter in the source analysis: tests require
# at least two paired observations and nonzero variance.
#
# Outputs: the variant_paired, variant_support and variant_stats TSV files
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(janitor)
  library(readr)
  library(stringr)
})

# ---- Input/output configuration ----------------------------------------------
input_dir <- "."
snps_file <- file.path(input_dir, "target_snps.phased_ref_alt_hets.tsv")
driver_bed <- file.path(input_dir, "variants.driver.hg38.bed")
genes_file <- file.path(input_dir, "ranges.genes_tss.500kb.tsv")
expression_file <- "matrix_gene_nofilter.tsv"
output_dir <- input_dir

fdr_threshold <- 0.05

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
for (path in c(snps_file, driver_bed, genes_file, expression_file)) {
  if (!file.exists(path)) stop("Missing input: ", path)
}

# ---- Phased variants and driver-variant IDs ----------------------------------

snps <- read_tsv(snps_file, show_col_types = FALSE) %>%
  clean_names() %>%
  rename(parent_snarl = ps)  # 'ps' denotes parent_snarl, not a phase block.

# Same multi-allelic variant-ID construction.
variants_clean <- read_tsv(
  driver_bed,
  col_names = c('chrom', 'start', 'end', 'name', 'is_driver',
                'beta', 'n_carriers', 'peak_id', 'base'),
  show_col_types = FALSE
) %>%
  separate(name, into = c('peak', 'identifier', 'base_change'),
           sep = ':', remove = FALSE) %>%
  mutate(
    variant_id = paste0(chrom, ':', end, ':', base_change),
    ref_base = str_extract(base_change, '^[^>]+'),
    alt = str_remove(base_change, '^[^>]+>')
  ) %>%
  separate_rows(alt, sep = ',') %>%
  mutate(
    base_change = paste0(ref_base, '>', alt),
    name = paste(peak, identifier, base_change, sep = ':'),
    variant_id = paste0(str_remove(variant_id, '[^:]+$'), base_change)
  ) %>%
  select(-ref_base, -alt)

snps2 <- snps %>%
  mutate(
    driver_variant = variant_id %in% variants_clean$variant_id,
    interval_set = str_extract(str_to_lower(bed_id), 'driver|control'),
    alt_hap = case_when(
      gt == '1|0' ~ 'hap1',
      gt == '0|1' ~ 'hap2',
      TRUE ~ NA_character_
    ),
    ref_hap = case_when(
      alt_hap == 'hap1' ~ 'hap2',
      alt_hap == 'hap2' ~ 'hap1',
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(alt_hap))

# ---- Pigeon expression and nearby protein-coding genes ------------------------

expr2 <- read_tsv(expression_file, show_col_types = FALSE) %>%
  filter(method == 'pigeon') %>%
  transmute(
    expr_sample = paste0(sample, '_', hap),
    gene_name = gene_id,
    count = reads,
    cpm = cpm,
    n_isoforms = n_isoforms
  ) %>%
  distinct()

genes <- read_tsv(genes_file, show_col_types = FALSE) %>%
  clean_names() %>%
  filter(gene_type == 'protein_coding') %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id, gene_name) %>%
  mutate(n_gene_ids_for_name = n_distinct(gene_id)) %>%
  slice_min(order_by = abs_tss_distance, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id) %>%
  mutate(
    min_abs_tss_distance = min(abs_tss_distance, na.rm = TRUE),
    is_closest_tss = abs_tss_distance == min_abs_tss_distance
  ) %>%
  ungroup()

closest_genes <- genes %>%
  filter(is_closest_tss) %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id) %>%
  summarise(
    closest_gene = paste(sort(unique(gene_name)), collapse = ','),
    closest_tss_distance = first(min_abs_tss_distance),
    .groups = 'drop'
  )

genes <- genes %>%
  left_join(
    closest_genes,
    by = c('bed_chrom', 'bed_start', 'bed_end', 'bed_id')
  )

# ---- Per-variant carriers and paired haplotype expression ---------------------

variant_by_sample <- snps2 %>%
  filter(interval_set %in% c('driver', 'control'), !is.na(variant_id)) %>%
  distinct(
    bed_chrom, bed_start, bed_end, bed_id, interval_set,
    sample, variant_id, alt_hap, ref_hap, .keep_all = TRUE
  )

# Preserve the original phase-consistency check.
phase_conflicts <- variant_by_sample %>%
  count(bed_id, sample, variant_id, name = 'n_phase_records') %>%
  filter(n_phase_records > 1)
if (nrow(phase_conflicts) > 0) {
  stop('Conflicting phased records for a sample/variant/interval; inspect phase_conflicts.')
}

variant_support <- variant_by_sample %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id, interval_set, variant_id) %>%
  summarise(
    driver_variant = any(driver_variant %in% TRUE),
    n_carriers = n_distinct(sample),
    carrier_samples = paste(sort(unique(sample)), collapse = ','),
    .groups = 'drop'
  )

variant_by_sample <- variant_by_sample %>%
  select(-driver_variant, -any_of(c('n_carriers', 'carrier_samples'))) %>%
  left_join(
    variant_support,
    by = c('bed_chrom', 'bed_start', 'bed_end', 'bed_id',
           'interval_set', 'variant_id'),
    relationship = 'many-to-one'
  )

variant_genes <- variant_by_sample %>%
  inner_join(
    genes,
    by = c('bed_chrom', 'bed_start', 'bed_end', 'bed_id'),
    relationship = 'many-to-many'
  ) %>%
  mutate(
    alt_expr_sample = paste0(sample, '_', alt_hap),
    ref_expr_sample = paste0(sample, '_', ref_hap)
  )

ase_variant_paired <- variant_genes %>%
  inner_join(
    expr2 %>% rename(
      alt_expr_sample = expr_sample,
      count_alt = count, cpm_alt = cpm, n_isoforms_alt = n_isoforms
    ),
    by = c('alt_expr_sample', 'gene_name'),
    relationship = 'many-to-one'
  ) %>%
  inner_join(
    expr2 %>% rename(
      ref_expr_sample = expr_sample,
      count_ref = count, cpm_ref = cpm, n_isoforms_ref = n_isoforms
    ),
    by = c('ref_expr_sample', 'gene_name'),
    relationship = 'many-to-one'
  ) %>%
  mutate(
    delta_count = count_alt - count_ref,
    delta_cpm = cpm_alt - cpm_ref,
    delta_percent = if_else(
      cpm_ref > 0, 100 * (cpm_alt - cpm_ref) / cpm_ref, NA_real_
    ),
    log2_alt_ref = log2((cpm_alt + 0.01) / (cpm_ref + 0.01))
  )

# ---- Paired t-tests per interval x variant x gene and BH correction -----------

ase_variant_stats <- ase_variant_paired %>%
  group_by(bed_id, variant_id, gene_name, gene_id) %>%
  summarise(
    bed_chrom = first(bed_chrom),
    bed_start = first(bed_start),
    bed_end = first(bed_end),
    interval_set = first(interval_set),
    pos = first(pos),
    driver_variant = any(driver_variant %in% TRUE),
    n_carriers = first(n_carriers),
    carrier_samples = first(carrier_samples),
    n_pairs = n_distinct(sample),
    missing_pair_samples = paste(
      setdiff(str_split(first(carrier_samples), '\\s*,\\s*')[[1]],
              unique(sample)), collapse = ','
    ),
    strand = first(strand),
    tss = first(tss),
    genomic_signed_distance = first(genomic_signed_distance),
    strand_signed_distance = first(strand_signed_distance),
    abs_tss_distance = first(abs_tss_distance),
    tss_relation = first(tss_relation),
    is_closest_tss = first(is_closest_tss),
    closest_gene = first(closest_gene),
    closest_tss_distance = first(closest_tss_distance),
    mean_ref_cpm = mean(cpm_ref, na.rm = TRUE),
    mean_alt_cpm = mean(cpm_alt, na.rm = TRUE),
    mean_delta_cpm = mean(delta_cpm, na.rm = TRUE),
    median_delta_cpm = median(delta_cpm, na.rm = TRUE),
    mean_delta_percent = mean(delta_percent, na.rm = TRUE),
    median_log2_alt_ref = median(log2_alt_ref, na.rm = TRUE),
    mean_log2_alt_ref = mean(log2_alt_ref, na.rm = TRUE),
    p_value = if (
      n_distinct(sample) >= 2 &&
      sum(is.finite(delta_cpm)) >= 2 &&
      is.finite(sd(delta_cpm, na.rm = TRUE)) &&
      sd(delta_cpm, na.rm = TRUE) > 0
    ) {
      t.test(cpm_alt, cpm_ref, paired = TRUE,
             alternative = 'two.sided')$p.value
    } else {
      NA_real_
    },
    .groups = 'drop'
  ) %>%
  # Intentionally no n_pairs >= 5 filter (matches the uploaded script).
  mutate(
    distance_tss_kb = strand_signed_distance / 1000,
    abs_distance_tss_kb = abs_tss_distance / 1000,
    pair_coverage = n_pairs / n_carriers
  ) %>%
  mutate(
    fdr = p.adjust(p_value, method = 'BH'),
    association = case_when(
      !is.na(fdr) & fdr < fdr_threshold & mean_delta_cpm > 0 ~ 'positive',
      !is.na(fdr) & fdr < fdr_threshold & mean_delta_cpm < 0 ~ 'negative',
      TRUE ~ 'not_significant'
    )
  )

# ---- Outputs: original three TSV files ---------------------------------------
write_tsv(
  ase_variant_paired,
  file.path(output_dir, 'individual_ase_variant_paired_unfiltered.tsv'),
  na = 'NA'
)
write_tsv(
  variant_support,
  file.path(output_dir, 'individual_variant_support_unfiltered.tsv'),
  na = 'NA'
)
write_tsv(
  ase_variant_stats,
  file.path(output_dir, 'individual_ase_variant_stats_unfiltered.tsv'),
  na = 'NA'
)
