#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Fig. 3i-j: cis-set haplotype-specific expression (HPRC Kinnex / Pigeon)
#
# Reproduces the original analysis and publication PDFs.
#
# Analysis:
#   1. Build phased cis sets within each peak and donor.
#   2. For driver peaks, require the cis set to contain a nominated driver allele.
#   3. Test gene-level haplotype CPM with two-sided paired Student's t-tests;
#      require >=5 paired donors per cis-set / gene comparison.
#   4. Retain the cis set with the most paired measurements per peak.
#   5. Apply BH FDR (<0.05) across the retained cis-set / gene tests.
#   6. Compare driver and control peak fractions (two-sided Fisher's exact test)
#      and cumulative distances up to 500 kb (log-rank test).
#
# Run from the directory containing the SNP and gene-range inputs, or adjust
# the paths below. Requires R packages: dplyr, tidyr, ggplot2, janitor, readr,
# stringr, gridExtra, survival, scales.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(stringr)
  library(gridExtra)
  library(survival)
})

# ---- Input/output configuration ------------------------------------------------
input_dir <- "."
snps_file <- file.path(input_dir, "target_snps.phased_ref_alt_hets.tsv")
driver_bed <- file.path(input_dir, "variants.driver.hg38.bed")
genes_file <- file.path(input_dir, "ranges.genes_tss.500kb.tsv")
expression_file <- "matrix_gene_nofilter.tsv"
output_dir <- "out"

min_pairs <- 5L
fdr_threshold <- 0.05
max_distance_bp <- 500000

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
for (path in c(snps_file, driver_bed, genes_file, expression_file)) {
  if (!file.exists(path)) stop("Missing input: ", path)
}

# ---- Phased variants and reference gene distances ------------------------------
# ps in the SNP file is parent_snarl, not a phase-block ID.
snps <- read_tsv(snps_file, show_col_types = FALSE) %>%
  janitor::clean_names() %>%
  rename(parent_snarl = ps)

variants <- read_tsv(
  driver_bed,
  col_names = c("chrom", "start", "end", "name", "is_driver",
                "beta", "n_carriers", "peak_id", "base"),
  show_col_types = FALSE
)

# Preserve the original driver-variant matching convention, including
# decomposition of multiallelic ALT strings.
driver_variant_ids <- variants %>%
  separate(name, into = c("peak", "identifier", "base_change"),
           sep = ":", remove = FALSE) %>%
  mutate(
    ref_base = str_extract(base_change, "^[^>]+"),
    alt = str_remove(base_change, "^[^>]+>")
  ) %>%
  separate_rows(alt, sep = ",") %>%
  transmute(variant_id = paste0(chrom, ":", end, ":", ref_base, ">", alt)) %>%
  pull(variant_id)

snps <- snps %>%
  mutate(
    driver_variant = variant_id %in% driver_variant_ids,
    interval_set = str_extract(str_to_lower(bed_id), "driver|control"),
    alt_hap = case_when(
      gt == "1|0" ~ "hap1",
      gt == "0|1" ~ "hap2",
      TRUE ~ NA_character_
    ),
    ref_hap = case_when(
      alt_hap == "hap1" ~ "hap2",
      alt_hap == "hap2" ~ "hap1",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(alt_hap))

# The expression matrix.
expr2 <- read_tsv(expression_file, show_col_types = FALSE) %>%
  filter(method == "pigeon") %>%
  transmute(
    expr_sample = paste0(sample, "_", hap),
    gene_name = gene_id,
    count = reads,
    cpm = cpm,
    n_isoforms = n_isoforms
  ) %>%
  distinct()

# The joins require exactly one row per donor/haplotype/gene.
# Check uniqueness before dropping fields not used in the paired t-test.
if (anyDuplicated(expr2[c("expr_sample", "gene_name")])) {
  stop("Expression matrix contains conflicting rows for the same donor/haplotype/gene")
}
expr2 <- select(expr2, expr_sample, gene_name, cpm)

# Keep one gene ID per (peak, gene name), choosing the nearest TSS as in the
# original analysis. Additional closest-gene annotations are not required.
genes <- read_tsv(genes_file, show_col_types = FALSE) %>%
  janitor::clean_names() %>%
  filter(gene_type == "protein_coding") %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id, gene_name) %>%
  slice_min(order_by = abs_tss_distance, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(bed_chrom, bed_start, bed_end, bed_id, gene_name,
         gene_id, abs_tss_distance)

# ---- Cis sets -------------------------------------------------------------------
# Exact phased variant combinations are defined separately per peak and donor.
# For driver peaks, require a nominated driver variant within the cis set.
cis_by_sample <- snps %>%
  distinct(bed_chrom, bed_start, bed_end, bed_id, interval_set,
           sample, alt_hap, ref_hap, pos, variant_id, driver_variant,
           .keep_all = TRUE) %>%
  arrange(bed_chrom, bed_start, bed_end, bed_id, sample, alt_hap, pos) %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id, interval_set,
           sample, alt_hap, ref_hap) %>%
  summarise(
    n_variants_in_cis_set = n_distinct(variant_id),
    variant_set = paste(unique(variant_id), collapse = ";"),
    position_set = paste(unique(pos), collapse = ";"),
    has_driver_variant = any(driver_variant == TRUE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(interval_set != "driver" | has_driver_variant) %>%
  select(-has_driver_variant)

cis_set_lookup <- cis_by_sample %>%
  distinct(bed_chrom, bed_start, bed_end, bed_id,
           n_variants_in_cis_set, variant_set, position_set) %>%
  arrange(bed_chrom, bed_start, bed_end, bed_id,
          desc(n_variants_in_cis_set), variant_set) %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id) %>%
  mutate(cis_set_id = paste0(bed_id, "_cis", str_pad(row_number(), 3, pad = "0"))) %>%
  ungroup()

cis_by_sample <- cis_by_sample %>%
  left_join(
    cis_set_lookup,
    by = c("bed_chrom", "bed_start", "bed_end", "bed_id",
           "n_variants_in_cis_set", "variant_set", "position_set")
  )

cis_support <- cis_by_sample %>%
  group_by(bed_chrom, bed_start, bed_end, bed_id, cis_set_id,
           n_variants_in_cis_set, variant_set, position_set) %>%
  summarise(n_carriers = n_distinct(sample), .groups = "drop")

cis_by_sample <- cis_by_sample %>%
  left_join(
    cis_support,
    by = c("bed_chrom", "bed_start", "bed_end", "bed_id",
           "cis_set_id", "n_variants_in_cis_set", "variant_set", "position_set")
  )

# ---- Paired haplotype expression and Student's t-tests --------------------------
cis_genes <- cis_by_sample %>%
  inner_join(
    genes,
    by = c("bed_chrom", "bed_start", "bed_end", "bed_id"),
    relationship = "many-to-many"
  ) %>%
  mutate(
    alt_expr_sample = paste0(sample, "_", alt_hap),
    ref_expr_sample = paste0(sample, "_", ref_hap)
  )

ase_paired <- cis_genes %>%
  inner_join(
    expr2 %>%
      rename(alt_expr_sample = expr_sample, cpm_alt = cpm),
    by = c("alt_expr_sample", "gene_name"),
    relationship = "many-to-one"
  ) %>%
  inner_join(
    expr2 %>%
      rename(ref_expr_sample = expr_sample, cpm_ref = cpm),
    by = c("ref_expr_sample", "gene_name"),
    relationship = "many-to-one"
  ) %>%
  mutate(delta_cpm = cpm_alt - cpm_ref) %>%
  filter(n_carriers >= min_pairs)

ase_cis_stats <- ase_paired %>%
  group_by(bed_id, cis_set_id, gene_name, gene_id) %>%
  summarise(
    interval_set = first(interval_set),
    bed_chrom = first(bed_chrom),
    bed_start = first(bed_start),
    bed_end = first(bed_end),
    n_carriers = first(n_carriers),
    n_pairs = n_distinct(sample),
    abs_tss_distance = first(abs_tss_distance),
    mean_delta_cpm = mean(delta_cpm, na.rm = TRUE),
    p_value = if (n_distinct(sample) >= 2 &&
                  sd(delta_cpm, na.rm = TRUE) > 0) {
      t.test(cpm_alt, cpm_ref, paired = TRUE,
             alternative = "two.sided")$p.value
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  filter(n_pairs >= min_pairs)

# Retain ONE cis set per peak: the set whose gene tests achieved the greatest
# number of usable paired samples. This selection happens before BH correction.
best_cis_set <- ase_cis_stats %>%
  group_by(bed_id, cis_set_id) %>%
  summarise(max_n_pairs = max(n_pairs, na.rm = TRUE), .groups = "drop") %>%
  group_by(bed_id) %>%
  slice_max(order_by = max_n_pairs, n = 1, with_ties = FALSE) %>%
  ungroup()

ase_cis_stats_complete <- ase_cis_stats %>%
  semi_join(best_cis_set, by = c("bed_id", "cis_set_id")) %>%
  mutate(
    fdr = p.adjust(p_value, method = "BH"),
    association = case_when(
      !is.na(fdr) & fdr < fdr_threshold & mean_delta_cpm > 0 ~ "positive",
      !is.na(fdr) & fdr < fdr_threshold & mean_delta_cpm < 0 ~ "negative",
      TRUE ~ "not_significant"
    )
  )

# Reproducible gene-level paired tests
write_tsv(
  ase_cis_stats_complete,
  file.path(output_dir, "ase_cis_stats_complete.tsv"),
  na = "NA"
)

# ---- Peak-level ASE status and nearest significant-gene distance ---------------
# Exactly one selected cis set per peak. Count a peak as significant if any
# nearby tested gene has FDR < 0.05.
peak_ase <- ase_cis_stats_complete %>%
  group_by(interval_set, bed_id, bed_chrom, bed_start, bed_end) %>%
  summarise(
    n_sig_genes = n_distinct(gene_id[association != "not_significant"]),
    closest_sig_ase_abs_tss_distance = {
      sig_distances <- abs_tss_distance[association != "not_significant"]
      sig_distances <- sig_distances[!is.na(sig_distances)]
      if (length(sig_distances)) min(sig_distances) else NA_real_
    },
    .groups = "drop"
  )

# Fig. 3i counts one observation per bed_id.
bed_ase_status <- ase_cis_stats_complete %>%
  group_by(interval_set, bed_id) %>%
  summarise(
    ase_status = if_else(any(association != "not_significant"),
                         "Significant ASE", "No significant ASE"),
    .groups = "drop"
  )

bed_ase_fraction <- bed_ase_status %>%
  count(interval_set, ase_status, name = "n_bed_ids") %>%
  group_by(interval_set) %>%
  mutate(fraction = n_bed_ids / sum(n_bed_ids)) %>%
  ungroup()

# Preserve the original ECDF denominator: peaks without a significant gene
# appear beyond the 500-kb plotting range, rather than being excluded.
cdf_data <- peak_ase %>%
  mutate(
    distance_kb = case_when(
      n_sig_genes == 0 | is.na(closest_sig_ase_abs_tss_distance) ~ 1000,
      closest_sig_ase_abs_tss_distance > max_distance_bp ~ 1000,
      TRUE ~ closest_sig_ase_abs_tss_distance / 1000
    )
  )

# ---- Fig. 3i: Fisher's exact test -----------------------------------------------
ase_table <- table(
  factor(bed_ase_status$interval_set, levels = c("driver", "control")),
  factor(bed_ase_status$ase_status,
         levels = c("Significant ASE", "No significant ASE"))
)
fisher_result <- fisher.test(ase_table, alternative = "two.sided")

# ---- Fig. 3j: log-rank comparison over the 0-500-kb window ----------------------
# Peaks without a significant gene within 500 kb are right-censored at 500 kb.
# This compares the cumulative occurrence of significant ASE associations.
distance_test <- peak_ase %>%
  distinct(interval_set, bed_id, .keep_all = TRUE) %>%
  mutate(
    event = n_sig_genes > 0 &
      !is.na(closest_sig_ase_abs_tss_distance) &
      closest_sig_ase_abs_tss_distance <= max_distance_bp,
    distance_kb = if_else(
      event, closest_sig_ase_abs_tss_distance / 1000, max_distance_bp / 1000
    )
  )
logrank_result <- survdiff(Surv(distance_kb, event) ~ interval_set,
                           data = distance_test)
logrank_p <- pchisq(
  logrank_result$chisq,
  df = length(logrank_result$n) - 1,
  lower.tail = FALSE
)

# Readable statistics + concise console summary.
peak_totals <- rowSums(ase_table)
peak_significant <- ase_table[, "Significant ASE"]
fig3_stats <- tibble(
  figure = c("3i", "3j"),
  test = c("Two-sided Fisher's exact", "Log-rank, right-censored at 500 kb"),
  p_value = c(fisher_result$p.value, logrank_p),
  n_driver = unname(peak_totals["driver"]),
  sig_driver = unname(peak_significant["driver"]),
  pct_driver = 100 * unname(peak_significant["driver"] / peak_totals["driver"]),
  n_control = unname(peak_totals["control"]),
  sig_control = unname(peak_significant["control"]),
  pct_control = 100 * unname(peak_significant["control"] / peak_totals["control"]),
  min_pairs = min_pairs,
  bh_fdr_threshold = fdr_threshold
)
write_tsv(fig3_stats, file.path(output_dir, "figure3_ase_statistics.tsv"))

cat("\nFig. 3i: ASE status by peak set\n")
print(ase_table)
cat("Driver:", round(fig3_stats$pct_driver[1], 1), "% ; Control:",
    round(fig3_stats$pct_control[1], 1), "%\n")
cat("Two-sided Fisher's exact P =",
    format.pval(fisher_result$p.value, digits = 3), "\n")
cat("\nFig. 3j: Log-rank test (0-500 kb)\n")
print(logrank_result)
cat("Log-rank P =", format.pval(logrank_p, digits = 3), "\n")
cat("Paired t-tests retained after cis-set selection:",
    nrow(ase_cis_stats_complete), "\n")
cat("BH-significant gene tests:",
    sum(ase_cis_stats_complete$association != "not_significant"), "\n\n")

# ---- Publication plots -----------------
transparent_theme <- theme_classic(base_family = "Helvetica", base_size = 7) +
  theme(
    plot.title = element_text(family = "Helvetica", size = 8, face = "bold"),
    axis.title = element_text(family = "Helvetica", size = 7),
    axis.text = element_text(family = "Helvetica", size = 6.5),
    legend.title = element_text(family = "Helvetica", size = 7),
    legend.text = element_text(family = "Helvetica", size = 6.5),
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.box.background = element_rect(fill = "transparent", color = NA),
    plot.margin = grid::unit(c(4, 4, 4, 4), "pt")
  )

transparent_table_theme <- ttheme_minimal(
  base_family = "Helvetica", base_size = 7,
  core = list(
    fg_params = list(fontsize = 7, fontfamily = "Helvetica"),
    bg_params = list(fill = NA, col = NA)
  ),
  colhead = list(
    fg_params = list(fontsize = 7, fontfamily = "Helvetica", fontface = "bold"),
    bg_params = list(fill = NA, col = NA)
  ),
  rowhead = list(bg_params = list(fill = NA, col = NA))
)

save_plot_table <- function(plot, table, filename, width, height,
                            plot_height, table_height) {
  cairo_pdf(file.path(output_dir, filename),
            width = width, height = height,
            family = "Helvetica", bg = "transparent")
  grid.arrange(plot, table, ncol = 1,
               heights = c(plot_height, table_height))
  dev.off()
}

# Fig. 3i: fractional enrichment of significant ASE, plus summary table.
p_fraction <- ggplot(
  bed_ase_fraction,
  aes(x = interval_set, y = fraction, fill = ase_status)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = paste0(n_bed_ids, "\n",
                       scales::percent(fraction, accuracy = 0.1))),
    position = position_stack(vjust = 0.5),
    size = 2.45, family = "Helvetica"
  ) +
  scale_fill_manual(values = c(
    "No significant ASE" = "darkgrey",
    "Significant ASE" = "darkred"
  )) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = NULL, y = "Fraction of peaks", fill = "ASE status",
    title = "Fraction of peaks with significant ASE",
    subtitle = paste0("A peak is significant if the cis set has at least one\n",
                      "significant ASE-associated gene")
  ) +
  theme_classic(base_family = "Helvetica", base_size = 7) +
  theme(
    plot.title = element_text(family = "Helvetica", size = 8,
                              face = "bold", hjust = 0),
    plot.subtitle = element_text(family = "Helvetica", size = 6,
                                 lineheight = 0.95),
    axis.title = element_text(family = "Helvetica", size = 7),
    axis.text = element_text(family = "Helvetica", size = 7),
    legend.title = element_text(family = "Helvetica", size = 7),
    legend.text = element_text(family = "Helvetica", size = 6.5),
    legend.key.size = grid::unit(0.3, "cm"),
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.box.background = element_rect(fill = "transparent", color = NA),
    plot.margin = margin(4, 4, 4, 4)
  )

fraction_table <- bed_ase_fraction %>%
  mutate(fraction = scales::percent(fraction, accuracy = 0.1)) %>%
  rename(`Interval set` = interval_set,
         `ASE status` = ase_status,
         `N peaks` = n_bed_ids,
         `Fraction` = fraction) %>%
  tableGrob(rows = NULL, theme = transparent_table_theme)

save_plot_table(
  p_fraction, fraction_table,
  "bed_ase_fraction_plot_and_table_transparent.pdf",
  width = 3.5, height = 4.6, plot_height = 3, table_height = 1.6
)

# Preserve the standalone Fig. 3i table PDF as well.
standalone_fraction_table <- bed_ase_fraction %>%
  mutate(fraction = scales::percent(fraction, accuracy = 0.1)) %>%
  rename(`Interval set` = interval_set,
         `ASE status` = ase_status,
         `N peaks` = n_bed_ids,
         `Fraction` = fraction) %>%
  tableGrob(
    rows = NULL,
    theme = ttheme_minimal(
      base_size = 7, base_family = "Helvetica",
      core = list(fg_params = list(fontsize = 7)),
      colhead = list(fg_params = list(fontsize = 7, fontface = "bold"))
    )
  )
cairo_pdf(file.path(output_dir, "bed_ase_fraction_table.pdf"),
          width = 4.2, height = 1.5, family = "Helvetica")
grid::grid.newpage()
grid::grid.draw(standalone_fraction_table)
dev.off()

# Fig. 3j: cumulative fraction vs distance (include ASE-negative peaks in
# denominator, plotted beyond 500 kb as in the original code).
p_ecdf <- ggplot(cdf_data, aes(x = distance_kb, color = interval_set)) +
  stat_ecdf(linewidth = 0.7, pad = FALSE) +
  scale_color_manual(values = c(driver = "darkred", control = "darkgrey")) +
  scale_x_log10(breaks = c(1, 5, 10, 50, 100, 500),
                labels = c("1", "5", "10", "50", "100", "500")) +
  annotation_logticks(side = "b", linewidth = 0.3) +
  coord_cartesian(xlim = c(1, 500), ylim = c(0, 0.25), expand = FALSE) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = "Distance to nearest significant ASE gene (kb)",
    y = "Cumulative fraction of peaks", color = "Interval set",
    title = "Distance to nearest significant ASE gene"
  ) +
  transparent_theme

driver_ecdf <- ecdf(cdf_data$distance_kb[cdf_data$interval_set == "driver"])
control_ecdf <- ecdf(cdf_data$distance_kb[cdf_data$interval_set == "control"])

# Publication summary at the same distances as the original PDF.
ecdf_table <- tibble(`Distance (kb)` = c(1, 5, 10, 50, 100, 500)) %>%
  mutate(
    Driver = scales::percent(driver_ecdf(`Distance (kb)`), accuracy = 0.1),
    Control = scales::percent(control_ecdf(`Distance (kb)`), accuracy = 0.1),
    `Driver - control` = scales::percent(
      driver_ecdf(`Distance (kb)`) - control_ecdf(`Distance (kb)`),
      accuracy = 0.1
    )
  ) %>%
  tableGrob(rows = NULL, theme = transparent_table_theme)

save_plot_table(
  p_ecdf, ecdf_table,
  "cis_summary_ecdf_plot_and_table_transparent.pdf",
  width = 4, height = 5.2, plot_height = 3.5, table_height = 1.7
)

# Fig. 3j companion: cumulative fraction difference (driver - control).
cdf_delta <- tibble(distance_kb = seq(0.1, 500, by = 0.1)) %>%
  mutate(delta = driver_ecdf(distance_kb) - control_ecdf(distance_kb))

p_delta <- ggplot(cdf_delta, aes(x = distance_kb, y = delta)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             linewidth = 0.4, color = "darkgrey") +
  geom_line(linewidth = 0.7, color = "darkred") +
  scale_x_log10(breaks = c(1, 5, 10, 50, 100, 500),
                labels = c("1", "5", "10", "50", "100", "500")) +
  annotation_logticks(side = "b", linewidth = 0.3) +
  coord_cartesian(xlim = c(1, 500), expand = FALSE) +
  labs(
    x = "Distance to nearest significant ASE gene (kb)",
    y = "CDF difference (driver - control)",
    title = "Difference between driver and control CDFs"
  ) +
  transparent_theme

cdf_delta_table <- tibble(`Distance (kb)` = c(1, 5, 10, 50, 100, 500)) %>%
  mutate(
    `Driver CDF` = scales::percent(driver_ecdf(`Distance (kb)`), accuracy = 0.1),
    `Control CDF` = scales::percent(control_ecdf(`Distance (kb)`), accuracy = 0.1),
    `CDF difference` = scales::percent(
      driver_ecdf(`Distance (kb)`) - control_ecdf(`Distance (kb)`),
      accuracy = 0.1
    )
  ) %>%
  tableGrob(rows = NULL, theme = transparent_table_theme)

save_plot_table(
  p_delta, cdf_delta_table,
  "cis_summary_cdf_difference_plot_and_table_transparent.pdf",
  width = 4, height = 5.2, plot_height = 3.5, table_height = 1.7
)

cat("Saved PDFs and statistics to: ", normalizePath(output_dir), "\n", sep = "")
