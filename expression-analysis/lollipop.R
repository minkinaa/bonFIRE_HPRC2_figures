#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Fig. 6d (Allele-specific expression at XL9) 
# and Supplementary Figure 5a (full version of above)
#
# Reproduces the original analysis; output format was adjusted in Illustrator.
# Script written with assistance from Gemini and Claude LLMs.
#
# Analysis:
#   1. For variant of interest, pull allele-specific expression statistics from
#       comparing genes in a 500kb radius from variant
#   2. Plot as lollipop graph
#
# Run from the directory containing individual_ase_variant_stats_unfiltered.tsv,
# or adjust the paths. Requires R packages: dplyr, readr, ggplot2, ggrepel.
# -----------------------------------------------------------------------------

library(dplyr)
library(readr)
library(ggplot2)
library(ggrepel)

# Upload dataframe
df_all <- read_tsv("individual_ase_variant_stats_unfiltered.tsv")

# Sort for only variant of interest
df <- df_all %>%
  filter(variant_id == "chr6:32622634:G>A")


# Set up graph parameters
df <- df %>%
  mutate(
    distance_kb = genomic_signed_distance / 1000,  # X axis to kb
    p_value_tier = case_when(              # Creates discrete p-value tiers
      is.na(p_value)  ~ NA_character_,
      p_value == 0    ~ "p = 0",
      p_value <= 0.05 ~ "p <= 0.05",
      TRUE            ~ "p > 0.05"
    ),
    p_value_tier = factor(p_value_tier, levels = c("p = 0", "p <= 0.05", "p > 0.05")),
    fdr_sig      = !is.na(fdr) & fdr < 0.05,
    label_hjust  = if_else(mean_delta_percent >= 0, -0.2, 1.2),
    label        = gene_name
  ) %>%
  arrange(desc(p_value_tier))   # smallest p-values drawn last, on top

# Generate plot
ggplot(df, aes(x = distance_kb, y = mean_delta_percent)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_segment(aes(xend = distance_kb, yend = 0),
               color = "gray70", linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(size = p_value_tier, color = fdr_sig), na.rm = TRUE) +
  geom_text_repel(
    aes(label = gene_name, hjust = label_hjust),
    angle = 0,
    direction = "y",
    size = 3.5,
    box.padding = 0.3,
    segment.color = "lightblue", #Use NA to remove lines
    min.segment.length = 0,
    show.legend = FALSE,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c("TRUE" = "orange", "FALSE" = "gray60"),
    labels = c("TRUE" = "FDR < 0.05", "FALSE" = "FDR >= 0.05 or NA"),
    name = "Significance"
  ) +
  scale_size_manual(
    values = c("p = 0" = 6, "p <= 0.05" = 4, "p > 0.05" = 1.5),
    name = "p-value tier"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.05, 0.20)),   # 5% padding on each side
    breaks = c(-500, -250, 0, 250, 500),
  ) +
  scale_y_continuous(
    transform = "pseudo_log",
    breaks = c(-100, -10, -1, 0, 1, 10, 100),
    minor_breaks = NULL,
  ) +
  guides(size = guide_legend(override.aes = list(color = "gray40"))) +
  theme_minimal() +
  labs(
    x = "Distance to TSS (kb)",
    y = "Mean % change in cpm (ALT - REF)/REF\n[pseudo-log scale]",
    title = "Allele-specific expression"
  )
