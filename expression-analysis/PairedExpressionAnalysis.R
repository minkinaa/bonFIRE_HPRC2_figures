#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Fig. 6e (Allele-specific expression for HLA-DRA, -DRB1, and -DQA1) 
# and Fig. 7e (Allele-specific expression of HLA-DQB1)
#
# Reproduces the original analysis; output format was adjusted in Illustrator.
# Script written with assistance from Gemini and Claude LLMs.
#
# Analysis:
#   1. For gene(s) of interest, get expression data from matrix.
#   2. For variant of interest, get allele of each haplotype.
#   3. Test gene-level haplotype cpm with two-sided paired Student's t-tests.
#   4. Graph percent change in cpm per haplotype as box-plot
#
# Run from the directory containing the expression matrix and allele table, or 
# adjust the paths below. Requires R packages: tidyverse (or readr, dplyr, 
# tidyr, and ggplot2) and ggbeeswarm.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggbeeswarm)
})

#Read expression matrix
expression_matrix <- read_tsv("matrix_pigeon_genes_nofilter.tsv")

#Filter expression matrix by gene(s) of interest
target_genes <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1")
filtered_expression <- expression_matrix %>% 
  filter(gene_id %in% target_genes) %>%
  filter(method == "pigeon") %>%
  mutate(sample = paste(sample, hap, sep = "_"))

#Read input from an allele table with columns sample, hap, & allele, and two rows for each sample
#e.g. HG00097 hap1  REF
#Only one of the two matrices below was used depending the analysis
allele_matrix <- read_csv("XL9_hets_alleles.csv")
allele_matrix <- read_csv("LTR13_hets_alleles.csv")

#Join expression and allele matrices by sample
joined_matrix <- allele_matrix %>%
  select(sample, allele) %>%
  left_join(filtered_expression %>% select(sample, gene_id, cpm), by = "sample") %>%
  mutate(
    sample = sub("_hap.*", "", sample),
    allele = factor(allele, levels = c("REF", "ALT"))
  ) %>%
  select(gene_id, sample, allele, cpm)

#Tools to clean up dataset if a full allele matrix is used
final_matrix <- joined_matrix %>% #Select only heterozygotes
  group_by(sample, gene_id) %>%
  filter(n() == 2, n_distinct(allele) == 2) %>%
  ungroup()
zero_samples <- final_matrix %>% #Censor any sample where one of the two alleles of a gene has 0 expression
  filter(cpm == 0 | is.na(cpm)) %>%
  pull(sample)
final_matrix <- final_matrix %>%
  group_by(sample, gene_id) %>%
  filter(!any(cpm == 0 | is.na(cpm))) %>%
  ungroup()

#Pivot to wide table
wide <- final_matrix %>%
  filter(gene_id == "HLA-DQA1") %>%
  pivot_wider(id_cols = c(gene_id, sample),
              names_from = allele, values_from = cpm)

#two tailed paired t-test (single gene)
t.test(wide$REF, wide$ALT, paired = TRUE)

#Choose which genes to analyze
gene_order <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1") #Genes to analyze & graph

#two tailed paired t-test with Benjamini-Hochberg correction
#(Note, this was performed elsewhere in the 500kb ASE analysis)
results <- wide %>%
  filter(gene_id %in% gene_order) %>%
  group_by(gene_id) %>%
  group_modify(~ broom::tidy(t.test(.x$REF, .x$ALT, paired = TRUE))) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p.value, method = "BH"))
print(results)

#Graph results as boxplot of percent change in cpm (ALT - REF) / REF
pct_change_df <- wide %>%
  mutate(pct_change = (ALT - REF) / REF * 100)
pct_change_df <- pct_change_df %>%
  filter(gene_id %in% gene_order) %>%
  mutate(gene_id = factor(gene_id, levels = rev(gene_order)))
ggplot(pct_change_df, aes(x = pct_change, y = gene_id)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = "grey90") +
  geom_quasirandom(groupOnX = FALSE, size = 1, alpha = 0.7, color = "black",
                   width = 0.2, bandwidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  labs(
    x = "% change in cpm (ALT-REF)/REF",
    y = NULL,
    title = "Allele-specific gene expression"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.y = element_text(color = "black"),   # now needed to label genes
    axis.ticks.y = element_line(color = "black"),
    axis.ticks.x = element_line(color = "black"),
    axis.ticks.length = unit(4, "pt"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

 #Write table of results
  write_tsv(pct_change_df, file = "PairedExpresisonAnalysisOut_pctchange.tsv")
  