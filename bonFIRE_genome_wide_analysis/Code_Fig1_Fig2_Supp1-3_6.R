## Code to reproduce figures; to share:

library(tidyr)
library(ggplot2)
library(data.table)

## from the top of this repo:
library(here)
setwd(here("bonFIRE_genome_wide_analysis"))

input_dir         <- "data/"
tables_output_dir <- "tables/"
plots_output_dir  <- "plots/"

global_stats_tbl = read.table(paste0(input_dir, "HPRC_global_peak_count_stats_by_asm.tsv"), header = T, sep = "\t", stringsAsFactors = F, comment.char = "")

proc_cons_peaks_file = fread(paste0(input_dir,"consensus_peak_summary_processed.tsv"), sep = "\t", header = T)

### Figure 1e (NonRef + Encode)

return_asm = function(x){
  split = strsplit(x, "_")[[1]]
  return(paste0(split[4], "#", split[5], "#"))
}

new_encode_by_sample = fread(paste0(input_dir,"encode_overlaps_by_sample_hg38_and_all.tsv"), sep = "\t", header =T)

new_encode_by_sample$total_hg38 = new_encode_by_sample$Num_Peaks_NoCre_Ov_OfAllhg38+new_encode_by_sample$Num_Peaks_WithCre_Ov_OfAllhg38
new_encode_by_sample$total_all = new_encode_by_sample$Num_Peaks_NoCre_Ov_AllPeaks + new_encode_by_sample$Num_Peaks_WithCre_Ov_AllPeaks

new_encode_by_sample$non_ref_hg38 = new_encode_by_sample$total_all-new_encode_by_sample$total_hg38

new_encode_by_sample$non_ref_hg38_percent = new_encode_by_sample$non_ref_hg38/new_encode_by_sample$total_all*100
new_encode_by_sample$non_encode_in_hg38_percent = new_encode_by_sample$Num_Peaks_NoCre_Ov_OfAllhg38/new_encode_by_sample$total_all*100
new_encode_by_sample$non_encode_in_hg38_percent = new_encode_by_sample$Num_Peaks_NoCre_Ov_OfAllhg38/new_encode_by_sample$total_all*100
new_encode_by_sample$non_encode_non_ref_total = new_encode_by_sample$Num_Peaks_NoCre_Ov_AllPeaks/new_encode_by_sample$total_all*100

new_encode_by_sample$asm = apply(new_encode_by_sample[,"sample_id",drop = F], 1, return_asm)

new_encode_by_sample[1,"asm"] = "MATERNAL"
new_encode_by_sample[2,"asm"] = "PATERNAL"

new_encode_by_sample_w_chm13 = left_join(new_encode_by_sample, global_stats_tbl[,c("asm", "num_nonCHM13_peaks")], by = "asm")
new_encode_by_sample_w_chm13$percent_nonCHM13_peaks = new_encode_by_sample_w_chm13$num_nonCHM13_peaks/new_encode_by_sample_w_chm13$total_all*100

new_encode_by_sample_longer <- new_encode_by_sample_w_chm13 |>
  pivot_longer(
    cols = c(
      non_ref_hg38_percent,
      non_encode_in_hg38_percent,
      non_encode_non_ref_total,
      percent_nonCHM13_peaks
    ),
    names_to = "category",
    values_to = "percent"
  )

new_encode_by_sample_longer$category = factor(new_encode_by_sample_longer$category, levels = c("percent_nonCHM13_peaks","non_ref_hg38_percent", "non_encode_in_hg38_percent", "non_encode_non_ref_total"))

new_encode_plot_4col = ggplot(new_encode_by_sample_longer,
                              aes(x = category, y = percent)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(
    #aes(color = total_all),
    width = 0.12,
    size = 2,
    alpha = 0.8
  ) +
  scale_x_discrete(labels = c(
    percent_nonCHM13_peaks = "Non-reference (CHM13)",
    non_ref_hg38_percent = "Non-reference (hg38)",
    non_encode_in_hg38_percent = "Not in ENCODEv4",
    non_encode_non_ref_total = "Total (Non-ref & non-ENCODE)"
  )) +
  #scale_fill_brewer(palette = "Set2") +
  #scale_color_viridis_c(
  #  option = "C",
  #  name = "Total all"
  #) +
  labs(
    x = NULL,
    y = "Percent of all peaks"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 25, hjust = 1, color = "black")
  ) + ylim(0,13) + geom_vline(
    xintercept = 1.5,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.6
  ) + theme_classic()


new_encode_plot_3col = ggplot(new_encode_by_sample_longer[which(new_encode_by_sample_longer$category != "non_encode_in_hg38_percent"),],
                              aes(x = category, y = percent)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(
    #aes(color = total_all),
    width = 0.12,
    size = .5,
    #alpha = 0.8
  ) +
  scale_x_discrete(labels = c(
    percent_nonCHM13_peaks = "Non-ref (CHM13)",
    non_ref_hg38_percent = "Non-ref (GRCh38)",
    #non_encode_in_hg38_percent = "Not in ENCODEv4",
    non_encode_non_ref_total = "Non-ref (GRCh38), \nnon-ENCODEv4"
  )) +
  #scale_fill_brewer(palette = "Set2") +
  #scale_color_viridis_c(
  #  option = "C",
  #  name = "Total all"
  #) +
  labs(
    x = NULL,
    y = "Percent of peaks \nper sample (haplotype)"
  ) +
  #theme_classic(base_size = 13) +
  theme_classic() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 25, hjust = 1, color = "black"),
    
  ) + ylim(0,13) + geom_vline(
    xintercept = 1.5,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.6
  )

ggsave(
  #filename = "/Users/minkinaa/Documents/StergachisLab/projects/HLA_peak_assignment/paper_analyses/peak_overlaps_w_HLA_exons/NonRef_plus_encode.png",
  filename = paste0(plots_output_dir,"NonRef_plus_encode.png"),
  plot = new_encode_plot_3col,
  width = 3.5/1.3,
  #height = 15,
  height = 3/1.3,
  dpi = 300) 

NonRef_plus_encode_tbl_to_save = new_encode_by_sample_longer[which(new_encode_by_sample_longer$category != "non_encode_in_hg38_percent"),c("sample_id","category", "percent")]
write.table(NonRef_plus_encode_tbl_to_save, paste0(tables_output_dir,"NonRef_plus_encode_Fig1d.tsv"), sep = "\t", col.names = T, row.names = F, quote = F)

new_encode_by_sample_summary <- new_encode_by_sample_longer %>%
  filter(category != "non_encode_in_hg38_percent") %>%
  group_by(category) %>%
  summarise(
    n = sum(!is.na(percent)),
    median = median(percent, na.rm = TRUE),
    Q1 = quantile(percent, 0.25, na.rm = TRUE),
    Q3 = quantile(percent, 0.75, na.rm = TRUE),
    IQR = IQR(percent, na.rm = TRUE),
    .groups = "drop"
  )

#### Figure 2

#Figure 2c

combined_cat_and_encode_repMask = read.table(paste0(input_dir,"combined_cat_and_encode_and_repMask.tsv"), sep = "\t", header = T, stringsAsFactors = F, comment.char = "")

combined_cat_and_encode_repMask = combined_cat_and_encode_repMask[which(!(combined_cat_and_encode_repMask$asm %in% "NA#NA#")),]

nonRef_designations = proc_cons_peaks_file[,c("consensus_peak_id", "exists_in_CHM13", "exists_in_hg38","chr")]

combined_cat_and_encode_repMask = left_join(combined_cat_and_encode_repMask, nonRef_designations, by = "consensus_peak_id")

combined_cat_and_encode_repMask[is.na(combined_cat_and_encode_repMask)] <- FALSE

num_NonCHM13_ovCaT = as.data.frame(table(combined_cat_and_encode_repMask[which(combined_cat_and_encode_repMask$exists_in_CHM13 == F & combined_cat_and_encode_repMask$overlaps_cat_promoter_ALL == T),]$asm))
colnames(num_NonCHM13_ovCaT) = c("asm", "num_NonCHM13_peaks_ovCaT")

cat_annot_numbers_by_sample = read.table(paste0(input_dir, "CAT_annotation_overlaps_by_sample.tsv"), header = T, comment.char = "", stringsAsFactors = F)
cat_annot_numbers_by_sample = cat_annot_numbers_by_sample[which(cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom != 0),]

cat_annot_numbers_by_sample$total = cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom + cat_annot_numbers_by_sample$Num_Peaks_NotOv_CATprom
cat_annot_numbers_by_sample$percent_all = cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom/cat_annot_numbers_by_sample$total

cat_annot_numbers_by_sample$total_nonRef = cat_annot_numbers_by_sample$Num_Peaks_NotOv_CATprom_NonRef+cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_NonRef
cat_annot_numbers_by_sample$total_Ref = cat_annot_numbers_by_sample$Num_Peaks_NotOv_CATprom_Ref+cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_Ref

cat_annot_numbers_by_sample$percent_nonRef_Ov_Promoter = cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_NonRef/cat_annot_numbers_by_sample$total_nonRef*100
cat_annot_numbers_by_sample$percent_Ref_Ov_Promoter = cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_Ref/cat_annot_numbers_by_sample$total_Ref*100

cat_annot_numbers_by_sample$asm = apply(cat_annot_numbers_by_sample[,c("sample_id"),drop = F], 1, return_asm)


cat_annot_numbers_by_sample$percent_nonRef_CODING = cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_CODING_NonRef/(cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_CODING_NonRef+cat_annot_numbers_by_sample$Num_Peaks_NotOv_CATprom_CODING_NonRef)*100
cat_annot_numbers_by_sample$percent_Ref_CODING = cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_CODING_Ref/(cat_annot_numbers_by_sample$Num_Peaks_Ov_CATprom_CODING_Ref+cat_annot_numbers_by_sample$Num_Peaks_NotOv_CATprom_CODING_Ref)*100

cat_plot_data_all_Promoters <- cat_annot_numbers_by_sample %>%
  pivot_longer(
    cols = c(percent_Ref_Ov_Promoter, percent_nonRef_Ov_Promoter),
    names_to = "Group",
    values_to = "Percent"
  ) %>%
  mutate(
    Group = recode(
      Group,
      percent_Ref_Ov_Promoter = "Ref",
      percent_nonRef_Ov_Promoter = "NonRef"
    )
  )

cat_plot_data_all_Promoters$Group <- factor(
  cat_plot_data_all_Promoters$Group,
  levels = c("Ref", "NonRef")
)

at_ref_nonRef_in_promoters_All_genes = ggplot(cat_plot_data_all_Promoters, aes(x = Group, y = Percent, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = .5) +
  theme_classic() +
  labs(
    y = "% peaks overlapping \n CAT gene promoters",
    x = "",
    fill = ""
  ) + ylim(20,40) +
  scale_fill_manual(values = c("gray", "red")) +
  theme(legend.position = "none")

ggsave(
  filename = paste0(plots_output_dir, "CAT_annotation_Ref_NonRef_ALL_Gene_Promoters_new.png"),
  plot = at_ref_nonRef_in_promoters_All_genes,
  width = 2/1.3,
  #height = 15,
  height = 2.5/1.3,
  dpi = 300) 

cat_file_to_save = cat_plot_data_all_Promoters[,c("sample_id","Group", "Percent")]
write.table(cat_file_to_save, paste0(tables_output_dir, "CAT_annotation_Ref_NonRef_ALL_Gene_Promoters_new_data.tsv"), sep = "\t", col.names = T, row.names = F, quote = F)

at_ref_nonRef_in_promoters_All_genes_no_Y = ggplot(cat_plot_data_all_Promoters, aes(x = Group, y = Percent, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = .5) +
  theme_classic() +
  labs(
    y = "",
    x = "",
    fill = ""
  ) + ylim(20,40) +
  scale_fill_manual(values = c("gray", "red")) +
  theme(legend.position = "none")

ggsave(
  filename = paste0(plots_output_dir, "CAT_annotation_Ref_NonRef_ALL_Gene_Promoters_new_no_y_label.png"),
  plot = at_ref_nonRef_in_promoters_All_genes_no_Y,
  width = 2/1.3,
  #height = 15,
  height = 2.5/1.3,
  dpi = 300) 

test_result <- cat_plot_data_all_Promoters %>%
  tidyr::pivot_wider(
    id_cols = sample_id,
    names_from = Group,
    values_from = Percent
  )

t.test(
  test_result$Ref,
  test_result$NonRef,
  paired = TRUE
)
            
# Figure 2b - SDs   

is_SD_counts_nonRef <- combined_cat_and_encode_repMask[which(combined_cat_and_encode_repMask$exists_in_CHM13 == F),] %>%
  group_by(asm) %>%
  summarise(
    NonRef_is_SD_TRUE = sum(is_SD == TRUE, na.rm = TRUE),
    NonRef_is_SD_FALSE = sum(is_SD == FALSE, na.rm = TRUE),
    .groups = "drop"
  )

is_SD_counts_nonRef$NonRef_Fraction = is_SD_counts_nonRef$NonRef_is_SD_TRUE/(is_SD_counts_nonRef$NonRef_is_SD_TRUE+ is_SD_counts_nonRef$NonRef_is_SD_FALSE)

is_SD_counts_nonRef$asm_new = paste0(is_SD_counts_nonRef$asm, "_nonRef")
is_SD_counts_nonRef$category = "NonRef"

is_SD_counts_Ref <- combined_cat_and_encode_repMask[which(combined_cat_and_encode_repMask$exists_in_CHM13 == T),] %>%
  group_by(asm) %>%
  summarise(
    Ref_is_SD_TRUE = sum(is_SD == TRUE, na.rm = TRUE),
    Ref_is_SD_FALSE = sum(is_SD == FALSE, na.rm = TRUE),
    .groups = "drop"
  )

is_SD_counts_Ref$Ref_Fraction = is_SD_counts_Ref$Ref_is_SD_TRUE/(is_SD_counts_Ref$Ref_is_SD_TRUE + is_SD_counts_Ref$Ref_is_SD_FALSE)
is_SD_counts_Ref$category = "Ref"


combined <- bind_rows(
  is_SD_counts_nonRef[,c("asm", "NonRef_Fraction", "category")] %>% dplyr::rename(Fraction = NonRef_Fraction),
  is_SD_counts_Ref[,c("asm", "Ref_Fraction", "category")] %>% dplyr::rename(Fraction = Ref_Fraction)
)

combined$category = factor(combined$category, levels = c("Ref", "NonRef"))

peaks_in_sd_plot = ggplot(combined, aes(x = category, y = Fraction*100, fill = category)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = .5) +
  theme_classic() +
  labs(
    x = "",
    y = "% peaks in SD",
    fill = ""
  ) + ylim(0,80) + theme(legend.position = "none") +
  scale_fill_manual(values = c("gray", "red"))

ggsave(
  filename = paste0(plots_output_dir,"Fraction_of_peaks_in_SD.png"),
  plot = peaks_in_sd_plot,
  width = 1.8/1.3,
  #height = 15,
  height = 2.5/1.3,
  dpi = 300) 

write.table(combined, paste0(tables_output_dir,"Fraction_of_peaks_in_SD_data.tsv"), sep = "\t", col.names = T, row.names = T, quote = F)


peaks_in_sd_plot_No_y_label = ggplot(combined, aes(x = category, y = Fraction*100, fill = category)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = .5) +
  theme_classic() +
  labs(
    x = "",
    y = "",
    fill = ""
  ) + ylim(0,80) + theme(legend.position = "none") +
  scale_fill_manual(values = c("gray", "red"))

ggsave(
  filename = paste0(plots_output_dir,"Fraction_of_peaks_in_SD_no_y_label.png"),
  plot = peaks_in_sd_plot_No_y_label,
  width = 1.8/1.3,
  #height = 15,
  height = 2.5/1.3,
  dpi = 300) 

test_result <- combined %>%
  mutate(Fraction = Fraction * 100) %>%
  pivot_wider(
    id_cols = asm,
    names_from = category,
    values_from = Fraction
  )

t.test(
  test_result$NonRef,
  test_result$Ref,
  paired = TRUE
)

#Figure 2d, Repeatmasker

library(tidyr)

categories <- c(
  "LINE",
  "LTR",
  "SINE",
  "Low_complexity",
  "Simple_repeat",
  "Satellite",
  "DNA",
  "Retroposon"
)

categories_all <- c(
  "LINE",
  "LTR",
  "SINE",
  "Low_complexity",
  "Simple_repeat",
  "Satellite",
  "Unknown",
  "DNA",
  "snRNA",
  "tRNA",
  "Retroposon",
  "rRNA",
  "scRNA",
  "srpRNA",
  "RC"
)

asm_category_all_repMask_counts <- combined_cat_and_encode_repMask %>%
  pivot_longer(
    cols = all_of(categories_all),
    names_to = "category",
    values_to = "present"
  ) %>%
  group_by(asm, category) %>%
  summarise(
    is_TRUE = sum(present, na.rm = TRUE),
    is_FALSE = sum(!present, na.rm = TRUE),
    .groups = "drop"
  )

asm_category_all_repMask_counts_nonRef <- combined_cat_and_encode_repMask[which(combined_cat_and_encode_repMask$exists_in_CHM13 == F),] %>%
  pivot_longer(
    cols = all_of(categories_all),
    names_to = "category",
    values_to = "present"
  ) %>%
  group_by(asm, category) %>%
  summarise(
    nonRef_is_TRUE = sum(present, na.rm = TRUE),
    non_Ref_is_FALSE = sum(!present, na.rm = TRUE),
    .groups = "drop"
  )

asm_category_all_repMask_counts_Ref <- combined_cat_and_encode_repMask[which(combined_cat_and_encode_repMask$exists_in_CHM13 == T),] %>%
  pivot_longer(
    cols = all_of(categories_all),
    names_to = "category",
    values_to = "present"
  ) %>%
  group_by(asm, category) %>%
  summarise(
    Ref_is_TRUE = sum(present, na.rm = TRUE),
    Ref_is_FALSE = sum(!present, na.rm = TRUE),
    .groups = "drop"
  )

repMask_Ref_NonRef_Combined = left_join(asm_category_all_repMask_counts_Ref, asm_category_all_repMask_counts_nonRef, by = c("asm", "category"))

repMask_Ref_NonRef_Combined$Frac_Ref = repMask_Ref_NonRef_Combined$Ref_is_TRUE/(repMask_Ref_NonRef_Combined$Ref_is_TRUE + repMask_Ref_NonRef_Combined$Ref_is_FALSE)
repMask_Ref_NonRef_Combined$Frac_non_Ref = repMask_Ref_NonRef_Combined$nonRef_is_TRUE/(repMask_Ref_NonRef_Combined$nonRef_is_TRUE + repMask_Ref_NonRef_Combined$non_Ref_is_FALSE)

repMask_Ref_NonRef_Combined$NonRef_ov_Ref = repMask_Ref_NonRef_Combined$Frac_non_Ref/repMask_Ref_NonRef_Combined$Frac_Ref

plot_data_CLASS <- repMask_Ref_NonRef_Combined %>%
  pivot_longer(
    cols = c(Frac_Ref, Frac_non_Ref),
    names_to = "Group",
    values_to = "Fraction"
  ) %>%
  mutate(
    Group = recode(
      Group,
      "Frac_Ref" = "Reference",
      "Frac_non_Ref" = "Non-Reference"
    )
  )

plot_data_CLASS$Group = factor(plot_data_CLASS$Group, levels = c("Reference", "Non-Reference"))

plot_data_CLASS_1percent_cutoff = plot_data_CLASS[which(plot_data_CLASS$Fraction > .01),]

median_repeatMasker_Class <- plot_data_CLASS %>%
  group_by(category, Group) %>%
  summarise(
    median_percent = median(Fraction * 100, na.rm = TRUE),
    n = sum(!is.na(Fraction)),
    .groups = "drop"
  )

median_repeatMasker_Class_above_1 = median_repeatMasker_Class[which(median_repeatMasker_Class$median_percent > 1),]

plot_data_CLASS_1percent_cutoff = plot_data_CLASS[which(plot_data_CLASS$category %in% median_repeatMasker_Class_above_1$category ),]

library(dplyr)
library(purrr)
library(broom)

results <- plot_data_CLASS_1percent_cutoff %>%
  mutate(Fraction = Fraction * 100) %>%
  pivot_wider(
    id_cols = c(asm, category),
    names_from = Group,
    values_from = Fraction
  ) %>%
  group_by(category) %>%
  summarise(
    test = list(t.test(Reference, `Non-Reference`, paired = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(test = map(test, tidy)) %>%
  unnest(test)

sig_results <- results %>%
  filter(p.value < 0.05) %>%
  mutate(
    group1 = levels(factor(plot_data_CLASS_1percent_cutoff$Group))[1],
    group2 = levels(factor(plot_data_CLASS_1percent_cutoff$Group))[2],
  )

category_levels <- unique(plot_data_CLASS_1percent_cutoff$category)

label_positions <- plot_data_CLASS_1percent_cutoff %>%
  group_by(category) %>%
  summarise(
    y.position = max(Fraction * 100, na.rm = TRUE) +
      0.1 * diff(range(plot_data_CLASS_1percent_cutoff$Fraction * 100, na.rm = TRUE)),
    .groups = "drop"
  )

sig_results <- sig_results %>%
  mutate(
    category = factor(category, levels = category_levels),
    x_center = as.numeric(category),
    xmin = x_center - 0.2,
    xmax = x_center + 0.2,
    p.label = paste0("p = ", signif(p.value, 2))
  ) %>%
  left_join(label_positions, by = "category")


library(ggpubr)

box_plot_repeatMasker_Class = ggplot(plot_data_CLASS_1percent_cutoff, aes(x = category, y = Fraction*100, fill = Group)) +
  geom_boxplot(
    position = position_dodge(width = 0.7),
    width = 0.6,
    outlier.shape = NA
    #alpha = 0.6
  ) +
  scale_fill_manual(values = c("gray", "red")) +
  geom_point(
    #aes(color = Group),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    size = .5,
    #alpha = 0.7
  ) +
  labs(
    x = "",
    y = "% peaks",
    fill = "Group",
    color = "Group"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "top"
  ) + stat_pvalue_manual(
    sig_results,
    label = "p.label",
    xmin = "category",
    xmax = "category",
    y.position = "y.position",
    tip.length = 0.01
  ) + ylim(0,27)

ggsave(
  filename = paste0(plots_output_dir,"repeatMasker_class_boxplot.png"),
  plot = box_plot_repeatMasker_Class,
  width = 10/1.3,
  #height = 15,
  height = 5/1.3,
  dpi = 300) 

box_plot_repeatMasker_Class_table_to_save = plot_data_CLASS_1percent_cutoff
write.table(plot_data_CLASS_1percent_cutoff, paste0(tables_output_dir, "repeatMasker_class_boxplot_data.tsv"), sep = "\t", col.names = T, row.names = T, quote = F)
write.table(sig_results, paste0(tables_output_dir,"repeatMasker_class_boxplot_data_sig_results.tsv"), sep = "\t", col.names = T, row.names = T, quote = F)

#Figure 2a

##### MAKE karyoplotR plot with NEW placements 

library(karyoploteR)
library(dplyr)
library(tidyr)

proc_cons_peaks_file_Ref = proc_cons_peaks_file[which(proc_cons_peaks_file$exists_in_CHM13 == T),]
proc_cons_peaks_file_nonRef = proc_cons_peaks_file[which(proc_cons_peaks_file$exists_in_CHM13 == F),]

proc_cons_peaks_file_ordered <- proc_cons_peaks_file[
  order(proc_cons_peaks_file$chr, proc_cons_peaks_file$chr_order),
]
for_adding_chm13_indices = proc_cons_peaks_file_ordered[which(!(proc_cons_peaks_file_ordered$previous_peak_for_nonRef %in% c("AMB", "AT_START", "AT_END"))),c("consensus_peak_id", "exists_in_CHM13", "chr", "CHM13_chr", "CHM13_start", "CHM13_end", "chr_order")]
for_adding_chm13_indices <- for_adding_chm13_indices %>%
  group_by(chr) %>%
  fill(CHM13_chr, CHM13_start, CHM13_end, .direction = "down") %>%
  ungroup()

ref_chr_end_coords <- proc_cons_peaks_file_Ref %>%
  group_by(chr) %>%
  summarise(
    lowest_coord = min(CHM13_start, na.rm = TRUE),
    highest_coord = max(CHM13_end, na.rm = TRUE)
  ) %>%
  ungroup()

proc_cons_peaks_file_nonRef_fewerCols = proc_cons_peaks_file_nonRef[,c("consensus_peak_id", "chr", "num_asms_with_genomic_location", "previous_peak_for_nonRef", "chr_slot", "chr_order")]
proc_cons_peaks_file_nonRef_fewerCols_MIDDLE = proc_cons_peaks_file_nonRef_fewerCols[which(!(proc_cons_peaks_file_nonRef_fewerCols$previous_peak_for_nonRef %in% c("AT_START", "AT_END", "AMB"))),]
proc_cons_peaks_file_nonRef_fewerCols_START = proc_cons_peaks_file_nonRef_fewerCols[which(proc_cons_peaks_file_nonRef_fewerCols$previous_peak_for_nonRef == "AT_START"),]
proc_cons_peaks_file_nonRef_fewerCols_END = proc_cons_peaks_file_nonRef_fewerCols[which(proc_cons_peaks_file_nonRef_fewerCols$previous_peak_for_nonRef == "AT_END"),]
proc_cons_peaks_file_nonRef_fewerCols_AMB = proc_cons_peaks_file_nonRef_fewerCols[which(proc_cons_peaks_file_nonRef_fewerCols$previous_peak_for_nonRef == "AMB"),]

### start
proc_cons_peaks_file_nonRef_fewerCols_START$CHM13_chr_to_plot = proc_cons_peaks_file_nonRef_fewerCols_START$chr
proc_cons_peaks_file_nonRef_fewerCols_START <- proc_cons_peaks_file_nonRef_fewerCols_START %>%
  left_join(
    ref_chr_end_coords %>%
      select(chr, lowest_coord),
    by = "chr"
  ) %>%
  dplyr::rename(CHM13_start_to_plot = lowest_coord)
proc_cons_peaks_file_nonRef_fewerCols_START$CHM13_end_to_plot = proc_cons_peaks_file_nonRef_fewerCols_START$CHM13_start_to_plot + 200

### end
proc_cons_peaks_file_nonRef_fewerCols_END$CHM13_chr_to_plot = proc_cons_peaks_file_nonRef_fewerCols_END$chr
proc_cons_peaks_file_nonRef_fewerCols_END <- proc_cons_peaks_file_nonRef_fewerCols_END %>%
  left_join(
    ref_chr_end_coords %>%
      select(chr, highest_coord),
    by = "chr"
  ) %>%
  dplyr::rename(CHM13_end_to_plot = highest_coord)
proc_cons_peaks_file_nonRef_fewerCols_END$CHM13_start_to_plot = proc_cons_peaks_file_nonRef_fewerCols_END$CHM13_end_to_plot - 200

## middle
for_adding_chm13_indices_for_join = for_adding_chm13_indices[which(for_adding_chm13_indices$exists_in_CHM13 == F),]
for_adding_chm13_indices_for_join <- for_adding_chm13_indices_for_join %>%
  dplyr::rename(
    CHM13_chr_to_plot = CHM13_chr,
    CHM13_start_to_plot = CHM13_start,
    CHM13_end_to_plot = CHM13_end
  )
proc_cons_peaks_file_nonRef_fewerCols_MIDDLE = left_join(proc_cons_peaks_file_nonRef_fewerCols_MIDDLE, for_adding_chm13_indices_for_join[,c("consensus_peak_id", "CHM13_chr_to_plot", "CHM13_start_to_plot", "CHM13_end_to_plot")] , by = "consensus_peak_id")

nonRef_positions_for_plotting = as.data.frame(rbind(proc_cons_peaks_file_nonRef_fewerCols_MIDDLE, proc_cons_peaks_file_nonRef_fewerCols_END, proc_cons_peaks_file_nonRef_fewerCols_START))

nonRef_positions_for_plotting_w_nums_per_region = nonRef_positions_for_plotting[,c("CHM13_chr_to_plot", "CHM13_start_to_plot", "CHM13_end_to_plot")]

nonRef_positions_for_plotting_w_nums_per_region_unique <-
  nonRef_positions_for_plotting_w_nums_per_region %>%
  group_by(CHM13_chr_to_plot, CHM13_start_to_plot, CHM13_end_to_plot) %>%
  summarise(num_peaks = n(), .groups = "drop")

nonRef_positions_for_plotting_w_nums_per_region_just_single_asms = nonRef_positions_for_plotting[which(nonRef_positions_for_plotting$num_asms_with_genomic_location == 1),c("CHM13_chr_to_plot", "CHM13_start_to_plot", "CHM13_end_to_plot")]

nonRef_positions_for_plotting_w_nums_per_region_just_single_asms_unique <-
  nonRef_positions_for_plotting_w_nums_per_region_just_single_asms %>%
  group_by(CHM13_chr_to_plot, CHM13_start_to_plot, CHM13_end_to_plot) %>%
  summarise(num_peaks = n(), .groups = "drop")

nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5 = nonRef_positions_for_plotting[which(nonRef_positions_for_plotting$num_asms_with_genomic_location >= 5),c("CHM13_chr_to_plot", "CHM13_start_to_plot", "CHM13_end_to_plot")]

nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5_unique <-
  nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5 %>%
  group_by(CHM13_chr_to_plot, CHM13_start_to_plot, CHM13_end_to_plot) %>%
  summarise(num_peaks = n(), .groups = "drop")

#### karyoplot

cyto <- read.table(
  paste0(input_dir, "chm13v2.0_cytobands.bed"),
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
)

cyto_gr <- GRanges(
  seqnames = cyto[[1]],
  ranges = IRanges(
    start = cyto[[2]] + 1,  # BED is 0-based
    end   = cyto[[3]]
  ),
  name = cyto[[4]],
  gieStain = cyto[[5]]
)

centromeres <- cyto_gr[cyto_gr$gieStain == "acen"]

ct <- getCytobandColors()
ct["acen"] <- "steelblue" 


png(paste0(plots_output_dir,"ideogram_num_asms_peak_density_logNonRef_peaks_noGrayLayer_NEW_ORDERINGs_wLogPlus1.png"), width = 3500, height = 2800, res = 300)
kp <- plotKaryotype(genome="hs1",
                    chromosomes = c(paste0("chr", 1:22), "chrX", "chrY"),
                    cytobands = cyto_gr)
kpPlotDensity(kp, data=toGRanges(proc_cons_peaks_file[which(proc_cons_peaks_file$exists_in_CHM13 == T),c("CHM13_chr", "CHM13_start", "CHM13_end")]), col = "white", window.size = 100000)
kpRect(kp, chr=nonRef_positions_for_plotting_w_nums_per_region_unique$CHM13_chr_to_plot, x0=nonRef_positions_for_plotting_w_nums_per_region_unique$CHM13_start_to_plot, x1=nonRef_positions_for_plotting_w_nums_per_region_unique$CHM13_end_to_plot, y0=rep(0,nrow(nonRef_positions_for_plotting_w_nums_per_region_unique)), y1=log10(nonRef_positions_for_plotting_w_nums_per_region_unique$num_peaks+1)/5, col = "red", border = "red")
kpAddCytobands(kp, color.table = ct)
kpAxis(
  kp,
  ymin = 0,
  ymax = 1,
  data.panel = 1,
  tick.pos = log10(c(1, 100, 10000)) / 5,
  #labels = c("1", "100", "10,000"),
  labels = "",
  cex = 0.7,
  side = 2,
  col = "red",
  text.col = "red"
)
dev.off()

# Supplementary Figure 6a

### just chr6, >= 5

png(paste0(plots_output_dir,"ideogram_num_asms_peak_density_logNonRef_peaks_noGrayLayer_NEW_ORDERINGs_wLogPlus1_chr6_just_cons_peaks_w_at_least_5_asms.png"), width = 3500, height = 2800/5, res = 300)
kp <- plotKaryotype(genome="hs1",
                    chromosomes = "chr6",
                    cytobands = cyto_gr)
kpPlotDensity(kp, data=toGRanges(proc_cons_peaks_file[which(proc_cons_peaks_file$exists_in_CHM13 == T),c("CHM13_chr", "CHM13_start", "CHM13_end")]), col = "white", window.size = 100000)
kpRect(kp, chr=nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5_unique$CHM13_chr_to_plot, x0=nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5_unique$CHM13_start_to_plot, x1=nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5_unique$CHM13_end_to_plot, y0=rep(0,nrow(nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5_unique)), y1=nonRef_positions_for_plotting_w_nums_per_region_At_LEAST_5_unique$num_peaks/15, col = "red", border = "red")
kpAxis(
  kp,
  ymin = 0,
  ymax = 15,
  data.panel = 1,
  tick.pos = c(0,.25*15, .5*15, .75*15,15),
  labels = "",
  cex = 0.7,
  side = 2,
  col = "red",
  text.col = "red"
)
kpAbline(kp, chr = "chr6",
         v = c(29476935, 33231258),
         col = "blue", lty = 2, lwd = 1.5)
dev.off()

#### Supplementary Figure 1a - Meidian haploid coverage

cre_num_by_sample = read.table(paste0(input_dir,"/encode_overlaps_by_sample.tsv"), sep = "\t", header = T, stringsAsFactors = F, comment.char = "")

med_cov = read.table(paste0(input_dir,"median_FIRE_coverage_summary.txt"), sep = "\t", header = F, stringsAsFactors = F, comment.char = "")
colnames(med_cov) = c("sample", "coverage")
#primary_samples = 

return_sample_w_psid = function(x){
  split = strsplit(x, "_")[[1]]
  return(paste0(split[1], "_", split[2], "_", split[3]))
}

cre_num_by_sample$asm_full_id = apply(cre_num_by_sample[,1,drop = F], 1, return_sample_w_psid)

med_cov_primary = med_cov[which(med_cov$sample %in% cre_num_by_sample$asm_full_id),]

med_coverage = ggplot(med_cov_primary, aes(x = "", y = coverage)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  theme_classic() +
  labs(
    x = "",
    y = "Median haploid coverage"
  )

ggsave(
  filename = paste0(plots_output_dir,"median_coverage.png"),
  plot = med_coverage,
  width = 2,
  #height = 15,
  height = 4,
  dpi = 300)

## Supplemenrary Figure 1c -  Num peaks per sample

global_stats_long <- global_stats_tbl %>%
  pivot_longer(
    cols = c(num_nonhg38_peaks, num_nonCHM13_peaks),
    names_to = "Reference",
    values_to = "Num_not_rep"
  ) %>%
  mutate(
    Reference = recode(
      Reference,
      num_nonhg38_peaks = "GRCh38",
      num_nonCHM13_peaks = "CHM13"
    )
  )

hg38_chm13_not_rep_Num <- ggplot(
  global_stats_long,
  aes(y = Num_not_rep, x = Reference)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.20, size = 1, alpha = 0.5) +
  theme_classic() +
  ylab("Number of peaks not in reference") +
  xlab("")

hg38_chm13_not_rep_Num

ggsave(
  filename = paste0(plots_output_dir,"hg38_chm13_not_rep_NEW.png"),
  plot = hg38_chm13_not_rep_Num,
  width = 2,
  #height = 15,
  height = 3,
  dpi = 300) 


# Supplementary Figure 1b

orig_num_peaks_per_sample = fread(paste0(input_dir, "orig_num_peaks_per_sample.txt"), sep = "\t", header = F)

dt <- copy(orig_num_peaks_per_sample)

# HG00438_PS00991_ONT_1  ->  HG00438#1#
dt[, sample_id := paste0(sub("_.*", "", V1), "#", sub(".*_", "", V1), "#")]

# where a sample_id appears more than once, drop the ONT row(s)
dt <- dt[!(sample_id %in% sample_id[duplicated(sample_id)] & grepl("ONT", V1))]
orig_num_peaks_per_sample = as.data.frame(dt)

hg002_data = data.frame(rbind(c("HG002_HG002_1", 290635, "MATERNAL"), c("HG002_HG002_2", 281336, "PATERNAL")))
colnames(hg002_data) = c("V1", "V2", "sample_id")

orig_num_peaks_per_sample_w_hg002 = as.data.frame(rbind(orig_num_peaks_per_sample, hg002_data))
colnames(orig_num_peaks_per_sample_w_hg002) = c("sample_id_2", "orig_peak_count", "asm")

global_stats_tbl = left_join(global_stats_tbl, orig_num_peaks_per_sample_w_hg002[,c("orig_peak_count", "asm")], by = "asm")

global_stats_tbl$orig_peak_count = as.numeric(global_stats_tbl$orig_peak_count)

### add coverage info

id <- sub("_.*", "", med_cov_primary$sample)

med_cov_asm <- med_cov_primary[rep(seq_len(nrow(med_cov_primary)), each = 2), ]
med_cov_asm$asm <- paste0(rep(id, each = 2), "#", c(1, 2), "#")
rownames(med_cov_asm) <- NULL

med_cov_asm =rbind(med_cov_asm, c("HG002_HG002_1", 59, "MATERNAL"), c("HG002_HG002_2", 59, "PATERNAL"))

global_stats_tbl = left_join(global_stats_tbl, med_cov_asm[,c("coverage", "asm")], by = "asm")

global_stats_tbl$coverage = as.numeric(global_stats_tbl$coverage)

joined_w_cov_long <- global_stats_tbl %>%
  pivot_longer(
    cols = c(num_peaks, orig_peak_count),
    names_to = "peak_type",
    values_to = "peak_count"
  )

orig_vs_consensus_peaks = ggplot(joined_w_cov_long, aes(x = peak_type, y = peak_count)) +
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    fill = "grey90"
  ) +
  geom_jitter(
    aes(color = coverage),
    width = 0.12,
    size = 1.5,
    alpha = 0.7
  ) +
  scale_color_viridis_c(name = "Coverage") +
  scale_x_discrete(labels = c(
    num_peaks = "# consensus peaks",
    orig_peak_count = "# original peaks"
  )) +
  labs(
    x = NULL,
    y = "Number of peaks"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(color = "black"),
    legend.position = "right"
  )

ggsave(
  filename = paste0(plots_output_dir, "orig_vs_consenus_peak_count.png"),
  plot = orig_vs_consensus_peaks,
  width = 5,
  #height = 15,
  height = 4,
  dpi = 300) 

## Supplementary Figure 2



data <- data.frame(
  group=c("Ref", "OnePeak_OneAsm", "OnePeak_MultAsm", "MultPeak_MoreAsm", "MultPeak_AllAsm"),
  value=c(nrow(proc_cons_peaks_file[which(proc_cons_peaks_file$exists_in_CHM13 == T),]), 
          nrow(proc_cons_peaks_file %>%
                 filter(!exists_in_CHM13, num_asms_transferred_to == 1, num_asms_with_peak == 1)), 
          nrow(proc_cons_peaks_file %>%
                 filter(!exists_in_CHM13, num_asms_transferred_to > 1, num_asms_with_peak == 1)),
          nrow(proc_cons_peaks_file %>%
                 filter(!exists_in_CHM13, num_asms_transferred_to > num_asms_with_peak, num_asms_with_peak > 1)),
          nrow(proc_cons_peaks_file %>%
                 filter(!exists_in_CHM13, num_asms_transferred_to == num_asms_with_peak, num_asms_with_peak > 1))
))

# Basic piechart
ggplot(data, aes(x="", y=value, fill=group)) +
  geom_bar(stat="identity", width=1) +
  coord_polar("y", start=0) +theme_void() +
  scale_fill_brewer(palette="Spectral")

data_simplified <- data.frame(
  group=c("Ref", "NonRef, Assembly-specific", "NonRef, Non-Assembly-specific"),
  value=c(nrow(proc_cons_peaks_file[which(proc_cons_peaks_file$exists_in_CHM13 == T),]), 
          nrow(proc_cons_peaks_file %>%
                 filter(!exists_in_CHM13, num_asms_transferred_to == 1, num_asms_with_peak == 1)),
          nrow(proc_cons_peaks_file %>%
                 filter(!exists_in_CHM13, num_asms_transferred_to > 1, num_asms_with_peak == 1)) +
            nrow(proc_cons_peaks_file %>%
                   filter(!exists_in_CHM13, num_asms_transferred_to > num_asms_with_peak, num_asms_with_peak > 1)) +
            nrow(proc_cons_peaks_file %>%
                   filter(!exists_in_CHM13, num_asms_transferred_to == num_asms_with_peak, num_asms_with_peak > 1))
))

simplified_pie_chart = ggplot(data_simplified, aes(x="", y=value, fill=group)) +
  geom_bar(stat="identity", width=1) +
  coord_polar("y", start=0) +theme_void() +
  scale_fill_brewer(palette="Set3")

ggsave(
  filename = paste0(plots_output_dir, "pie_chart_simlified.png"),
  plot = simplified_pie_chart,
  width = 5,
  #height = 15,
  height = 4,
  dpi = 300) 

write.table(data_simplified, paste0(tables_output_dir, "pie_chart_simlified_data.tsv"), sep = "\t", col.names = T, row.names = F, quote = F)

### Supplementary Fig. 2b

cons_peak_asm_tbl = as.data.frame(table(proc_cons_peaks_file$consensus_peak_asm))

cons_peak_asm_tbl_ord = cons_peak_asm_tbl[order(-cons_peak_asm_tbl$Freq),]
cons_peak_asm_tbl_ord$percent = cons_peak_asm_tbl_ord$Freq/sum(cons_peak_asm_tbl_ord$Freq)*100

cdf_tbl <- cons_peak_asm_tbl_ord %>%
  #filter(Var1 != "CHM13") %>%
  mutate(
    cdf = cumsum(percent),
    rank = row_number()
  )

ggplot(cdf_tbl, aes(x = rank, y = cdf)) +
  geom_step() +
  labs(
    x = "Number of samples",
    y = "Percent of non-reference peaks added",
  ) +
  theme_classic()


cdf_tbl <- cons_peak_asm_tbl_ord %>%
  #filter(Var1 != "CHM13") %>%
  mutate(
    cdf = cumsum(percent),
    cum_freq = cumsum(Freq),
    rank = row_number()
  )

# Conversion factor: total counts / total percentage
conversion_factor <- sum(cdf_tbl[which(cdf_tbl$Var1 != "CHM13"),]$Freq) / sum(cdf_tbl[which(cdf_tbl$Var1 != "CHM13"),]$percent)

cdf_nonRef_peaks_added = ggplot(cdf_tbl, aes(x = rank, y = cdf)) +
  geom_step() +
  scale_y_continuous(
    name = "Cumulative % of consensus peaks",
    sec.axis = sec_axis(
      ~ . * conversion_factor - cdf_tbl[which(cdf_tbl$Var1 == "CHM13"),]$Freq,
      name = "Cumulative # of non-ref cons. peaks added"
    )
  ) +
  labs(x = "Number of assembly haplotypes") +
  theme_classic()


ggsave(
  filename = paste0(plots_output_dir, "cdf_number_of_non-ref_peaks_added.png"),
  plot = cdf_nonRef_peaks_added,
  width = 4/1.3,
  #height = 15,
  height = 3.5/1.3,
  dpi = 300) 

write.table(cdf_tbl,paste0(tables_output_dir, "cdf_number_of_non-ref_peaks_added_data.tsv"), sep = "\t", col.names = T, row.names = F, quote = F)

### Supplementary Figure 2c - Distance to closest gene


dist_to_closest_ALL_GENES = fread(paste0(input_dir,"All_peaks_asm_coordinates_CLOSEST_BASE_cat_GENE_annotations_nonHG002.bed"), sep = "\t", header = F)

dist_to_closest_ALL_GENES = dist_to_closest_ALL_GENES[which(dist_to_closest_ALL_GENES$V15 != -1),]

dist_to_closest_ALL_GENES$Ref_peak = FALSE
dist_to_closest_ALL_GENES[which(grepl("chr",dist_to_closest_ALL_GENES$V4) & !grepl("ATERNAL", dist_to_closest_ALL_GENES$V4)),]$Ref_peak = TRUE

dist_to_closest_ALL_GENES_one_row_per_peak = dist_to_closest_ALL_GENES %>%
  group_by(V4) %>%
  slice_min(V15, n = 1, with_ties = FALSE) %>%
  ungroup()

#dist_to_closest_ALL_GENES_one_row_per_peak_MHC = dist_to_closest_ALL_GENES_one_row_per_peak[which(dist_to_closest_ALL_GENES_one_row_per_peak$V4 %in%
#                                                                                                    all_mhc_peaks_nonRef_chm13$consensus_peak_id),]
#dist_to_closest_ALL_GENES_one_row_per_peak_MHC[,c("V4", "V15")]

#dist_to_closest_ALL_GENES_one_row_per_peak_MHC$log_dist = log10(dist_to_closest_ALL_GENES_one_row_per_peak_MHC$V15+1)
#hist(dist_to_closest_ALL_GENES_one_row_per_peak_MHC$log_dist, breaks = 100)
#abline(v = log10(1081), col = "red")




#dist_to_closest_ALL_GENES_new = fread(paste0(input_dir,"All_peaks_asm_coordinates_CLOSEST_BASE_cat_GENE_annotations_nonHG002.bed"), sep = "\t", header = F)
#dist_to_closest_ALL_GENES_new_neg_1 = dist_to_closest_ALL_GENES_new[which(dist_to_closest_ALL_GENES_new$V15 == -1),]
#dist_to_closest_ALL_GENES_new_neg_1$Ref_peak = FALSE
#dist_to_closest_ALL_GENES_new_neg_1[which(grepl("chr",dist_to_closest_ALL_GENES_new_neg_1$V4) & !grepl("ATERNAL", dist_to_closest_ALL_GENES_new_neg_1$V4)),]$Ref_peak = TRUE
#non_ref_neg_1_unique = unique(dist_to_closest_ALL_GENES_new_neg_1[,c("V4", "Ref_peak")])

dist_to_closest_ALL_GENES_gene = ggplot(dist_to_closest_ALL_GENES_one_row_per_peak, aes(x = V15, color = Ref_peak, fill = Ref_peak)) +
  geom_density(alpha = 0.5) +
  labs(
    x = "Distance to Closest Gene",
    y = "Density",
    color = "Group",
    fill = "Group"
  ) +
  scale_color_manual(
    values = c("FALSE" = "red", "TRUE" = "black"),
    labels = c("FALSE" = "NonRef", "TRUE" = "Ref")
  ) +
  scale_fill_manual(
    values = c("FALSE" = "red", "TRUE" = "darkgray"),
    labels = c("FALSE" = "NonRef", "TRUE" = "Ref")
  ) +
  theme_classic() +
  xlim(0, 100000)

ggsave(
  filename = paste0(plots_output_dir, "Distance_to_closest_gene_Ref_NonRef_ALL_GENES.png"),
  plot = dist_to_closest_ALL_GENES_gene,
  width = 4,
  #height = 15,
  height = 3,
  dpi = 300)

### Supp Fig 6b - MHC non-ref peaks

temp_chr = "chr6"
temp_start = 29476935
temp_end = 33231258

ref_peak_mhc = proc_cons_peaks_file[which(proc_cons_peaks_file$CHM13_chr == temp_chr & 
                                            proc_cons_peaks_file$CHM13_end >= temp_start & 
                                            proc_cons_peaks_file$CHM13_start <= temp_end),]
first_index = min(ref_peak_mhc$chr_order)
last_index = max(ref_peak_mhc$chr_order)

all_mhc_peaks = proc_cons_peaks_file[which(proc_cons_peaks_file$chr ==temp_chr & proc_cons_peaks_file$chr_order >=first_index &
                                             proc_cons_peaks_file$chr_order <= last_index),]

all_mhc_peaks_nonRef_chm13 = all_mhc_peaks[which(all_mhc_peaks$exists_in_CHM13 == F)]
all_mhc_peaks_nonRef_hg38 = all_mhc_peaks[which(all_mhc_peaks$exists_in_hg38 == F)]

table(all_mhc_peaks_nonRef_chm13$num_asms_transferred_to)

plot(all_mhc_peaks_nonRef_chm13$chr_order)

plot_df_mhc <- all_mhc_peaks_nonRef_chm13 %>%
  arrange(num_asms_transferred_to, num_asms_with_peak) %>%
  mutate(peak_order = factor(row_number()))

#plot_df <- proc_cons_peaks_file_nonRef %>% subset(chr=="chr6") %>%
#  arrange(num_asms_transferred_to, num_asms_with_peak) %>%
#  mutate(peak_order = factor(row_number()))

mhc_non_ref = ggplot(plot_df_mhc, aes(x = peak_order)) +
  geom_col(aes(y = num_asms_transferred_to, fill = "Asms transferred to"), width = 0.9) +
  geom_col(aes(y = num_asms_with_peak, fill = "Asms with peak"), width = 0.9) +
  scale_fill_manual(values = c("Asms transferred to" = "grey75", "Asms with peak" = "steelblue"),
                    name = NULL) +
  labs(x = "MHC non-ref peaks",
       y = "Number of assemblies transferred to") +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "top") + ylim(0,78)

ggsave(
  filename = paste0(plots_output_dir, "MHC_chr6_nonRef_Num_Asms_transferred_to.png"),
  plot = mhc_non_ref,
  width = 3,
  #height = 15,
  height = 3,
  dpi = 300)


            
