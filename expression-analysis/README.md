# Haplotype-specific expression analysis

Prepare donor-specific CAT/ImmuAnnot reference annotations, align Kinnex full-length non-concatemer (FLNC) reads to diploid assemblies, and classify collapsed isoforms with Pigeon. The two allele-specific expression (ASE) analyses use a shared gene-level expression matrix and phased variant inputs.

| Order | Script or input | Result |
|------------------------|------------------------|------------------------|
| 1 | [`prepare_haplotype_gtfs.py`](prepare_haplotype_gtfs.py) | One prepared GTF per donor and haplotype |
| 2 | [`run_isoseq_collapse_pigeon.py`](run_isoseq_collapse_pigeon.py) | Diploid alignments, collapsed isoforms, and one Pigeon classification per haplotype |
| 3 | [`build_pigeon_gene_matrix.py`](build_pigeon_gene_matrix.py) | Gene-level CPM matrix for both downstream R scripts |
| 4a | [`individual_ASE.R`](individual_ASE.R) | Individual-variant ASE tables |
| 4b | [`cis_ASE.R`](cis_ASE.R) | Cis-set ASE tables and Fig. 3i–j PDFs |
| 5 | [`PairedExpressionAnalysis.R`](PairedExpressionAnalysis.R) [`lollipop.R`](lollipop.R)  | Graph individual-variant ASE results, Fig. 6d, 6e and Fig. 7e plots 

Steps 4a and 4b can run independently once all four ASE inputs are ready.

## Environments

| Stage | Requirements |
|------------------------------------|------------------------------------|
| Annotation preparation | Python 3.9 or later and `gffread` on `PATH` |
| Alignment, Collapse, and Pigeon | Python 3.9 or later. Current stable releases as of December 1, 2026: [`pbmm2` 26.2.0](https://github.com/PacificBiosciences/pbmm2/releases/tag/v26.2.0), [`isoseq` 26.2.0](https://isoseq.how/), [`pigeon` 26.2.0](https://isoseq.how/classification/pigeon.html) (package `pbpigeon`), [`samtools` 1.24](https://www.htslib.org/doc/1.24/samtools.html), and [`pbtk` 3.5.0](https://github.com/PacificBiosciences/pbtk/releases/tag/v3.5.0) for `pbindex` and `pbmerge` (`pbmerge` is required for multiple FLNC BAMs) |
| Gene expression matrix | Python 3.9 or later |
| Individual-variant ASE | R and the packages `dplyr` (≥ 1.1.1), `tidyr`, `janitor`, `readr`, and `stringr` |
| *Cis*-set ASE | The same R packages plus `ggplot2`, `gridExtra`, `survival`, and `scales`. PDF rendering uses R's Cairo support and requests Helvetica. |
| Graphs | R and the packages `tidyverse`, `ggbeeswarm`, and `ggrepel`

All Python scripts use the standard library. Activate the corresponding module or Conda environment before each stage and check that the listed executables are on `PATH`.

Install the R packages for both analyses and verify Cairo support:

``` bash
Rscript -e 'install.packages(c("dplyr", "tidyr", "janitor", "readr", "stringr", "ggplot2", "gridExtra", "survival", "scales", "ggbeeswarm"), repos = "https://cloud.r-project.org")'
Rscript -e 'stopifnot(packageVersion("dplyr") >= "1.1.1", capabilities("cairo"))'
```

## Input manifest

Run the Python commands below from `expression-analysis/`. Both scripts read [`HPRC_integrated.fofn`](HPRC_integrated.fofn), a tab-separated manifest with one `hap1` and one `hap2` row per donor.

| Column | Contents |
|------------------------------------|------------------------------------|
| `sample` | Donor ID |
| `haplotype` | `hap1` or `hap2` |
| `cat_gff3` | Haplotype-specific CAT GFF3, optionally gzip-compressed |
| `immuannot_gtf` | Matching ImmuAnnot GTF, optionally gzip-compressed |
| `diploid_fasta` | Diploid assembly FASTA, shared by both donor rows |
| `flnc_bams` | Comma-separated list of original FLNC BAMs, shared by both donor rows |
| `n_flnc_bams` | Informational count of FLNC BAMs |

The checked-in paths are relative to the manifest directory. Place or link the data under the indicated `HPRC/` paths, or substitute absolute paths in a local copy of the FOFN. Each FASTA needs an adjacent `.fai` index. Create missing indexes with `samtools faidx path/to/diploid.fa` and check that the prepared GTF contig names match the FASTA. Keep the `hap1` and `hap2` labels consistent across the annotations, assembly and phased genotypes.

## 1. Prepare haplotype annotations

``` bash
python prepare_haplotype_gtfs.py HPRC_integrated.fofn updated_gtfs 8 \
  --remove-genes HLA-DRB9,HLA-DPA3,MICB,HLA-DRB5,HLA-DRB6
```

The gene list is the set of genes that we removed for this analysis. `--remove-genes` accepts comma-separated exact gene names. Omit the flag to retain all genes after annotation merging. The optional positional `8` requests eight parallel donor workers.

The script converts CAT GFF3 to GTF, constructs strand-consistent CAT gene models, replaces CAT models whose gene names are represented in ImmuAnnot, and removes the specified gene models regardless of source. The final GTF contains gene, transcript, and exon records. Outputs under `updated_gtfs/` include:

- `<sample>_<haplotype>.cat.clean_filtered.gtf`
- `selected_pairs.tsv`, which records annotation-pair selection
- `update_report.tsv`, which records per-pair status, feature counts, and errors

## 2. Align FLNC reads, collapse isoforms, and classify with Pigeon

``` bash
python run_isoseq_collapse_pigeon.py \
  --manifest HPRC_integrated.fofn \
  --gtf-dir updated_gtfs \
  --outdir collapse_pigeon_results \
  --sample HG00438 \
  --threads 8
```

Use `--sample` for one donor per Slurm array task, or omit it to process all donors sequentially. The script groups the two haplotype rows by sample and verifies that their FASTA and FLNC BAMs agree. It aligns each FLNC library to the full diploid assembly using the pbmm2 ISOSEQ preset and merges libraries when needed. Iso-Seq Collapse runs once per donor on the full aligned BAM. Pigeon classifies the collapsed isoforms against each prepared haplotype annotation without applying `pigeon filter`.

Key outputs under `collapse_pigeon_results/<sample>/`:

- `alignment/<sample>.diploid.aligned.bam`
- `collapse/<sample>.collapsed.gff` and `collapse/<sample>.collapsed.flnc_count.txt`
- `pigeon/hap1/<sample>_hap1_classification.txt` and `pigeon/hap2/<sample>_hap2_classification.txt`
- `run.log` and, after a successful run, `PIPELINE.COMPLETE`

## 3. Build the gene expression matrix

Run this after Pigeon classification has finished for the donors you want to analyze.

``` bash
python build_pigeon_gene_matrix.py \
  --fofn HPRC_integrated.fofn \
  --outdir collapse_pigeon_results \
  --gtf-dir updated_gtfs \
  --workers 8 \
  --strict
```

The script reads `<outdir>/<sample>/pigeon/<hap>/<sample>_<hap>_classification.txt` and uses the prepared GTFs in `--gtf-dir` to identify the contigs for each haplotype. It sums Pigeon's `fl_assoc` counts by assigned gene and normalizes to CPM using the total assigned count for each donor and haplotype. The matrix is written to `<outdir>/expression_unfiltered/matrix_gene_nofilter.tsv`.

`--outdir` defaults to `collapse_pigeon_results`. Use `--fofn` with `--strict` for a cohort run so that missing or invalid donor-haplotype results cause the command to fail without replacing an existing matrix. `--workers` controls parallel processing.

## 4. Run the ASE analyses

Both R scripts use the generated matrix and three separately prepared genomic input tables (available on Zenodo). Place these four files in the ASE working directory or set their paths in the configuration section at the top of each R script.

| File | Expected contents |
|------------------------------------|------------------------------------|
| `matrix_gene_nofilter.tsv` | Columns `sample`, `hap`, `gene_id`, `method`, `reads`, `cpm`, and `n_isoforms`. The scripts use `method == "pigeon"` and join `gene_id` to the gene name in the TSS table. Provide one record per donor, haplotype, and gene for Pigeon. |
| `target_snps.phased_ref_alt_hets.tsv` | Phased heterozygous variants by donor and interval. Fields used include `sample`, `gt`, `variant_id`, `pos`, `ps`, and `bed_chrom`, `bed_start`, `bed_end`, `bed_id`. Interval IDs identify driver or control peaks. |
| `variants.driver.hg38.bed` | Headerless nine-column driver-variant BED. The fourth column encodes `peak:identifier:REF>ALT`. |
| `ranges.genes_tss.500kb.tsv` | Nearby genes and TSS distances by interval. Fields used include `bed_chrom`, `bed_start`, `bed_end`, `bed_id`, `gene_id`, `gene_name`, `gene_type`, and `abs_tss_distance`. |

Run both scripts from the directory containing the four input files. From `expression-analysis/`, set the paths as shown:

``` bash
scripts_dir="$PWD"
cd /path/to/ase-inputs
Rscript "${scripts_dir}/individual_ASE.R"
Rscript "${scripts_dir}/cis_ASE.R"
```

You can also edit the input and output paths in the configuration section at the top of each R script.

### Cis-set ASE and Fig. 3i–j

Groups phased alleles into cis sets and tests paired haplotype CPM for nearby protein-coding genes with at least five paired donors. For driver peaks, the cis set must include a nominated driver variant. The script retains one cis set per peak based on usable paired measurements before Benjamini–Hochberg correction. It writes the following files to `out/` by default:

- `ase_cis_stats_complete.tsv`
- `figure3_ase_statistics.tsv`
- `bed_ase_fraction_plot_and_table_transparent.pdf`
- `bed_ase_fraction_table.pdf`
- `cis_summary_ecdf_plot_and_table_transparent.pdf`
- `cis_summary_cdf_difference_plot_and_table_transparent.pdf`

### Individual-variant ASE

Tests paired haplotype CPM across carriers for each interval, phased heterozygous variant, and nearby protein-coding gene. Tests require at least two paired observations and nonzero variance, with Benjamini–Hochberg correction across variant–gene tests. The script writes these tables to the working directory by default:

- `individual_ase_variant_paired_unfiltered.tsv`
- `individual_variant_support_unfiltered.tsv`
- `individual_ase_variant_stats_unfiltered.tsv`

## 5. Graph results in R

A. Boxplot graphs of per-gene allele-specific expression as percent change in cpm

Takes as input [`matrix_gene_nofilter.tsv`](matrix_gene_nofilter.tsv) and an `allele matrix.tsv` derived from [`target_snps.phased_ref_alt_hets.tsv`](target_snps.phased_ref_alt_hets.tsv) or HLA haplotypes (with columns sample, hap, and allele, where allele is either "REF" or "ALT"), and graphs box-and-whisker plots that display the percent change in cpm comparing ALT and REF haplotypes for each heterozygous individual. Can handle multiple genes at once. Also calculates the two tailed p value +/- BH multiple comparisons correction.

<b>To replicate Figure 6e, use [`XL9_hets_alleles.csv`](XL9_hets_alleles.csv). To replicate figure 7e, use [`LTR13_hets_alleles.csv`](LTR13_hets_alleles.csv) 6d, 6e and Fig. 7e</b>

B. Lollipop graph of allele-specific expression in a given region 

Takes as input [`individual_ase_variant_stats_unfiltered.tsv`](individual_ase_variant_stats_unfiltered.tsv) and graphs each gene's mean allele-specific expression as a lollipop.\
<b>To replicate Fig. 7e, use variant `chr6:32622634:G>A`.</b>\
Stalk height indicates the mean of percent change in cpm [(ALT-REF)/REF per haplotype].\
Size and color of the dot indicate statistical significance (p-value from individually calculated two tailed t-test and FDR after BH correction).

OpenAI’s Codex was used to assist with consolidating existing expression-analysis scripts and drafting the workflow documentation. Anthropic's Claude and Google's Gemini were used for the R code in 5. The authors are responsible for the released code and its outputs.
