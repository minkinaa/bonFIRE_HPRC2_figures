# Plasmid Fiber-seq: figure code and data

This folder regenerates the plasmid Fiber-seq figures of the paper: **Fig. 4** (a–e) and **Supplementary Fig. X**
(a–i). It recomputes every statistic and redraws every data panel from small tables, then checks each number
against the published figures.

## Run

```bash
conda env create -f environment.yml
conda activate plasmid-fiberseq-figures
bash run_all.sh
```

The panels are written to `output/main_figure/` and `output/supplementary_figure/` (PDF with editable text, plus a PNG
preview), with a `statistics.tsv` per figure. The run ends with `check_numbers.py`, which compares 65 numbers with
the values printed in the figures, legends and Methods (`expected_numbers.tsv`). It takes about one minute on one
CPU.

## Layout

```
main_figure/            Fig. 4: data/, statistics.py, one script per panel
supplementary_figure/   Supplementary Fig. X: data/, statistics.py, one script per panel
plotstyle.py            shared style (Nature sizes, palette) and helpers
upstream/               the scripts that made the data tables from the reads (for reading; see upstream/README.md)
fonts/                  Arimo (Arial metrics; SIL Open Font License), used when Arial is not installed
```

Each figure's `statistics.py` runs first and writes per-peak calls that the panel scripts plot. The supplementary
scripts also read `main_figure/data/` and its calls (panels b–g use the same peaks).

## Panels

| Panel | Script | Data | Statistics |
|---|---|---|---|
| Fig. 4a | `main_figure/statistics.py` (the panel is a diagram; its numbers come from here) | `peaks.tsv`, `four_allele_peaks.tsv` | accessible allele: one-sided exact McNemar vs a backbone window, BH; allelic difference: Fisher exact, BH |
| Fig. 4b | `fig4b_genomic_vs_plasmid.py` | `peaks.tsv` | Spearman ρ, 10,000 peak bootstraps |
| Fig. 4c | `fig4c_driver_effect.py` | `four_allele_peaks.tsv` | Pearson r, 10,000 peak bootstraps |
| Fig. 4d, e | `fig4de_example_loci.py` | `example_loci*.tsv`, `MA0139.2.meme`, `MA0076.3.meme` | none |
| Supp. a | `suppa_library_optimization.py` | `library_*.tsv` | Wilcoxon signed-rank, exact |
| Supp. b–d | `suppbcd_hek293t.py` | `hek293t_loci.tsv` | Fisher exact, BH; Spearman ρ |
| Supp. e | `suppe_reads_with_fire.py` | `hek293t_loci.tsv` | none |
| Supp. f, g | `suppfg_driver_haplotype_effect.py` | `four_allele_peaks.tsv` | likelihood-ratio tests with overdispersion, BH; Pearson r |
| Supp. h | `supph_ctcf_motif.py` | `motif_footprint_peaks.tsv` | Fisher exact, BH |
| Supp. i | `suppi_nonctcf_motif.py` | `motif_footprint_peaks.tsv` | two-sided exact binomial |

The exact rules are in each `statistics.py` header.

## Data tables

Peaks are named by their CHM13 coordinates, `chrom_start_end` (start 0-based). Each peak was cloned as
alleles named for their HPRC haplotype and the driver variant: the driver haplotype with it (`driver_plus`,
natural), the non-driver haplotype without it (`nondriver_minus`, natural) and, for four-allele peaks, the two
synthetic swaps. "FIRE reads" are reads with at least one FIRE element over the inserted peak sequence; ΔFIRE is a
difference in that share.

| Table | Rows | Content |
|---|---|---|
| `main_figure/data/peaks.tsv` | 2,179 peaks | alleles designed; HPRC genomic FIRE share of each haplotype clade; plasmid reads and FIRE reads of the two natural alleles; reads with FIRE on the insert only / on the backbone only (McNemar input) |
| `main_figure/data/four_allele_peaks.tsv` | 423 peaks | reads and FIRE reads of all four alleles |
| `main_figure/data/example_loci.tsv` | 2 peaks | insert length, y scale, motif band, logo sequences and motif placement for Fig. 4d, e |
| `main_figure/data/example_loci_tracks.tsv` | per base | % reads with FIRE / with a TF footprint, genomic (2 haplotypes) and plasmid (4 alleles); plasmid backbone FIRE; position in bp from the insert centre |
| `main_figure/data/example_loci_variants.tsv` | 8 variants | position, alleles, haplotype carrying the allele rarer in HPRC |
| `supplementary_figure/data/library_*.tsv` | | full-length reads per construct (±SV40, before / after transfection); nucleosomes per read; plasmid vs genomic reads after PlasmidSafe |
| `supplementary_figure/data/hek293t_loci.tsv` | 2,501 peaks | HEK293T genotype at the peak; reads and FIRE reads of each natural allele (all library peaks: the BH correction ran over every comparable one) |
| `supplementary_figure/data/motif_footprint_peaks.tsv` | 439 peaks | strongest driver-altered motif (CTCF first), gained / lost; reads and footprint reads over the motif on the alleles with and without the driver variant |

## Not regenerated here

- The diagram in Fig. 4a, and the haplotype tree, alignment and % FIRE heatmap above Fig. 4d, e. Code for the
  heatmap block comes from the HPRC haplotype analysis and will be added separately by its author.
- Page layout: panels were arranged in Adobe Illustrator. The panel files here are at print size, positioned as in the
  final figures, with editable text.
- Three choices were made after looking at the data. Each is labelled in the `statistics.py` header that uses it:
  - the |ΔFIRE| ≥ 0.05 floor in Supp. c;
  - the size rule for "wrong driver" in Supp. g;
  - the inclusion of XL9 (chr6_32451902_32452150) in Supp. g.

## Raw data and software

- Plasmid library Fiber-seq (PS01892) and the ±SV40 pool recovered from HEK293T (PS01779): NCBI SRA BioProject
  PRJNA1567339.
- HPRC Fiber-seq, HEK293T genomic Fiber-seq (PS01332), the pre-transfection pool (PS01778) and the short-digest
  library (PS01760): see the paper's Data availability statement.
- Read processing used pbmm2, fibertools-rs, FiberHMM 2.12.0 and FIMO; versions and settings are in the Methods.
  Motif logos: JASPAR 2026 (CC BY 4.0).
