# Plasmid Fiber-seq: figure code and data

This folder regenerates the plasmid Fiber-seq figures of the paper: **Fig. 4** (a–e), **Supplementary Fig. 4**
(a–i) and the **XL9 and LTR13 locus figures**. It recomputes every statistic and redraws every data panel from small
data tables.

## Run

```bash
conda env create -f environment.yml
conda activate plasmid-fiberseq-figures
bash run_all.sh
```

This takes about 30 seconds on one CPU. The panels are written to `output/main_figure/`,
`output/supplementary_figure/` and `output/locus_figures/` as PDF with editable text, plus a PNG preview. Each
figure folder also gets:

- `statistics.tsv`: every number shown in the figure or its legend, formatted as in the figure, with the unrounded
  value, the n and the test;
- the per-peak calls behind the plots, for example `peak_calls.tsv`, which gives the accessible alleles, the
  informative peaks and the Fisher q-value of each peak, and `xl9_molecule_calls.tsv`, which gives the CTCF and NFI
  binding call of each XL9 molecule.

## Layout

```
main_figure/            Fig. 4: data/, statistics.py, one script per panel
supplementary_figure/   Supplementary Fig. 4: data/, statistics.py, one script per panel
locus_figures/          XL9 and LTR13 locus figures: data/, statistics.py, one script per figure
plotstyle.py            shared style (sizes, palette) and helpers
locus_tracks.py         drawing shared by the locus-track figures (Fig. 4d, e, XL9 and LTR13 tracks)
supplementary_table/    the designed oligo library as a table (see supplementary_table/README.md)
references/             plasmid reference sequences for the SRA reads (see references/README.md)
upstream/               the scripts that made the data tables from the reads (for reading; see upstream/README.md)
fonts/                  Arimo (Arial metrics; SIL Open Font License), used when Arial is not installed
```

Each figure's `statistics.py` runs first and writes per-peak calls that the panel scripts plot. The supplementary
scripts also read `main_figure/data/` and its calls (panels b–g use the same peaks).

## Panels

| Panel | Script | Output | Data | Statistics |
|---|---|---|---|---|
| Fig. 4a | `main_figure/statistics.py` (the panel is a diagram; its numbers come from here) | `statistics.tsv`, panel a | `peaks.tsv`, `four_allele_peaks.tsv` | accessible allele: one-sided exact McNemar vs a backbone window, BH; allelic difference: Fisher exact, BH |
| Fig. 4b | `fig4b_genomic_vs_plasmid.py` | `fig4b.pdf` | `peaks.tsv` | Spearman ρ, 10,000 peak bootstraps |
| Fig. 4c | `fig4c_driver_effect.py` | `fig4c.pdf` | `four_allele_peaks.tsv` | Pearson r, 10,000 peak bootstraps |
| Fig. 4d, e | `fig4de_example_loci.py` | `fig4d.pdf`, `fig4e.pdf` | `example_loci*.tsv`, `MA0139.2.meme`, `MA0076.3.meme` | none |
| Supp. a | `suppa_library_optimization.py` | `suppa.pdf` | `library_*.tsv` | Wilcoxon signed-rank, exact |
| Supp. b–d | `suppbcd_hek293t.py` | `suppbcd.pdf` | `hek293t_loci.tsv` | Fisher exact, BH; Spearman ρ |
| Supp. e | `suppe_reads_with_fire.py` | `suppe.pdf` | `hek293t_loci.tsv` | none |
| Supp. f, g | `suppfg_driver_haplotype_effect.py` | `suppfg.pdf` | `four_allele_peaks.tsv` | likelihood-ratio tests with overdispersion, BH; Pearson r |
| Supp. h | `supph_ctcf_motif.py` | `supph.pdf` | `motif_footprint_peaks.tsv` | Fisher exact, BH |
| Supp. i | `suppi_nonctcf_motif.py` | `suppi.pdf` | `motif_footprint_peaks.tsv` | two-sided exact binomial |
| XL9 single molecules | `locus_figures/xl9_single_molecules.py` | `xl9_molecules.pdf` | `xl9_molecules.tsv`, `xl9_molecule_features.tsv` | none (binding-state counts) |
| XL9 co-binding | `locus_figures/xl9_single_molecules.py` | `xl9_cobinding.pdf` | as above | conditional maximum-likelihood odds ratio, exact 95% CI, two-sided Fisher exact |
| XL9 tracks | `locus_figures/xl9_tracks.py` | `xl9_tracks.pdf` | `xl9_tracks.tsv`, `xl9_variants.tsv`, `xl9_motifs.tsv`, `MA1527.2.meme` | none |
| LTR13 tracks | `locus_figures/ltr13_tracks.py` | `ltr13_tracks.pdf` | `ltr13_tracks.tsv`, `ltr13_locus.tsv` | none |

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
| `locus_figures/data/xl9_molecules.tsv` | 946 molecules | XL9 plasmid reads spanning both motif cores: allele, read name, aligned span, row in the published stacks |
| `locus_figures/data/xl9_molecule_features.tsv` | per feature | FiberHMM footprints (with length) and accessible patches (MSPs) of each molecule inside the plotted window, contig coordinates |
| `locus_figures/data/xl9_alleles.tsv`, `xl9_motif_cores.tsv` | 4, 2 | allele labels (haplotype, rs9271562 base, natural / synthetic, motifs intact / disrupted); the CTCF and NFI cores used for the binding calls |
| `locus_figures/data/xl9_tracks.tsv`, `xl9_variants.tsv`, `xl9_motifs.tsv`, `xl9_locus.tsv` | per base | as the Fig. 4d, e tables, in bp from the driver variant; variant lines per allele; the CTCF and NFI motifs and the sequences under their logos |
| `locus_figures/data/ltr13_tracks.tsv`, `ltr13_locus.tsv` | per base | % reads with FIRE / with a TF footprint over the LTR13, genomic and plasmid, in bp from the LTR13 5' end; reads behind each track; CTCF motif position |

## Supplementary table

`supplementary_table/` holds the oligo pool as submitted to Twist Bioscience: 6,000 oligos across the 2,501 designed
loci, with the ordered sequence, the allele role and the CHM13 coordinates of each, as a workbook and as the two
sheets in TSV. It is design information, not an output of the figure code, so `run_all.sh` does not touch it.

## Raw data and software

- Plasmid library Fiber-seq (PS01892) and the ±SV40 pool recovered from HEK293T (PS01779): NCBI SRA BioProject
  PRJNA1567339.
- HPRC Fiber-seq, HEK293T genomic Fiber-seq (PS01332), the pre-transfection pool (PS01778) and the short-digest
  library (PS01760): see the paper's Data availability statement.
- Read processing used pbmm2, fibertools-rs, FiberHMM 2.12.0 and FIMO; versions and settings are in the Methods.
  Motif logos: JASPAR 2026 (CC BY 4.0).
