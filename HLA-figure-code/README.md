This folder regenerates the HLA-related figures of the paper (Figures 5-7 + Supplementary Figures 5 & 6), or links to code covered in other sections as appropriate. [phylo-fire](https://github.com/vollgerlab/phylo-FIRE) and [expression-analysis](expression-analysis). It also contains directions to use Immuannot to call HLA haplotypes, which were required to localize and type HLA genes within each donor-specific assembly.

| Figure  | File | Description |
|---|---|---|
| Figure 5 |[`Extended_Supp_Table1_MHC_drivers.xlsx`](Extended_Supp_Table1_MHC_drivers.xlsx) | Additional information on the MHC driver peaks and variants | 
| Figure 6b | [https://github.com/vollgerlab/phylo-FIRE](https://github.com/vollgerlab/phylo-FIRE) | `phylo-FIRE` github link |
| Figure 6c, f | [input_table_here](input_table_here) | Input data for [Plasmid-fiber-seq-code](Plasmid-fiber-seq-code) |
| Figure 6e | [expression-analysis](expression-analysis) | Code and input data provided |
| Figure 7a | [`LTR13_12kb.fa`](LTR13_12kb.fa) & [`LTR13_12kb_coords.bed`](LTR13_12kb_coords.bed) | `minimap2` and `fire-window` input files; data provided from all samples but visualized only HG00621#2#CM087865.1, HG02135#1#CM088309.1, & HG02132#1#CM086897.1 |
| Figure 7b | [`Data_7b_AOU.csv`](Data_7b_AOU.csv) & [`Data_7b_HPRC.csv`](Data_7b_HPRC.csv) | Data tables with frequency of LTR13 in AllOfUs and LTR13 + HLA-DQB1 haplotype for HPRC samples |
| Figure 7c, d | [input_table_here](input_table_here) | Input data for [Plasmid-fiber-seq-code](Plasmid-fiber-seq-code) |
| Figure 7e | [expression-analysis](expression-analysis) | Code and input data provided |
| Supplementary Figure 6a/b| [`Code_Fig1_Fig2_Supp1-3_6.R`](Code_Fig1_Fig2_Supp1-3_6.R) | from [bonFIRE_genome_wide_analysis]([bonFIRE_genome_wide_analysis]) |
| Supplementary Figure 6d | [`DQB1_TSS-6+17+LTRs.fa`](DQB1_TSS-6+17+LTRs.fa) & [`DQB1_TSS-6+17kb+LTRs.bed`](DQB1_TSS-6+17kb+LTRs.bed) | `minimap2` and `fire-window` input files; only includes samples HG00621#2#CM087865.1, HG02135#1#CM088309.1, & HG02132#1#CM086897.1 |

Provided are the input .fa files for convenience; the start and end coordinates for `getseq_givencoord.py` can also be regenerated from the `fire-window` input coordinates if desired.

## HLA allele calling with Immuannot
[Immuannot](https://pubmed.ncbi.nlm.nih.gov/38328160/) available at [https://github.com/YingZhou001/Immuannot](https://github.com/YingZhou001/Immuannot)

- Input: haplotype assemblies in .fa format
- Reference directory: Data-2024Feb02 (IMGT database, provided with Immuannot package)
- Output: single main isoform annotation as .gtf.gz + intermediate files
  
[Immuannot_HPRC_summary.csv](Immuannot_HPRC_summary.csv) is a summarized list of all haplotype calls + gene start/end locations for the HPRC samples + CHM13, GRCh38, HG002, and HG005 in native assembly space for convenience.

## All vs all alignment with minimap2
1. Create input csv file with the sequence to pull in each assembly's native coordinate system\
      The following columns are required: filename.fa, contig_id, start, end\
      Immuannot provides coordinates for genes, exons, introns, and other features.<p>

3. Pull fasta from alignments for given coordinates in each using getseq_givencoord.py, which requires the following:
   - Directory of assemblies (edit in .py file)
   - Input CSV file (user prompt) from #1
   - Output file name (user prompt)
   - Cushion (user prompt) -- symmetrical padding on either side of coordinates given, can use "0".<p>
4. Getseq_givencoord.py produces a joint fasta file ('input.fa' here) with sequence from every assembly in the directory.<p>
5. All vs all alignment using minimap:\
   `minimap2 -t ‘nproc’ -x asm20 -c --eqx -D -P --dual=no input.fa intput.fa > output.paf`

## SVbyEye visualization in R
[SVbyEye](https://academic.oup.com/bioinformatics/article/41/6/btaf332/8157875) available at [https://github.com/daewoooo/SVbyEye](https://github.com/daewoooo/SVbyEye)<p>

The following basic code was used (with binsize changed based on overall size of alignment):
```
 library(SVbyEye)
 library(ggplot2)

 paf.table <- readPaf(paf.file = "output.paf")

 #Optional: contigs to include in order shown
 seqnames.order <-c("HG02257#2#CM089260.1", "HG02486#2#CM088219.1", ...)

plotAVA(
  paf.table = paf.table,
  binsize = 100,
  seqnames.order = seqnames.order,
  perc.identity.breaks = c(90, 95, 99, 99.9)
)
 ```
 ## Fiber-seq pileup overlay
[`fire-window`](https://github.com/mrvollger/fire-window) was used to pull Fiber-seq pileup data, which was then overlaid on the SVbyEye data using Adobe Illustrator. 

1. Create pileup data from .cram files using `ft-pileup` ([detailed instructions](https://fiberseq.github.io/index.html))
2. Run [`fire-window`] ([detailed instructions](https://github.com/mrvollger/fire-window))
- Input: .bed file containing chrom (contig ID), start, end, and path/to/pileup/data
- Output: .pdf file with pileup data annotated by chrom:start-end. 
3. Overlay in Adobe Illustrator: If the coordinates match exactly between the original coordinate .csv and the fire-window .bed input, the fire-window base line should match the SVbyEye coordinates, although sometimes pileup bins at the edges can overhang this line slightly. 
