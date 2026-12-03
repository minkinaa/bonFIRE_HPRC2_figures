This folder regenerates the SVbyEye figures of the paper: Figure 7a and Supplementary Figure 6d.\
It also contains directions to use Immuannot to call HLA haplotypes, which were required to localize and type\
HLA genes within each donor-specific assembly.

Figure 7a input: LTR13_coords.csv & LTR13_12kb_coords.bed
Samples visualized: HG00621#2#CM087865.1, HG02135#1#CM088309.1, HG02132#1#CM086897.1
Supplementary Figure 6d input: DQB1_TSS-6+17+LTRs.fa

## HLA allele calling with Immuannot
[Immuannot](https://pubmed.ncbi.nlm.nih.gov/38328160/) available at [https://github.com/YingZhou001/Immuannot](https://github.com/YingZhou001/Immuannot)

Input: haplotype assemblies in .fa format\
Reference directory: Data-2024Feb02 (IMGT database, provided with Immuannot package)\
Output: single main isoform annotation as .gtf.gz + intermediate files<p>
A summarized list of all final haplotype calls, by ImmuAnnot for the HPRC samples, with gene start/end locations in native assembly space, is available on [Zenodo link]

## All vs all alignment with minimap2
1. Create input csv file with the sequence to pull in each assembly's native coordinate system\
      The following columns are required: filename.fa, contig_id, start, end<p>

2. Pull fasta from alignments for given coordinates in each using getseq_givencoord.py, which requires the following:
   - Directory of assemblies (edit in .py file)
   - Input CSV file (user prompt)
   - Output file name (user prompt)
   - Cushion (user prompt) -- symmetrical padding on either side of coordinates given, can use "0".<p>
3. Getseq_givencoord.py produces a joint fasta file ('input.fa' here) with sequence from every assembly in the directory.<p>
4. All vs all alignment using minimap:\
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
 Pileup data was 
