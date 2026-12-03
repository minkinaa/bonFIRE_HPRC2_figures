##HLA allele calling with Immuannot
from https://github.com/YingZhou001/Immuannot

Input: haplotype assemblies in .fa format
Reference directory: Data-2024Feb02 (IMGT database, provided with Immuannot package)
Output: single main isoform annotation
A summarized list of all final haplotype calls, by ImmuAnnot for the HPRC samples, with gene start/end locations in native assembly space, is available on _______.

##Alignment with minimap2
1. Pulled fasta from alignments for given coordinates in each using getseq_givencoord.py (below)
   Input CSV file requires ****
3. All vs all alignment using minimap:
   minimap2 -t ‘nproc’ -x asm20 -c --eqx -D -P --dual=no input.fa intput.fa > output.paf

## SVbyEye visualization in R
library(SVbyEye)
library(ggplot2)

paf.table <- readPaf(paf.file = "output.paf")
seqnames.order <-c("HG02257#2#CM089260.1", "HG02486#2#CM088219.1", ...) # contigs to include in the order shown; optional
plotAVA(paf.table = paf.table, binsize = 100, seqnames.order = seqnames.order, perc.identity.breaks = c(90, 95, 99, 99.9))
