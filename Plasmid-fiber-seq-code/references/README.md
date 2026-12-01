# Plasmid reference sequences

The plasmid Fiber-seq reads in NCBI SRA BioProject **PRJNA1567339** are unaligned HiFi BAMs, with m6A calls carried
in the `MM`/`ML` tags. These are the references they were aligned to (pbmm2, HiFi preset). Two runs, one reference
set each.

| SRA run | Library | Instrument | Reference |
|---|---|---|---|
| PS01892 | main library: 6,000 alleles of 2,501 HPRC elements (Fig. 4, Supplementary Fig. 4 b–i) | PacBio Revio | `PS01892_main_library/` |
| PS01779 | 20-construct ±SV40 pool, including LTR13 (construct `HERV`); Supplementary Fig. 4a | PacBio Vega | `PS01779_LTR13_pool/` |

## PS01892_main_library

| File | Content |
|---|---|
| `alleles.fa.gz` | 6,000 full-plasmid contigs, one per designed allele. Each is the whole circular plasmid written starting at the vector cut site used to linearize the library (NotI), so the insert begins at position 3,617 in every contig. |
| `inserts.fa` | the 6,000 inserted element sequences alone, same contig names |
| `allele_index.tsv` | one row per contig: oligo name, CHM13 `peak_id`, `role`, insert start / end / length (0-based, half-open), contig length, Gibson arm ends, and the paralog and length-difference flags |
| `corrected_backbone.fasta` | the 4,774 bp vector backbone as read out of the sequencing data; this is the backbone present in every allele contig |
| `pGL4.11c_SV40.gb` | annotated design map of the vector (4,730 bp), for annotation only. It differs from `corrected_backbone.fasta`: the design map carries one fewer copy of the SV40 72-bp enhancer repeat, which is unstable in *E. coli*. Align to `alleles.fa.gz`, not to this file. |

Contig names are `<chr>_<pos>_d<n>_<role code>_<HPRC sample>_<haplotype>`, for example
`10_101414979_d1_dbw_HG00741_1`. The role code is the allele's haplotype and whether it carries the driver variant:

| Code | `role` in `allele_index.tsv` | Allele |
|---|---|---|
| `dbw` | `driver_bg_with` | driver haplotype, with the driver variant (natural) |
| `obo` | `outgroup_bg_without` | non-driver haplotype, without it (natural) |
| `dbo` | `driver_bg_without` | driver haplotype, driver variant removed (synthetic) |
| `obw` | `outgroup_bg_with` | non-driver haplotype, driver variant added (synthetic) |

2,501 peaks: 2,002 with two alleles and 499 with all four (6,000 contigs in total). The 2,179 peaks analysed in the
figures are the subset that passed the read and locus filters; see `../main_figure/data/peaks.tsv`.

## PS01779_LTR13_pool

| File | Content |
|---|---|
| `HPRC_all_plasmids_corrected.fa` | the alignment reference: 20 contigs. Eight element constructs (chr1, chr6, chr12, chr17 × seq1, seq2) each with and without the SV40 origin / early promoter, plus `HERV` and `HERV_SV40` and the two pGL4.11c controls. |
| `genbank/*.gb` | annotation for each of the 20 contigs. Every GenBank sequence is identical to its FASTA contig (checked base for base). |

`pGL4.11c_SV40.gb` appears in both folders and is not the same file: in `PS01892_main_library/` it is the main
library's vector design map, in `PS01779_LTR13_pool/genbank/` it is the annotation of that pool's control contig.

## Checksums

| md5 | Size | File |
|---|---|---|
| `84f49f1ea6ef753d37b28598abe29e7e` | 633K | `PS01892_main_library/alleles.fa.gz` |
| `5af6104d82f81136554c5b09cf6491e0` | 1.4M | `PS01892_main_library/inserts.fa` |
| `140038d79be0f053df281f2767b2f68d` | 829K | `PS01892_main_library/allele_index.tsv` |
| `29e450e3276de6e55181bd5214e6bfb9` | 4.8K | `PS01892_main_library/corrected_backbone.fasta` |
| `0fedae58083b8e9afcbc6fb9142b0d10` | 12K | `PS01892_main_library/pGL4.11c_SV40.gb` |
| `9667d20c529c53e98f56581a2ddeb78f` | 96K | `PS01779_LTR13_pool/HPRC_all_plasmids_corrected.fa` |
| `adfad713428baab9206d64cc98c108b5` | 7.6K | `PS01779_LTR13_pool/genbank/chr1_seq1.gb` |
| `f9c6076d28ecaf317c91b56061c56684` | 8.3K | `PS01779_LTR13_pool/genbank/chr1_seq1_SV40.gb` |
| `4ace84f89f9e648e09a6cf3f69bb98e5` | 7.5K | `PS01779_LTR13_pool/genbank/chr1_seq2.gb` |
| `7f4ba476b6f125551d497349924d6787` | 8.2K | `PS01779_LTR13_pool/genbank/chr1_seq2_SV40.gb` |
| `1a5746f6487089f801dabb87af683f5d` | 7.6K | `PS01779_LTR13_pool/genbank/chr6_seq1.gb` |
| `ce303a8b91dacc9a724b67937fc55128` | 8.3K | `PS01779_LTR13_pool/genbank/chr6_seq1_SV40.gb` |
| `43928ca151ab4e7ec3f149d12225d66c` | 7.5K | `PS01779_LTR13_pool/genbank/chr6_seq2.gb` |
| `a34de55110259ec59e2b2584c2e938d6` | 8.2K | `PS01779_LTR13_pool/genbank/chr6_seq2_SV40.gb` |
| `f2fdf1b6ba67678687b9e6b731f4ecfc` | 7.6K | `PS01779_LTR13_pool/genbank/chr12_seq1.gb` |
| `4986885b9086173cb7d81a0df39ff09a` | 8.3K | `PS01779_LTR13_pool/genbank/chr12_seq1_SV40.gb` |
| `ad5416ec551e742004b015a1188fa08c` | 7.5K | `PS01779_LTR13_pool/genbank/chr12_seq2.gb` |
| `cc9927c0c977d7fb1682567b56511224` | 8.2K | `PS01779_LTR13_pool/genbank/chr12_seq2_SV40.gb` |
| `edd76f5a1d926cc451b2807e2c37d11f` | 7.6K | `PS01779_LTR13_pool/genbank/chr17_seq1.gb` |
| `f89d935bd3c7f5874d95c1fbaaba1310` | 8.2K | `PS01779_LTR13_pool/genbank/chr17_seq1_SV40.gb` |
| `4a68c714224981994d3b38ba4c7792bf` | 7.6K | `PS01779_LTR13_pool/genbank/chr17_seq2.gb` |
| `cecd1f518ea0647e5e89ffa0e785fde9` | 8.2K | `PS01779_LTR13_pool/genbank/chr17_seq2_SV40.gb` |
| `c0c7d42a2be858133b3e9b40bb73c51a` | 8.5K | `PS01779_LTR13_pool/genbank/HERV.gb` |
| `6f36cf5dfeb284433bb0cbd243f603e5` | 9.2K | `PS01779_LTR13_pool/genbank/HERV_SV40.gb` |
| `70036c8ec86fc3bcc92851a553110f55` | 7.2K | `PS01779_LTR13_pool/genbank/pGL4.11c_SV40.gb` |
| `6bf6868550b49e8bdfd3b3a01b7feb4d` | 7.2K | `PS01779_LTR13_pool/genbank/pGL4.11c-Linearized.gb` |
