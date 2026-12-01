#!/bin/bash
#SBATCH --job-name=fp_call
#SBATCH --account=stergachislab
#SBATCH --partition=cpu-g2
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=4:00:00
#SBATCH --output=output/plasmid_background/logs/fp_call_%j.out
# Motif x footprint analysis, step 2: FiberHMM footprints on the s60 reads (frozen read filter).
# Usage: sbatch s61_fp_call.sbatch [group]   (group = informative (default) | not_informative)
# Settings = tf_footprints.call (lab plasmid pipeline): bundled hia5/pacbio model, linear mode, --min-mapq 0.
set -euo pipefail
cd /mmfs1/gscratch/stergachislab/bmallo/large_home/projects/HPRC_driver_variants
D=output/plasmid_background/motif_footprint
G=${1:-informative}
FHMM=/mmfs1/home/bmallo/miniconda3/envs/general/bin/fiberhmm-call
/mmfs1/home/bmallo/miniconda3/envs/general/bin/pip show fiberhmm > $D/fiberhmm_version.$G.txt
"$FHMM" -i $D/reads.$G.bam -o $D/reads.$G.unsorted.fp.bam --enzyme hia5 --seq pacbio \
  --min-mapq 0 -c ${SLURM_CPUS_PER_TASK:-1}
samtools sort -@ 4 -m 1G -o $D/reads.$G.fp.bam $D/reads.$G.unsorted.fp.bam
samtools index $D/reads.$G.fp.bam
rm $D/reads.$G.unsorted.fp.bam
echo "in  $(samtools view -c $D/reads.$G.bam)"
echo "out $(samtools view -c $D/reads.$G.fp.bam)"
md5sum $D/reads.$G.bam $D/reads.$G.fp.bam
