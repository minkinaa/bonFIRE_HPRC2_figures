#!/bin/bash
#SBATCH --job-name=rl_extract
#SBATCH --account=stergachislab
#SBATCH --partition=cpu-g2
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=output/realign/logs/extract_%j.out
set -euo pipefail
cd /mmfs1/gscratch/stergachislab/bmallo/large_home/projects/HPRC_driver_variants
python3 scripts/realign/extract_plasmid_reads.py 8
