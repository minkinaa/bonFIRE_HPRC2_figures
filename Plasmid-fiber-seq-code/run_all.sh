#!/usr/bin/env bash
# Recompute every statistic and redraw every data panel of Fig. 4 and Supplementary Fig. X into output/, then check
# all numbers against the published figures. About one minute on one CPU.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=${PYTHON:-python}

$PY main_figure/statistics.py
$PY main_figure/fig4b_genomic_vs_plasmid.py
$PY main_figure/fig4c_driver_effect.py
$PY main_figure/fig4de_example_loci.py

$PY supplementary_figure/statistics.py
$PY supplementary_figure/suppa_library_optimization.py
$PY supplementary_figure/suppbcd_hek293t.py
$PY supplementary_figure/suppe_reads_with_fire.py
$PY supplementary_figure/suppfg_driver_haplotype_effect.py
$PY supplementary_figure/supph_ctcf_motif.py
$PY supplementary_figure/suppi_nonctcf_motif.py

$PY check_numbers.py
