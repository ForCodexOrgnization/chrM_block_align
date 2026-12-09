#!/bin/bash
#SBATCH --job-name=bouchet_old_ci_corr
#SBATCH --partition=day
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/bouchet_old_ci_corr_%j.out
#SBATCH --error=logs/bouchet_old_ci_corr_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
"${PYTHON}" -c "import pandas,numpy,matplotlib;print('Correlation dependencies OK')"
"${PYTHON}" compare_bouchet_v2_old_ci.py \
  --old-csv data/2026_10_10_mito_cons_anns_main.csv \
  --results-root block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100 \
  --out-dir block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/old_ci_correlation
