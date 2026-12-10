#!/bin/bash
#SBATCH --job-name=bouchet_gene_ci_corr
#SBATCH --partition=day
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/bouchet_gene_ci_%j.out
#SBATCH --error=logs/bouchet_gene_ci_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
ROOT="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2"
test -s data/2026_10_10_mito_cons_anns_main.csv
for metric in CI_MSA CI_callable; do
  echo "Comparing Bouchet ${metric} to rank-specific gene CI"
  "${PYTHON}" plot_gene_vs_genbank_trnascan_pad100.py \
    --annotation-csv data/2026_10_10_mito_cons_anns_main.csv \
    --human-genbank data/sequence.gb \
    --genbank-root "$ROOT" \
    --metric "$metric" \
    --new-only \
    --out-dir "$ROOT/gene_ci_correlation/$metric"
done
