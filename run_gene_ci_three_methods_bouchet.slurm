#!/bin/bash
#SBATCH --job-name=gene_ci_4methods
#SBATCH --partition=day
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/gene_ci_4methods_%j.out
#SBATCH --error=logs/gene_ci_4methods_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
PREVIOUS_ROOT="${PREVIOUS_ROOT:-block_results_genbank_mitos_v1/pad100}"
LATEST_ROOT="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100"
# Check both original and overlap-mean CI for every rank before comparing.
for rank in kingdom phylum subphylum superclass class superorder order suborder infraorder parvorder; do
  test -s "${LATEST_ROOT}/${rank}/conservation/conservation_ci.csv"
  test -s "${LATEST_ROOT}/${rank}/overlap_aware_ci/mean/conservation_ci.csv"
done
"${PYTHON}" compare_gene_ci_three_methods.py \
  --annotation-csv data/2026_10_10_mito_cons_anns_main.csv \
  --previous-root "${PREVIOUS_ROOT}" \
  --latest-root "${LATEST_ROOT}" \
  --out-dir block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/gene_ci_four_method_comparison
