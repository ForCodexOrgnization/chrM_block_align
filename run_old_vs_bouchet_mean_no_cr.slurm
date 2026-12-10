#!/bin/bash
#SBATCH --job-name=gene_ci_no_cr
#SBATCH --partition=day
#SBATCH --array=0-1%1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/gene_ci_no_cr_%A_%a.out
#SBATCH --error=logs/gene_ci_no_cr_%A_%a.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
test -x "${PYTHON}" || { echo "Python missing: ${PYTHON}" >&2; exit 2; }
test -s data/2026_10_10_mito_cons_anns_main.csv
test -s data/sequence.gb
METRICS=(CI_MSA CI_callable)
METRIC="${METRICS[${SLURM_ARRAY_TASK_ID}]}"
ROOT="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100"
for rank in kingdom phylum subphylum superclass class superorder order suborder infraorder parvorder; do
  test -s "${ROOT}/${rank}/overlap_aware_ci/mean/conservation_ci.csv"
done
echo "Running ${METRIC} with 64G, 2 CPUs, without control region"
"${PYTHON}" -u plot_old_vs_bouchet_v2_mean_no_control_region.py \
  --metric "${METRIC}" \
  --latest-root "${ROOT}" \
  --out-dir block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/gene_ci_old_vs_mean_no_control_region
echo "Completed ${METRIC}"
