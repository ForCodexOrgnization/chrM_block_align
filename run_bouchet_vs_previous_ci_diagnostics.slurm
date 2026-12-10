#!/bin/bash
#SBATCH --job-name=ci_region_qc
#SBATCH --partition=day
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/ci_region_qc_%j.out
#SBATCH --error=logs/ci_region_qc_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
# The diagnostic uses the fallback-v2 data tested in December's position-delta check.
# Override PREVIOUS_ROOT for the purple-line baseline if it used a different release.
PREVIOUS_ROOT="${PREVIOUS_ROOT:-block_results_genbank_trnascan_mitos_fallback_v2/pad100}"
LATEST_ROOT="${LATEST_ROOT:-block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100}"
test -s data/sequence.gb
test -s data/2026_10_10_mito_cons_anns_main.csv
for rank in kingdom phylum class parvorder; do
    test -s "${PREVIOUS_ROOT}/${rank}/conservation/conservation_ci.csv" || {
        echo "Missing previous CI for ${rank}: ${PREVIOUS_ROOT}" >&2; exit 2;
    }
    test -s "${LATEST_ROOT}/${rank}/conservation/conservation_ci.csv" || {
        echo "Missing latest CI for ${rank}: ${LATEST_ROOT}" >&2; exit 2;
    }
done
"${PYTHON}" diagnose_bouchet_vs_previous_ci.py \
  --previous-root "${PREVIOUS_ROOT}" \
  --latest-root "${LATEST_ROOT}" \
  --annotation-csv data/2026_10_10_mito_cons_anns_main.csv \
  --human-genbank data/sequence.gb \
  --out-dir block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/previous_vs_latest_diagnostics
