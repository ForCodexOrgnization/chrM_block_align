#!/bin/bash
#SBATCH --job-name=longest_split_v3
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=logs/longest_split_v3_%j.out
#SBATCH --error=logs/longest_split_v3_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
PYTHON="${PYTHON:-/vast/palmer/home.mccleary/njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
"${PYTHON}" analyze_longest_all_gene_desert.py \
  --genbank-annotations data/kingdom_genbank_annotations_split_new.csv \
  --trnascan-csv data/consolidated_trnascan-2.csv \
  --mitos2-summary data/mitos2_species_summary.tsv \
  --out-dir longest_all_gene_desert_split_v3_qc
