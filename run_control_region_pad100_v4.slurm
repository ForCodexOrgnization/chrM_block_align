#!/bin/bash
#SBATCH --job-name=cr_pad100_v4
#SBATCH --partition=day
#SBATCH --array=0-9%2
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/cr_pad100_v4_%A_%a.out
#SBATCH --error=logs/cr_pad100_v4_%A_%a.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
module load MAFFT/7.526-GCC-13.3.0-with-extensions
PYTHON="${PYTHON:-/vast/palmer/home.mccleary/njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
RANKS=(kingdom phylum subphylum superclass class superorder order suborder infraorder parvorder)
RANK="${RANKS[${SLURM_ARRAY_TASK_ID}]}"
OUT="block_results_genbank_trnascan_mitos_fallback_cr_v4"
RDIR="${OUT}/pad100/${RANK}"
LONGEST="longest_all_gene_desert_split_v3_qc/longest_gene_free_interval_by_species.tsv"
test -s "${LONGEST}" || { echo "Missing ${LONGEST}: run run_longest_split_v3_for_cr.slurm first" >&2; exit 4; }
test -s data/kingdom_genbank_annotations_split_new.csv
test -s data/genbank_misc_ftr.csv
# A continuation job may start after the previous job succeeded.
# Do not rerun MAFFT when stitching has already completed, but finish any
# interrupted validation or conservation step.
if [[ -s "${RDIR}/${RANK}_stitched_aln.fasta" ]]; then
  echo "Existing stitched alignment: skip MAFFT and check downstream outputs."
else
  "${PYTHON}" test_control_region_block_selection.py
  "${PYTHON}" run_genbank_trnascan_mitos_fallback.py \
    --genbank-annotations data/kingdom_genbank_annotations_split_new.csv \
    --gene-aliases data/genefiltfinal5_2026_09_24.csv \
    --trnascan-csv data/consolidated_trnascan-2.csv \
    --mitos2-summary data/mitos2_species_summary.tsv \
    --misc data/genbank_misc_ftr.csv \
    --longest-tsv "${LONGEST}" \
    --enable-control-region \
    --cr-max-bp 5000 \
    --ranks "${RANK}" --approaches pad100 \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --output-dir "${OUT}" --resume-incomplete
fi
"${PYTHON}" validate_alignment.py --rank-dir "${RDIR}" --human-fasta data/Humans_mtdna.fasta
if [[ -s "${RDIR}/conservation/conservation_ci.csv" ]]; then
  echo "Conservation already exists, job is complete: ${RANK}"
else
  "${PYTHON}" calculate_conservation.py \
    --msa "${RDIR}/${RANK}_stitched_aln.fasta" \
    --coordinate-map "${RDIR}/human_coordinate_map.tsv" \
    --out-dir "${RDIR}/conservation"
fi
