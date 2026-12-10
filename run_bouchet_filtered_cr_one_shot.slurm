#!/bin/bash
#SBATCH --job-name=cr_bouchet_filt
#SBATCH --partition=day
#SBATCH --array=0-9%1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --time=23:45:00
#SBATCH --output=logs/cr_bouchet_filtered_%A_%a.out
#SBATCH --error=logs/cr_bouchet_filtered_%A_%a.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
module load MAFFT/7.526-GCC-13.3.0-with-extensions
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
test -x "${PYTHON}" || { echo "Python environment is missing: ${PYTHON}" >&2; exit 2; }
"${PYTHON}" -c "from Bio import SeqIO; import Bio; print(\"Biopython:\", Bio.__version__)"
RANKS=(kingdom phylum subphylum superclass class superorder order suborder infraorder parvorder)
RANK="${RANKS[${SLURM_ARRAY_TASK_ID}]}"
OUT="${OUT:-block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v1}"
RDIR="${OUT}/pad100/${RANK}"
LONGEST="longest_all_gene_desert_split_v3_qc/longest_gene_free_interval_by_species.tsv"
test -s "${LONGEST}"
test -s "data/unrot_fasta_bouchet_filtered/${RANK}_chrm.faa"
test -s "data/mitos2_species_summary_bouchet.tsv"
test -s "data/bouchet_filtered_species_report.tsv"
test -s "data/kingdom_genbank_annotations_split_new.csv"
test -s "data/genbank_misc_ftr.csv"
if [[ -e "${RDIR}/${RANK}_stitched_aln.fasta" ]]; then
  echo "Output already exists. Refusing to mix or overwrite: ${RDIR}" >&2
  exit 3
fi
"${PYTHON}" test_control_region_block_selection.py
"${PYTHON}" run_genbank_trnascan_mitos_fallback.py \
  --genbank-annotations data/kingdom_genbank_annotations_split_new.csv \
  --gene-aliases data/genefiltfinal5_2026_09_24.csv \
  --trnascan-csv data/consolidated_trnascan-2.csv \
  --mitos2-summary data/mitos2_species_summary_bouchet.tsv \
  --fasta-dir data/unrot_fasta_bouchet_filtered \
  --misc data/genbank_misc_ftr.csv \
  --longest-tsv "${LONGEST}" \
  --enable-control-region --cr-one-shot --cr-max-bp 5000 \
  --ranks "${RANK}" --approaches pad100 \
  --threads "${SLURM_CPUS_PER_TASK}" \
  --output-dir "${OUT}"
"${PYTHON}" validate_alignment.py --rank-dir "${RDIR}" --human-fasta data/Humans_mtdna.fasta
"${PYTHON}" calculate_conservation.py \
  --msa "${RDIR}/${RANK}_stitched_aln.fasta" \
  --coordinate-map "${RDIR}/human_coordinate_map.tsv" \
  --out-dir "${RDIR}/conservation"

# Final conservation: mean of per-gene CI values at genuine human gene-core overlaps.
# Preserve conservation/conservation_ci.csv as the original primary-block baseline.
"${PYTHON}" calculate_overlap_aware_ci.py \
  --rank-dir "${RDIR}" \
  --human-fasta data/Humans_mtdna.fasta \
  --human-genbank data/sequence.gb
