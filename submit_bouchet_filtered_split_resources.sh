#!/usr/bin/env bash
# Fresh Bouchet filtered-rank jobs with a dedicated long/high-memory Kingdom job.
# Does NOT cancel any jobs or modify existing output. Use only if ranks have not started.
set -euo pipefail
cd "$(dirname "$0")"
OUT="${OUT:-block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2}"
[[ "$OUT" =~ ^[A-Za-z0-9_./-]+$ ]] || { echo "Invalid OUT path" >&2; exit 2; }
test -s data/bouchet_filtered_species_report.tsv || { echo "Run prepare_bouchet_filtered_inputs.py first" >&2; exit 2; }
test -s data/mitos2_species_summary_bouchet.tsv || { echo "MITOS2 mapped summary missing" >&2; exit 2; }
mkdir -p logs
# Never launch a duplicate if an older combined-array or new split-array job is active.
if squeue -h -u "$USER" -o "%j" | grep -Eq '^(cr_bouchet_filt|cr_bouchet_kingdom|cr_bouchet_other)$'; then
    echo "Existing Bouchet filtered MAFFT job detected. Inspect squeue before resubmitting." >&2
    exit 3
fi
for rank in kingdom phylum subphylum superclass class superorder order suborder infraorder parvorder; do
    if [[ -d "${OUT}/pad100/${rank}" ]]; then
        echo "Existing rank output detected: ${OUT}/pad100/${rank}; refusing to reuse mixed/partial MSA." >&2
        exit 4
    fi
done
printf 'Submitting fresh ranks into %s\n' "$OUT"
# Export OUT explicitly; keeps Kingdom and the other ranks on the same result set.
kingdom_id=$(sbatch --parsable --export=ALL,OUT="$OUT" \
    --job-name=cr_bouchet_kingdom --array=0 \
    --partition=week --time=6-23:00:00 \
    --cpus-per-task=15 --mem=500G \
    --mail-type=ALL --output=logs/cr_bouchet_kingdom_%A_%a.out \
    --error=logs/cr_bouchet_kingdom_%A_%a.err \
    run_bouchet_filtered_cr_one_shot.slurm)
printf 'Kingdom week/15 CPU/500G: %s\n' "$kingdom_id"
other_id=$(sbatch --parsable --export=ALL,OUT="$OUT" \
    --job-name=cr_bouchet_other --array=1-9%1 \
    --partition=day --time=23:45:00 \
    --cpus-per-task=8 --mem=256G \
    --output=logs/cr_bouchet_other_%A_%a.out \
    --error=logs/cr_bouchet_other_%A_%a.err \
    run_bouchet_filtered_cr_one_shot.slurm)
printf 'Other ranks day/8 CPU/256G: %s\n' "$other_id"
