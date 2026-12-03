#!/usr/bin/env bash
# Queue a limited series of 23h45m Slurm jobs for Kingdom CR pad100.
# afterany runs the next job after success, failure, or time limit.
# Existing completed MSAs and validated incremental checkpoints are reused.
set -euo pipefail
cd "$(dirname "$0")"
JOBS="\${1:-3}"
if ! [[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || (( JOBS > 10 )); then
  echo "Provide a number of jobs from 1 to 10" >&2
  exit 2
fi
test -s longest_all_gene_desert_split_v3_qc/longest_gene_free_interval_by_species.tsv || {
  echo "Missing split-v3 longest gene-free TSV" >&2
  exit 2
}
mkdir -p logs
prev=""
for ((i=1; i<=JOBS; i++)); do
  options=(--parsable --array=0 --partition=day --time=23:45:00)
  if [[ -n "$prev" ]]; then
    options+=("--dependency=afterany:$prev")
  fi
  jobid=$(sbatch "\${options[@]}" run_control_region_pad100_v4.slurm)
  jobid="\${jobid%%;*}"
  if ! [[ "$jobid" =~ ^[0-9]+$ ]]; then
    echo "Unexpected sbatch response: $jobid" >&2
    exit 3
  fi
  echo "Queued continuation $i/$JOBS: job $jobid (previous: $prev)"
  prev="$jobid"
done
echo "Continuation chain queued. Completed rank output makes subsequent jobs no-ops."
