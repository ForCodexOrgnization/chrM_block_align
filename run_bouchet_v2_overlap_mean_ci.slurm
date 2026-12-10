#!/bin/bash
#SBATCH --job-name=bouchet_overlap_mean
#SBATCH --partition=day
#SBATCH --array=0-9%3
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/bouchet_overlap_mean_%A_%a.out
#SBATCH --error=logs/bouchet_overlap_mean_%A_%a.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
PYTHON="${PYTHON:-/home/lt692/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda/bin/python}"
ROOT="${ROOT:-block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100}"
RANKS=(kingdom phylum subphylum superclass class superorder order suborder infraorder parvorder)
RANK="${RANKS[${SLURM_ARRAY_TASK_ID}]}"
RDIR="${ROOT}/${RANK}"
test -s "${RDIR}/conservation/conservation_ci.csv"
test -s "${RDIR}/${RANK}_stitched_aln.fasta"
test -d "${RDIR}/gene_alignments"
echo "Compute overlap-aware mean CI: ${RANK}"
"${PYTHON}" calculate_overlap_aware_ci.py \
  --rank-dir "${RDIR}" \
  --human-fasta data/Humans_mtdna.fasta \
  --human-genbank data/sequence.gb
"${PYTHON}" - "${RDIR}" <<'PY'
import csv, sys
from pathlib import Path
p=Path(sys.argv[1])
a=p/"conservation"/"conservation_ci.csv"
b=p/"overlap_aware_ci"/"mean"/"conservation_ci.csv"
with a.open() as f: old=list(csv.DictReader(f))
with b.open() as f: new=list(csv.DictReader(f))
assert len(old)==len(new)==16569, (len(old),len(new))
changed=0
for i,(x,y) in enumerate(zip(old,new),start=1):
    assert int(x["Position"])==int(y["Position"])==i
    assert x["Homo sapiens"]==y["Homo sapiens"]
    if y["overlap_aware"]=="0":
        assert x["CI_MSA"]==y["CI_MSA"], f"Non-overlap CI_MSA changed at {i}"
        assert x["CI_callable"]==y["CI_callable"], f"Non-overlap CI_callable changed at {i}"
    elif y["overlap_aware"]=="1":
        changed+=1
    else: raise AssertionError("Bad overlap flag")
assert changed>0
print(f"PASS {p.name}: {len(new)} positions; {changed} human gene-overlap positions; non-overlap unchanged")
PY
