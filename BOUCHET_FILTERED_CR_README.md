# Bouchet filtered mtDNA conservation (fresh one-shot CR MAFFT)

**This is a new analysis, not a continuation of McCleary v4.** It writes only to
`block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v1`,
leaving old MSA checkpoints and baseline results untouched.

## Source files
- `data/ambiguous_bases_by_rank.txt`: exclude species with **more than 5**
  ambiguous bases *per rank* (Kingdom: 206; phylum: 84; subphylum: 83;
  superclass: 51; class: 25; superorder: 6; order/suborder/infraorder/
  parvorder: 1 each). Species listed for one rank are only excluded from
  that rank. All normalization is case/punctuation-insensitive.
- `data/unrot_fasta/*_chrm.faa`: source input sequences (read-only).
- `data/mitos2_species_summary.tsv`: original paths (read-only).
- `longest_all_gene_desert_split_v3_qc/longest_gene_free_interval_by_species.tsv`:
  CR candidates (existing); filtering is applied when iterating the new FASTA.

## Prep on Bouchet
```bash
cd /gpfs/boyd/pi/pi_njl27/lt692/Backup_mccleary_mitos2/chrM_block_align
git pull origin main
module load MAFFT/7.526-GCC-13.3.0-with-extensions
python3 -m py_compile prepare_bouchet_filtered_inputs.py chrM_block_align.py chrM_block_align_padded.py run_genbank_trnascan_mitos_fallback.py
python3 prepare_bouchet_filtered_inputs.py \
  --mitos2-root /gpfs/boyd/pi/pi_njl27/lt692/Backup_mccleary_mitos2/mitos2_anand
cat data/bouchet_filtered_species_report.tsv
python3 test_control_region_block_selection.py
mkdir -p logs
```

The prep fails **before writing** if any per-rank exclusion is missing from
its source FASTA, or any nonempty MITOS2 GFF reference cannot be resolved.
This prevents accidental loss of MITOS2 fallback annotations.
The original FASTAs/TSV and old MAFFT outputs are not modified.
For a rerun of prep, select a new `--output-dir`, not an existing directory.

## Execution
```bash
# Start with a lower rank to validate full pipeline and memory usage.
sbatch --array=4 run_bouchet_filtered_cr_one_shot.slurm
# Once validated, submit desired ranks. 0=kingdom, 1=phylum, ... 9=parvorder
# WARNING: kingdom may exceed 256GB or 23h45m with one-shot MAFFT.
# sbatch --array=0 run_bouchet_filtered_cr_one_shot.slurm
```

The single MAFFT command for CR uses `mafft --auto --thread 8 --threadit 0 input.fa` and **all retained CR sequences at once**.
No `--add` or 100-sequence batches are used for CR.
Gene alignments are also one-shot (as before), while non-CR intergenic
blocks preserve their existing incremental behavior where applicable. Incremental additions use `--auto --thread N --threadit 0 --add batch.fa existing.aln.fa`.

The final pipeline validates and stitches the 16,569 human-reference
positions and then runs `calculate_conservation.py`.

## Caveats
- `--threadit 0` disables iterative-refinement threading; it does
  **not** by itself turn off all MAFFT multithreading. `--thread 8`
  sets overall requested parallel threads.
- `--auto` selects an alignment algorithm automatically; this is **not** a guarantee of globally optimal alignment. The selected algorithm may differ from the earlier `--retree 2 --maxiterate 0` settings, so compare runtime and results before interpreting scores.
- One-shot CR has **no per-batch checkpoints**; a timeout/OOM requires
  restarting that CR alignment. First benchmark time and RSS on a
  reduced input if kingdom resource requirements are unknown.
- Output directory should not pre-exist from a previous partially run analysis.
  To rerun the same rank, use a new output path or explicitly archive/remove
  *only* that rank's incomplete output after verifying no jobs are writing it.
