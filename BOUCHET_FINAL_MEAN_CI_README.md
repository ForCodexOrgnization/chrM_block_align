# Final overlap-aware CI for Bouchet filtered v2

**Default final CI:** `pad100/{rank}/overlap_aware_ci/mean/conservation_ci.csv`.
The `pad100/{rank}/conservation/conservation_ci.csv` file is the original
primary-block CI, preserved intact as a reproducibility baseline.

For each human reference position covered by two or more *gene cores*
(not merely 100-bp flanks), compute CI separately from each gene-block
MSA, then take their unweighted arithmetic mean. For non-overlapping
positions retain the baseline CI exactly. Both `CI_MSA` and
`CI_callable` follow these rules. The calculation excludes padding-only
contexts and independently handles unavailable callable contexts.

The 37 gene-block MAFFT alignments and stitched MSA **do not need to be
rerun**. The existing `calculate_overlap_aware_ci.py` reconstructs
gene-context calls from the saved gene MSAs, and creates
`overlap_aware_ci/mean/` alongside diagnostic `min/` and `max/`
outputs.

On Bouchet:

```bash
cd /gpfs/boyd/pi/pi_njl27/lt692/Backup_mccleary_mitos2/chrM_block_align
git pull origin main
mkdir -p logs
sbatch run_bouchet_v2_overlap_mean_ci.slurm
```

Confirm all 10 array jobs completed with `sacct`, then run the 3-way
gene CI correlation (`old`, previous GenBank pad100, new mean):

```bash
sbatch run_gene_ci_three_methods_bouchet.slurm
```

The three-way script defaults to `--latest-ci-subdir
overlap_aware_ci/mean` and uses a shared complete-case cohort for
all methods. Override `PREVIOUS_ROOT` in the SLURM environment if
the previous GenBank results live elsewhere. Do not conflate the
mean-of-gene-specific-CI values with a pooled-base-frequency CI; the
denominators and callable coverages may differ across gene contexts.

New **future** full MAFFT runs through
`run_bouchet_filtered_cr_one_shot.slurm` also compute overlap-aware
CI after baseline conservation, automatically.
