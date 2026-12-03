# CR-aware mitochondrial block alignment (new isolated v4)

## Overview

This is a new, **opt-in** pad100 pipeline, not a change to existing split-v3 outputs.

The original pipeline still aligns 37 human-anchored mitochondrial CDS/tRNA/rRNA
gene blocks, followed by intergenic gaps and one-base-per-human-coordinate
stitching. The original CR span between TRNP and TRNF was previously handled as
a generic intergenic region. The new mode explicitly aligns control-region
sequences chosen by species-specific biological evidence.

**The human anchor is NC_012920 positions 16024–16569 and 1–576 inclusive
(1,122 bp).** The resulting CR MSA is cached at
\`gene_alignments/control_region_pad0.aln.fa\`. Its name contains "pad0"
because **the CR block itself is not padded**; the gene blocks retain
their usual pad100 context. The CR MSA is an independently aligned block,
not a trimming of a padded gene-block MSA.

## Gene annotation precedence (unchanged)

- tRNA: tRNAscan-SE → GenBank split-v3 → MITOS2
- CDS and rRNA: GenBank split-v3 → MITOS2
- Split loci are reconstructed without including unannotated internal DNA.
- Padded genes attempt ±100 bp flanks when local neighbouring gene
  arrangement and strand agree with human.
- Original gene-core calls outrank padding during stitching.

## New control region candidate precedence

Candidate intervals are constructed **independently of OriH**. MITOS2
parent OriH is used afterward only as an **assessment/priority signal**.
A region is "OriH-supported" only when one continuous, circular interval
contains *all* MITOS2 parent OriH bases (100% containment). We never merge
partial overlaps from different genomic regions.

When MITOS2 OriH is predicted:

1. **Longest gene-free interval fully containing OriH** (top choice).
2. **GenBank class=D-loop feature fully containing OriH**.
3. **Expanded GenBank CR fully containing OriH**, through Tier 2 review:
   explicit control-region labels and typographical variants, CR1/CR2
   abbreviations, AT-rich labels, and broader NCR/noncoding/intergenic terms.

If none contain OriH, default mode falls back to the **first available**
interval from that same order, marked \`orih_not_contained\` in QC. This is
**provisional**, not an OriH-validated prediction. To omit those cases
instead, pass \`--cr-require-orih\`.

When MITOS2 has no evaluable OriH prediction, the same order chooses the
first available interval, marked \`no_orih_prediction\`.

Exactly matched duplicate physical GenBank annotations are collapsed.
Independent CR1 and CR2 copies are never concatenated. Ambiguous multiple
GenBank accessions are excluded from the relevant method; a truly
discontinuous split CR is also excluded. Candidate selection limits
region size to \`--cr-max-bp\` (default 5000) so extremely long "gene-free"
intervals do not silently produce enormous or uninformative MSAs; an
oversized top-choice region is skipped in favor of the next candidate.

**Caveats:**
- Coordinates are provisional until the GenBank source accession,
  unrotated FASTA, and MITOS2 GFF origins are verified equivalent.
- Longest-gap prediction depends on completeness and accuracy of gene
  annotations; even perfect OriH containment is not experimental
  confirmation of CR function.
- Expanded Tier 2 review is deliberately exploratory. Candidate source,
  genomic length, selection reason and OriH coverage status are recorded
  for QC.
- Predicted OriH might be absent, misplaced, or represent multiple
  biological regions; no forceful cross-locus concatenation is performed.
- The human-to-species CR alignment is across distant taxa; inspect
  sequence homology and alignment quality carefully, especially for
  kingdom-wide conservation.

## How it is inserted into the padded pipeline

The selected species CR sequence is extracted from the original
**unrotated** mtDNA FASTA using circular coordinates, not reconstructed
from alignment columns. MAFFT aligns all selected species CR sequences
against the canonical human 1,122-bp CR anchor. The new CR block has
stitching priority above neighbouring **gene padding** and replaces the
old generic TRNP–TRNF intergenic alignment in CR-aware mode. The
remaining intergenic segments are unchanged.

The stitched result still has 16,569 human-anchored columns; insertions
against human reference remain in the separate MAFFT block MSA (they are
not included in the existing one-column-per-human-coordinate stitched
output). Gene blocks and other IGR blocks retain their usual rules.

Species for which no CR candidate is selected contribute '-' calls at
the human CR coordinates, rather than implicitly borrowing a
potentially nonhomologous intergenic segment.

## McCleary execution

First recompute the longest gene-free interval using the **new split-v3
GenBank source**, instead of the old \`kingdom_genes_v2.csv\`. This is
the same all-annotated-gene longest-gap method, not an OriH-guided boundary
search.

\`\`\`bash
cd /vast/palmer/scratch/lake_nicole/lt692/chrM_block_align
git pull origin main
mkdir -p logs
python3 test_split_genbank_annotations.py
python3 test_control_region_block_selection.py
sbatch run_longest_split_v3_for_cr.slurm
\`\`\`

After the longest-gap job successfully finishes:

\`\`\`bash
sbatch run_control_region_pad100_v4.slurm
\`\`\`

A successful job writes to the entirely new root:
\`block_results_genbank_trnascan_mitos_fallback_cr_v4/pad100/{rank}/\`.

Important outputs:
- \`gene_alignments/control_region_pad0.aln.fa\`: **pre-stitch CR MSA**.
- \`gene_alignments/*_pad100.aln.fa\`: pre-stitch padded gene MSAs.
- \`{rank}_stitched_aln.fasta\`: stitched 16,569-position alignment.
- \`human_coordinate_map.tsv\`: one-to-one stitched coordinate map.
- \`control_region_alignment_qc.tsv\`: CR extraction/alignment status.
- \`conservation/conservation_ci.csv\`: revised CI.
- \`annotation_qc/{rank}/control_region_candidates.tsv\`: choice,
  candidate counts, priority, OriH prediction status and coordinate caveat.
- \`longest_all_gene_desert_split_v3_qc/longest_gene_free_interval_by_species.tsv\`:
  fresh candidate interval source.
- \`logs/cr_pad100_v4_*.out\` and \`logs/cr_pad100_v4_*.err\`:
  task logs.

This new output is intended for method development and QC; do **not**
replace downstream v3 CI/AUROC artifacts with v4 scores without explicitly
switching source paths, validating alignments, and reviewing controls.

## Automatic Kingdom continuation across 24-hour day-partition limits

For a long **Kingdom-only** CR alignment, use the pre-submitted bounded chain rather than submitting a single job. Each worker is given 23h45m and the next worker has a SLURM `afterany` dependency, so **even when a worker is killed by walltime**, the following worker starts automatically. The `chrM_block_align.align()` incremental MAFFT helper checks and resumes from the newest **validated** `control_region_pad0.stepN.aln.fa` checkpoint. A 0-byte / incomplete next-step file is rejected. Earlier validated batches are not recomputed.

```bash
cd /vast/palmer/scratch/lake_nicole/lt692/chrM_block_align
git pull origin main
mkdir -p logs
bash -n submit_kingdom_cr_continuation_chain.sh
bash submit_kingdom_cr_continuation_chain.sh 3
```

**Important:** Do not run this chain at the same time as another Kingdom CR worker writing to the same folder. The number `3` means three separate day-partition jobs, **not** an unlimited resubmission loop. If stitched and conservation outputs are already present, the queued followers exit successfully without repeating the alignment. Check `squeue -u "$USER"` and `logs/cr_pad100_v4_*.out` for status.

Checkpoint validation of a very large multi-GB MAFFT MSA can take time and file I/O. A worker interrupted *during* a batch will need to repeat that batch from the last validated checkpoint, not the entire alignment. If a single batch cannot complete within a day limit, this strategy alone will not solve the problem; use longer partition or adjust MAFFT batching.
