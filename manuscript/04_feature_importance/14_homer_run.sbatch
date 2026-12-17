#!/bin/bash
# HOMER known-motif enrichment of the top ATAC predictor peaks (04_feature_importance/13_homer_prepare.R), one array task per line
# of a task list (population and background):
#   local    background.bed of the population (other peaks of the targets' windows)
#   genome   HOMER's GC-matched random genomic background (preparsed sequences in PREPARSED/<genome>)
# 200 bp around each peak centre, known motifs only. Output: <population>/homer_<background>/ and homer_<background>.log
# Usage: sbatch --array=1-N 04_feature_importance/14_homer_run.sbatch <task list: population<TAB>background per line>
#SBATCH --job-name=homer_peaks
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=homer_peaks_%A_%a.out

set -euo pipefail
# Folder of the populations' peak files (SCMP_FIGURES_ROOT, by default SCMP_RESULTS_ROOT/MANUSCRIPT_FIGURES; sbatch passes the environment)
ROOT="${SCMP_FIGURES_ROOT:-${SCMP_RESULTS_ROOT:?Set SCMP_RESULTS_ROOT (see manuscript/README.md)}/MANUSCRIPT_FIGURES}/tables/shap/homer_top_peaks"
# Folder of HOMER's preparsed genome sequences
PREPARSED=$ROOT/preparsed
# Population and background of this task
read -r CTX BG < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")
# Genome of the population from populations.tsv (column 2)
GENOME=$(awk -F'\t' -v c="$CTX" '$1 == c {print $2}' "$ROOT/populations.tsv")
# Population folder and result folder
D=$ROOT/$CTX
OUT=$D/homer_$BG
# Stop if this result exists
[ -e "$OUT" ] && { echo "$OUT exists"; exit 1; }
module load homer/4.10
cd "$D"
# Local: the population's background peaks; genome: HOMER's random background from the preparsed folder
if [ "$BG" = local ]; then
  findMotifsGenome.pl foreground.bed "$GENOME" "$OUT" -size 200 -bg background.bed -nomotif -p 8 > "$OUT.log" 2>&1
else
  mkdir -p "$PREPARSED/$GENOME"
  findMotifsGenome.pl foreground.bed "$GENOME" "$OUT" -size 200 -preparsedDir "$PREPARSED/$GENOME" -nomotif -p 8 > "$OUT.log" 2>&1
fi
echo "$CTX $BG $GENOME done"
