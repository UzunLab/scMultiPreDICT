#!/bin/bash
# Builds the step-02 input objects for the manifest datasets, one array task per dataset.
# Submit from this folder. Needs SCMP_RESULTS_ROOT (README.md) and an R environment with Seurat and Signac on PATH.
# Usage: sbatch --array=1-14 --export=ALL,MANIFEST=/path/manifest.tsv run_build_inputs.sbatch            (all manifest rows)
#        sbatch --array=1-14 --export=ALL,MANIFEST=/path/manifest.tsv run_build_inputs.sbatch --check    (inputs only, no peak calling)
#SBATCH --job-name=build_inputs
#SBATCH -p compute
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=build_%A_%a.log

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Submit folder and manifest
SCRIPT_DIR="$SLURM_SUBMIT_DIR"
MANIFEST="${MANIFEST:?Set MANIFEST to the manifest .tsv written by a manifest script}"
export LC_ALL=C.UTF-8 LANG=C.UTF-8

# Dataset name of this array task (manifest row after the header)
DATASET=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR == n {print $1}' "$MANIFEST")
echo "Task ${SLURM_ARRAY_TASK_ID}: ${DATASET} on $(hostname) at $(date)"
# Build the input object of this dataset, passing this script's arguments through
Rscript "$SCRIPT_DIR/build_input_object.R" "$MANIFEST" "$DATASET" "$@"
echo "Finished ${DATASET} at $(date)"
