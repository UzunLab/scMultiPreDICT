#!/usr/bin/env bash
# Submit one manifest row per Slurm array task on the compute partition.
# Set the array range to the number of data rows in fragment_manifest.tsv.

#SBATCH --job-name=index_fragments
#SBATCH --partition=compute
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=5
#SBATCH --output=logs/index_fragments_%A_%a.out
#SBATCH --error=logs/index_fragments_%A_%a.err

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Submit folder and manifest
SCRIPT_DIR="${SLURM_SUBMIT_DIR}"
MANIFEST="${MANIFEST:-${SCRIPT_DIR}/fragment_manifest.tsv}"

# Change this for the module name/version on your cluster.
module load "${HTSLIB_MODULE:-htslib}"

# Index the manifest row of this array task
mkdir -p logs
"${SCRIPT_DIR}/index_fragments.sh" \
    --manifest "$MANIFEST" \
    --row "$SLURM_ARRAY_TASK_ID"
