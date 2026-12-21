#!/bin/bash
# ============================================================================
# SLURM array job: convert GEO H5 files to an MTX triplet, one manifest row per task
# ============================================================================
# Before submitting:
#   1. Copy manifest_template.csv to manifest.csv and replace every /path/to/... value.
#   2. Set --array to the number of data rows (not including the header).
#   3. Adjust partition, account and resources for your cluster.
#   4. If R is provided through Conda, set CONDA_SH and CONDA_ENV_NAME below or
#      export them before submission.
# ============================================================================
#SBATCH --job-name=geo_h5_convert
#SBATCH --partition=compute
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1
#SBATCH --output=convert_%A_%a.out
#SBATCH --error=convert_%A_%a.err

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script, the manifest and the converter (environment variables override them)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${MANIFEST:-${SCRIPT_DIR}/manifest.csv}"
CONVERT_SCRIPT="${CONVERT_SCRIPT:-${SCRIPT_DIR}/00_convert_h5_to_mtx.R}"

# Stop if the manifest is missing
if [[ ! -f "${MANIFEST}" ]]; then
  echo "Manifest not found: ${MANIFEST}" >&2
  echo "Copy manifest_template.csv to manifest.csv and fill in your paths." >&2
  exit 1
fi

# Activate the conda environment when one is set
if [[ -n "${CONDA_ENV_NAME:-}" ]]; then
  : "${CONDA_SH:?Set CONDA_SH to the path of conda.sh when CONDA_ENV_NAME is set}"
  # shellcheck disable=SC1090
  source "${CONDA_SH}"
  conda activate "${CONDA_ENV_NAME}"
fi

# Print the host, task and R version
echo "Host: $(hostname)"
echo "Array task ID: ${SLURM_ARRAY_TASK_ID}"
echo "R: $(Rscript --version 2>&1)"

# Convert the manifest row of this array task
Rscript "${CONVERT_SCRIPT}"   --manifest "${MANIFEST}"   --row "${SLURM_ARRAY_TASK_ID}"

echo "Task ${SLURM_ARRAY_TASK_ID} complete."
