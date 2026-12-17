#!/bin/bash
# ============================================================================
# Generic Pipeline Step Runner - ATAC-only (Genome-wide Bins)
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Stop if a required variable is missing
for var in CONFIG_PATH STEP_NUM PIPELINE_DIR CONDA_ENV_NAME; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: Required environment variable $var is not set."
        echo "This script should be submitted via submit_datasets_bins_dense.sh"
        exit 1
    fi
done

# Find and load conda's shell setup
CONDA_FOUND=false
for conda_init in "$HOME/miniconda3/etc/profile.d/conda.sh" \
                  "$HOME/anaconda3/etc/profile.d/conda.sh" \
                  "$HOME/miniforge3/etc/profile.d/conda.sh" \
                  "$HOME/mambaforge/etc/profile.d/conda.sh"; do
    if [ -f "$conda_init" ]; then
        source "$conda_init"
        CONDA_FOUND=true
        break
    fi
done

if ! $CONDA_FOUND; then
    echo "ERROR: Cannot find conda initialization script"
    exit 1
fi

# Activate the environment and use its R library
conda activate "$CONDA_ENV_NAME"

export R_LIBS="$CONDA_PREFIX/lib/R/library"
export R_LIBS_USER="$CONDA_PREFIX/lib/R/library"
export R_LIBS_SITE=""

# Print the job details
echo "============================================"
echo "scMultiPreDICT - ATAC-only Genome-wide Bin Step"
echo "============================================"
echo "Job ID:        ${SLURM_JOB_ID:-local}"
echo "Job Name:      ${SLURM_JOB_NAME:-local}"
echo "Config:        ${CONFIG_PATH}"
echo "Step:          ${STEP_NUM}"
echo "Pipeline Dir:  ${PIPELINE_DIR}"
echo "Conda Env:     ${CONDA_DEFAULT_ENV:-$CONDA_ENV_NAME}"
echo "CPUs:          ${SLURM_CPUS_PER_TASK:-N/A}"
echo "Memory:        ${SLURM_MEM_PER_NODE:-N/A}MB"
echo "Node:          ${SLURM_NODELIST:-local}"
echo "Start Time:    $(date)"
echo "============================================"

# Run from the arm folder
cd "$PIPELINE_DIR"

# Print the command
echo ""
echo "Running: Rscript run_pipeline_bins_dense.R --config \"$CONFIG_PATH\" --steps $STEP_NUM"
echo ""

# Point the step scripts to the config and run the step
export SCMULTIPREDICT_CONFIG="$CONFIG_PATH"
Rscript run_pipeline_bins_dense.R --config "$CONFIG_PATH" --steps "$STEP_NUM"

# Print the exit code
EXIT_CODE=$?

echo ""
echo "============================================"
echo "Step $STEP_NUM completed at $(date)"
echo "Exit code: $EXIT_CODE"
echo "============================================"

exit $EXIT_CODE
