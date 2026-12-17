#!/bin/bash
# ============================================================================
# SHAP Gene Runner - Combined (RNA+ATAC)
# ============================================================================
# Submitted by combined/submit_shap.sh as a Slurm array.
#
# Required environment variables:
#   CONFIG_PATH
#   PIPELINE_DIR
#   CONDA_ENV_NAME
#   GENE_LIST_FILE
#   GENE_SET
#   BACKEND
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Stop if a required variable is missing
for var in CONFIG_PATH PIPELINE_DIR CONDA_ENV_NAME GENE_LIST_FILE GENE_SET BACKEND; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: Required environment variable $var is not set."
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

# Activate the environment, use its R library and point the scripts to the config
conda activate "$CONDA_ENV_NAME"

export R_LIBS="$CONDA_PREFIX/lib/R/library"
export R_LIBS_USER="$CONDA_PREFIX/lib/R/library"
export R_LIBS_SITE=""
export SCMULTIPREDICT_CONFIG="$CONFIG_PATH"

# Gene of this array task: line SLURM_ARRAY_TASK_ID of the gene list
GENE_NAME="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GENE_LIST_FILE")"
if [ -z "$GENE_NAME" ]; then
    echo "ERROR: No gene found for array task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

# Run from the arm folder
cd "$PIPELINE_DIR"

# Print the job details
echo "============================================"
echo "scMultiPreDICT - SHAP Gene Job"
echo "============================================"
echo "Job ID:        ${SLURM_JOB_ID:-local}"
echo "Array Task:    ${SLURM_ARRAY_TASK_ID:-local}"
echo "Config:        ${CONFIG_PATH}"
echo "Gene Set:      ${GENE_SET}"
echo "Gene:          ${GENE_NAME}"
echo "Backend:       ${BACKEND}"
echo "Feature arm:   ${SHAP_FEATURE_ARM:-default}"
echo "Conda Env:     ${CONDA_DEFAULT_ENV:-$CONDA_ENV_NAME}"
echo "CPUs:          ${SLURM_CPUS_PER_TASK:-N/A}"
echo "Start Time:    $(date)"
echo "============================================"

# SHAP command for this gene
cmd=(
    Rscript
    R/07_shap_feature_importance.R
    --config "$CONFIG_PATH"
    --gene "$GENE_NAME"
    --gene-set "$GENE_SET"
    --backend "$BACKEND"
)

# Add the optional settings that are set
if [ -n "${SHAP_FEATURE_ARM:-}" ]; then
    cmd+=(--feature-arm "$SHAP_FEATURE_ARM")
fi
if [ -n "${RF_RETRAIN_IF_MISSING:-}" ]; then
    cmd+=(--rf-retrain-if-missing "$RF_RETRAIN_IF_MISSING")
fi
if [ -n "${SHAP_BACKGROUND:-}" ]; then
    cmd+=(--background "$SHAP_BACKGROUND")
fi
if [ -n "${SHAP_MAX_TEST_CELLS:-}" ]; then
    cmd+=(--max-test-cells "$SHAP_MAX_TEST_CELLS")
fi
if [ -n "${SHAP_NSAMPLES:-}" ]; then
    cmd+=(--nsamples "$SHAP_NSAMPLES")
fi
if [ -n "${SHAP_TOP_N:-}" ]; then
    cmd+=(--top-n "$SHAP_TOP_N")
fi

# Print and run the command
echo "Running: ${cmd[*]}"
"${cmd[@]}"

# Print the exit code
EXIT_CODE=$?

echo ""
echo "============================================"
echo "SHAP job completed at $(date)"
echo "Exit code: $EXIT_CODE"
echo "============================================"

exit $EXIT_CODE
