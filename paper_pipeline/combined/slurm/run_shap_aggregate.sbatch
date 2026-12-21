#!/bin/bash
# ============================================================================
# SHAP Aggregation Runner - Combined (RNA+ATAC)
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Stop if a required variable is missing
for var in CONFIG_PATH PIPELINE_DIR CONDA_ENV_NAME GENE_SET BACKEND; do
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

# Run from the arm folder
cd "$PIPELINE_DIR"

# Print the job details
echo "============================================"
echo "scMultiPreDICT - SHAP Aggregation"
echo "============================================"
echo "Job ID:        ${SLURM_JOB_ID:-local}"
echo "Config:        ${CONFIG_PATH}"
echo "Gene Set:      ${GENE_SET}"
echo "Backend:       ${BACKEND}"
echo "Feature arm:   ${SHAP_FEATURE_ARM:-default}"
echo "Conda Env:     ${CONDA_DEFAULT_ENV:-$CONDA_ENV_NAME}"
echo "Start Time:    $(date)"
echo "============================================"

# Aggregation command for this gene set
cmd=(
    Rscript
    R/08_aggregate_shap_results.R
    --config "$CONFIG_PATH"
    --gene-set "$GENE_SET"
    --backend "$BACKEND"
)

# Add the optional settings that are set
if [ -n "${SHAP_FEATURE_ARM:-}" ]; then
    cmd+=(--feature-arm "$SHAP_FEATURE_ARM")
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
echo "SHAP aggregation completed at $(date)"
echo "Exit code: $EXIT_CODE"
echo "============================================"

exit $EXIT_CODE
