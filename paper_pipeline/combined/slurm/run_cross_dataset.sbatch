#!/bin/bash
# ============================================================================
# Cross-Dataset Model Runner - Combined Pipeline
# ============================================================================
# This runner is submitted by combined/submit_cross_datasets.sh.
#
# Required environment variables:
#   TRAIN_CONFIG_PATH   - Absolute path to the source/training dataset config.R
#   TEST_CONFIG_PATH    - Absolute path to the external/evaluation config.R
#   PIPELINE_DIR        - Absolute path to the combined/ directory
#   CONDA_ENV_NAME      - Conda environment used to run Rscript
#   MODEL_TYPE          - linear or nn
#
# Optional environment variables:
#   FEATURE_ARM         - peak_approach, bins_500bp_tss, bins_500bp_genomewide,
#                         config, or auto
#   GENE_SET            - HVG, Random_genes, both, config, or auto
#   EXTERNAL_SPLITS     - test, all, or comma-separated train/validation/test
#   MIN_COMMON_FEATURES - minimum shared predictor columns per target gene
#   PREDICTORS          - all (RNA genes + ATAC features) or rna (RNA genes only); linear jobs only
#   MAX_GENES           - optional quick-test cap
#   MODEL_MODE_OPTION   - refit or pretrained
#   RUN_LABEL           - optional path-safe output/log label for reruns
#   NN_TF_CONDA_ENV     - optional TensorFlow env passed to 06a via --conda-env
#   TRAIN_FEATURE_DIR   - optional explicit source feature directory
#   TEST_FEATURE_DIR    - optional explicit external feature directory
#   TRAIN_MODEL_DIR     - optional explicit source model directory for pretrained mode
#   CROSS_OUTPUT_DIR    - optional explicit output directory
#   ALLOW_SPECIES_MISMATCH - optional true/false to bypass species guard
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Stop if a required variable is missing
for var in TRAIN_CONFIG_PATH TEST_CONFIG_PATH PIPELINE_DIR CONDA_ENV_NAME MODEL_TYPE; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: Required environment variable $var is not set."
        echo "This script should be submitted via submit_cross_datasets.sh"
        exit 1
    fi
done

# Find and load conda's shell setup
CONDA_FOUND=false
for conda_init in "$HOME/miniconda3/etc/profile.d/conda.sh"                   "$HOME/anaconda3/etc/profile.d/conda.sh"                   "$HOME/miniforge3/etc/profile.d/conda.sh"                   "$HOME/mambaforge/etc/profile.d/conda.sh"; do
    if [ -f "$conda_init" ]; then
        source "$conda_init"
        CONDA_FOUND=true
        break
    fi
done

# Otherwise use the conda found on PATH
if ! $CONDA_FOUND && command -v conda >/dev/null 2>&1; then
    CONDA_BASE=$(conda info --base 2>/dev/null || true)
    if [ -n "$CONDA_BASE" ] && [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]; then
        source "$CONDA_BASE/etc/profile.d/conda.sh"
        CONDA_FOUND=true
    else
        eval "$(conda shell.bash hook)"
        CONDA_FOUND=true
    fi
fi

# Stop if conda was not found
if ! $CONDA_FOUND; then
    echo "ERROR: Cannot find conda initialization script"
    exit 1
fi

# Activate the environment and use its R library
conda activate "$CONDA_ENV_NAME"

export R_LIBS="$CONDA_PREFIX/lib/R/library"
export R_LIBS_USER="$CONDA_PREFIX/lib/R/library"
export R_LIBS_SITE=""

# Script for the model type: 05a for linear and tree models, 06a for the neural network
MODEL_TYPE_LOWER=$(printf '%s' "$MODEL_TYPE" | tr '[:upper:]' '[:lower:]')
case "$MODEL_TYPE_LOWER" in
    linear|linear_tree|linear-tree|tree)
        SCRIPT_NAME="R/05a_cross_dataset_linear_tree_models.R"
        MODEL_LABEL="linear"
        ;;
    nn|neural|neural_network|neural-network|deepnn)
        SCRIPT_NAME="R/06a_cross_dataset_neural_network.R"
        MODEL_LABEL="nn"
        ;;
    *)
        echo "ERROR: Unknown MODEL_TYPE: $MODEL_TYPE"
        echo "Allowed values: linear, nn"
        exit 1
        ;;
esac

# Defaults of the optional settings; semicolons in the split list become commas
FEATURE_ARM="${FEATURE_ARM:-config}"
GENE_SET="${GENE_SET:-config}"
EXTERNAL_SPLITS="${EXTERNAL_SPLITS:-test}"
EXTERNAL_SPLITS="${EXTERNAL_SPLITS//;/,}"
MIN_COMMON_FEATURES="${MIN_COMMON_FEATURES:-1}"
PREDICTORS="${PREDICTORS:-all}"
MODEL_MODE_OPTION="${MODEL_MODE_OPTION:-refit}"
RUN_LABEL="${RUN_LABEL:-}"

# Cross-dataset command
cmd=(
    Rscript
    "$SCRIPT_NAME"
    --train-config "$TRAIN_CONFIG_PATH"
    --test-config "$TEST_CONFIG_PATH"
    --external-splits "$EXTERNAL_SPLITS"
    --min-common-features "$MIN_COMMON_FEATURES"
    --model-mode "$MODEL_MODE_OPTION"
)

# Add the optional settings that are set
if [ -n "$FEATURE_ARM" ] && [ "$FEATURE_ARM" != "config" ] && [ "$FEATURE_ARM" != "auto" ]; then
    cmd+=(--feature-arm "$FEATURE_ARM")
fi

if [ -n "$GENE_SET" ] && [ "$GENE_SET" != "config" ] && [ "$GENE_SET" != "auto" ]; then
    cmd+=(--gene-set "$GENE_SET")
fi

if [ -n "$RUN_LABEL" ]; then
    cmd+=(--run-label "$RUN_LABEL")
fi

# Predictor set is a 05a option only
if [ "$PREDICTORS" != "all" ] && [ "$SCRIPT_NAME" = "R/05a_cross_dataset_linear_tree_models.R" ]; then
    cmd+=(--predictors "$PREDICTORS")
fi

# Optional quick-test cap and explicit folders
if [ -n "${MAX_GENES:-}" ]; then
    cmd+=(--max-genes "$MAX_GENES")
fi

if [ -n "${TRAIN_FEATURE_DIR:-}" ]; then
    cmd+=(--train-feature-dir "$TRAIN_FEATURE_DIR")
fi

if [ -n "${TEST_FEATURE_DIR:-}" ]; then
    cmd+=(--test-feature-dir "$TEST_FEATURE_DIR")
fi

if [ -n "${TRAIN_MODEL_DIR:-}" ]; then
    cmd+=(--train-model-dir "$TRAIN_MODEL_DIR")
fi

if [ -n "${CROSS_OUTPUT_DIR:-}" ]; then
    cmd+=(--output-dir "$CROSS_OUTPUT_DIR")
fi

# Allow a species mismatch when set to a true value
if [ -n "${ALLOW_SPECIES_MISMATCH:-}" ]; then
    case "$(printf '%s' "$ALLOW_SPECIES_MISMATCH" | tr '[:upper:]' '[:lower:]')" in
        true|t|1|yes|y)
            cmd+=(--allow-species-mismatch)
            ;;
    esac
fi

# Cores for linear jobs; TensorFlow environment for neural network jobs
if [ "$MODEL_LABEL" = "linear" ]; then
    cmd+=(--cores "${SLURM_CPUS_PER_TASK:-1}")
fi

if [ "$MODEL_LABEL" = "nn" ] && [ -n "${NN_TF_CONDA_ENV:-}" ]; then
    cmd+=(--conda-env "$NN_TF_CONDA_ENV")
fi

# Print the job details
echo "============================================"
echo "scMultiPreDICT - Cross-Dataset Model"
echo "============================================"
echo "Job ID:          ${SLURM_JOB_ID:-local}"
echo "Job Name:        ${SLURM_JOB_NAME:-local}"
echo "Model:           $MODEL_LABEL"
echo "Train Config:    $TRAIN_CONFIG_PATH"
echo "External Config: $TEST_CONFIG_PATH"
echo "Feature Arm:     $FEATURE_ARM"
echo "Model Mode:      $MODEL_MODE_OPTION"
echo "Gene Set:        $GENE_SET"
echo "Run Label:       ${RUN_LABEL:-<none>}"
echo "External Splits: $EXTERNAL_SPLITS"
echo "Pipeline Dir:    $PIPELINE_DIR"
echo "Conda Env:       ${CONDA_DEFAULT_ENV:-$CONDA_ENV_NAME}"
echo "CPUs:            ${SLURM_CPUS_PER_TASK:-N/A}"
echo "Memory:          ${SLURM_MEM_PER_NODE:-N/A}MB"
echo "Node:            ${SLURM_NODELIST:-local}"
echo "Start Time:      $(date)"
echo "============================================"

# Run from the arm folder, print the command and run it
cd "$PIPELINE_DIR"

echo ""
printf 'Running:'
printf ' %q' "${cmd[@]}"
echo ""
echo ""

"${cmd[@]}"

# Print the exit code
EXIT_CODE=$?

echo ""
echo "============================================"
echo "Cross-dataset job completed at $(date)"
echo "Exit code: $EXIT_CODE"
echo "============================================"

exit $EXIT_CODE
