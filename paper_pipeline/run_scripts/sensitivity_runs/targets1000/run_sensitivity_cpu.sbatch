#!/bin/bash
# One sensitivity run per array task: pipeline steps for one arm/dataset/parameter value,
# then XGBoost and the PyTorch feature export. Task list columns (tab-separated):
#   arm  dataset  override(VAR=value)  steps(e.g. 3,4,5)  run_models(yes/no)
# Uses the paper_pipeline folder (SCMP_REPO), TARGETS1000 configs, 100 targets per context.

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Task list, paper_pipeline folder and config root
: "${TASK_FILE:?TASK_FILE is not set}"
REPO="${SCMP_REPO:?SCMP_REPO is not set (paper_pipeline folder)}"
CONFIG_ROOT=${SCMP_RUNS_ROOT}/TARGETS1000

# Arm, context, parameter override, steps and model flag of this task
IFS=$'\t' read -r ARM DATASET OVERRIDE STEPS RUN_MODELS < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASK_FILE")
# Set the parameter value of this run
export "$OVERRIDE"
# 100-target list of this context (target redesign sensitivity runs)
export SCMP_HVG_GENE_FILE="$(dirname "$TASK_FILE")/../target_genes/${DATASET}.txt"
[ -f "$SCMP_HVG_GENE_FILE" ] || { echo "Target list not found: $SCMP_HVG_GENE_FILE"; exit 1; }

# Config folder of the arm
case "$ARM" in
    combined)  ARM_DIR=scRNA_scATAC ;;
    rna_only)  ARM_DIR=scRNA_only ;;
    atac_only) ARM_DIR=scATAC_only ;;
    *) echo "Unknown arm: $ARM"; exit 1 ;;
esac
# Arm, pipeline folder, config and R environment
export ARM
export PIPELINE_DIR="$REPO/$ARM"
export CONFIG_PATH="$CONFIG_ROOT/$ARM_DIR/configs/$DATASET/config.R"
export SCMULTIPREDICT_CONFIG="$CONFIG_PATH"
export CONDA_ENV_R=r_bioc_43
# Keep metrics and predictions only; fitted model objects are not saved for sensitivity runs
export SCMP_SAVE_TRAINED_MODELS=FALSE

echo "Task ${SLURM_ARRAY_TASK_ID}: arm=$ARM dataset=$DATASET $OVERRIDE steps=$STEPS models=$RUN_MODELS  start=$(date)"

# R environment
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV_R"
export R_LIBS="$CONDA_PREFIX/lib/R/library" R_LIBS_USER="$CONDA_PREFIX/lib/R/library" R_LIBS_SITE=""

# Run from the arm's pipeline folder
cd "$PIPELINE_DIR"
# One R session per step, as in the main runs, so packages loaded by one step cannot mask functions in the next
# steps "-" = pipeline steps already done; run the models only
if [ "$STEPS" != "-" ]; then
    for step in ${STEPS//,/ }; do
        echo "--- step $step  $(date)"
        Rscript run_pipeline.R --config "$CONFIG_PATH" --steps "$step"
    done
fi

# XGBoost, then the PyTorch feature export
if [ "$RUN_MODELS" = "yes" ]; then
    for model in xgboost export; do
        echo "--- $model  $(date)"
        MODEL_NAME=$model bash "$REPO/shared/slurm/run_new_model.sbatch"
    done
fi
echo "Finished: $(date)"
