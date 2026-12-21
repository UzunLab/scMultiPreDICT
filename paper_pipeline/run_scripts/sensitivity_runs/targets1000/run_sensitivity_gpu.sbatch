#!/bin/bash
# PyTorch MLP and ResNet for one sensitivity run; array task i follows CPU task i (aftercorr).
# Uses the paper_pipeline folder (SCMP_REPO), TARGETS1000 configs, 100 targets per context.
# Uses the same task list as run_sensitivity_cpu.sbatch; tasks with run_models=no exit immediately.

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Task list, paper_pipeline folder and config root
: "${TASK_FILE:?TASK_FILE is not set}"
REPO="${SCMP_REPO:?SCMP_REPO is not set (paper_pipeline folder)}"
CONFIG_ROOT=${SCMP_RUNS_ROOT}/TARGETS1000

# Arm, context, parameter override, steps and model flag; exit when the task has no models
IFS=$'\t' read -r ARM DATASET OVERRIDE STEPS RUN_MODELS < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASK_FILE")
[ "$RUN_MODELS" = "yes" ] || { echo "No models for task ${SLURM_ARRAY_TASK_ID}"; exit 0; }
# Set the parameter value of this run
export "$OVERRIDE"
# 100-target list of this context (target redesign sensitivity runs)
export SCMP_HVG_GENE_FILE="$(dirname "$TASK_FILE")/../target_genes/${DATASET}.txt"
[ -f "$SCMP_HVG_GENE_FILE" ] || { echo "Target list not found: $SCMP_HVG_GENE_FILE"; exit 1; }

# Config folder and submit settings of the arm
case "$ARM" in
    combined)  ARM_DIR=scRNA_scATAC; SETTINGS=$CONFIG_ROOT/scRNA_scATAC/jobs/settings/combined_submit_settings.sh ;;
    rna_only)  ARM_DIR=scRNA_only;   SETTINGS=$CONFIG_ROOT/scRNA_only/jobs/settings/rna_submit_settings.sh ;;
    atac_only) ARM_DIR=scATAC_only;  SETTINGS=$CONFIG_ROOT/scATAC_only/jobs/settings/atac_submit_settings.sh ;;
    *) echo "Unknown arm: $ARM"; exit 1 ;;
esac
# Same PyTorch environment and ResNet label as the main runs of this arm
CONDA_ENV_PYTHON=$(bash -c "source '$SETTINGS' >/dev/null 2>&1; echo \"\$CONDA_ENV_PYTHON\"")
RESNET_PARAM_LABEL=$(bash -c "source '$SETTINGS' >/dev/null 2>&1; echo \"\$RESNET_PARAM_LABEL\"")

# Arm, Python environment, pipeline folder and config; a GPU is required
export ARM CONDA_ENV_PYTHON
export PIPELINE_DIR="$REPO/$ARM"
export CONFIG_PATH="$CONFIG_ROOT/$ARM_DIR/configs/$DATASET/config.R"
export SCMULTIPREDICT_CONFIG="$CONFIG_PATH"
export CONDA_ENV_R=r_bioc_43
export MODEL_REQUIRE_GPU=true

echo "Task ${SLURM_ARRAY_TASK_ID}: arm=$ARM dataset=$DATASET $OVERRIDE  start=$(date)"

# MLP with the defaults used by submit_new_models.sh for the main runs
MODEL_NAME=mlp \
MODEL_PARAM_LABEL=h256_l3_drop0.1_ep100_bs256_lr0.001_wd0.0001_pat10_seed123 \
MODEL_ARGS="--hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123 --no-save-model" \
    bash "$REPO/shared/slurm/run_new_model.sbatch"

MODEL_NAME=resnet MODEL_PARAM_LABEL="$RESNET_PARAM_LABEL" MODEL_ARGS="--no-save-model" \
    bash "$REPO/shared/slurm/run_new_model.sbatch"

# Remove this run's PyTorch feature export (model input only); default-parameter exports are never removed
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV_R"
export R_LIBS="$CONDA_PREFIX/lib/R/library" R_LIBS_USER="$CONDA_PREFIX/lib/R/library" R_LIBS_SITE=""
# Export folder: the config's feature folder under features_extracted_pytorch
EXPORT_DIR=$(Rscript -e "suppressMessages(suppressWarnings(capture.output(source('$CONFIG_PATH')))); cat(sub('/features_extracted/', '/features_extracted_pytorch/', OUTPUT_FEATURES_DIR, fixed = TRUE))" | tail -1)
# Keep default-parameter exports, remove the others, leave unexpected paths
case "$EXPORT_DIR" in
    */features_extracted_pytorch/"$DATASET"/*/k20/w250kb_hvg1000|*/features_extracted_pytorch/"$DATASET"/*/k20/hvg1000|*/features_extracted_pytorch/"$DATASET"/*/k20/w250kb)
        echo "Default-parameter export kept: $EXPORT_DIR" ;;
    */features_extracted_pytorch/"$DATASET"/*)
        [ -d "$EXPORT_DIR" ] && rm -rf "$EXPORT_DIR" && echo "Removed export: $EXPORT_DIR" ;;
    *)
        echo "Unexpected export path, not removed: $EXPORT_DIR" ;;
esac

echo "Finished: $(date)"
