#!/bin/bash
# ============================================================================
# Cluster Settings Template - Combined (RNA+ATAC) Pipeline
# ============================================================================
# Copy to submit_settings.sh and edit for your cluster:
#   cp submit_settings.template.sh submit_settings.sh
# ============================================================================

# ─── SLURM Partition ─────────────────────────────────────────────────────────
PARTITION="compute"
GPU_PARTITION="gpu"

# ─── Conda Environment Names ─────────────────────────────────────────────────
CONDA_ENV_R="r-bioc-43"
CONDA_ENV_PYTHON="python_env"

# ─── External Configs Directory ──────────────────────────────────────────────
# Per-dataset configs live OUTSIDE the repo. Each dataset has its own subfolder:
#   CONFIGS_DIR/SAMPLE_NAME/config.R
# Create a config for each dataset:
#   mkdir -p CONFIGS_DIR/MY_DATASET
#   cp /path/to/scMultiPreDICT/combined/R/config_template.R CONFIGS_DIR/MY_DATASET/config.R
CONFIGS_DIR="$HOME/scMultiPreDICT_configs/combined"   # <-- EDIT THIS

# ─── Log Directory ───────────────────────────────────────────────────────────
# Logs are organized as: LOG_BASE_DIR/<dataset_name>/<step_name>_<jobid>.log
LOG_BASE_DIR="$HOME/scMultiPreDICT_logs/combined"

# ─── Per-Step Resource Allocation ─────────────────────────────────────────────

# Step 1: Quality Control & Preprocessing
STEP_1_CPUS=8
STEP_1_MEM="64G"
STEP_1_TIME="04:00:00"

# Step 2: Data Splitting
STEP_2_CPUS=4
STEP_2_MEM="32G"
STEP_2_TIME="01:00:00"

# Step 3: Metacell Creation (method-dependent)
STEP_3_CPUS=32
STEP_3_MEM="256G"
STEP_3_TIME="08:00:00"

# Step 4: Feature Extraction
STEP_4_CPUS=32
STEP_4_MEM="256G"
STEP_4_TIME="12:00:00"

# Step 5: Linear + Random Forest Model Training
STEP_5_CPUS=32
STEP_5_MEM="128G"
STEP_5_TIME="12:00:00"

# Step 6: Neural Network Training
STEP_6_CPUS=16
STEP_6_MEM="64G"
STEP_6_TIME="24:00:00"

# Mandatory new-model jobs submitted by ../submit_new_models.sh
XGB_CPUS=16
XGB_MEM="64G"
XGB_TIME="12:00:00"

PYTORCH_EXPORT_CPUS=4
PYTORCH_EXPORT_MEM="64G"
PYTORCH_EXPORT_TIME="06:00:00"

# Native PyTorch MLP (optional replacement/comparison for the R/Keras MLP)
MLP_CPUS=4
MLP_MEM="32G"
MLP_TIME="12:00:00"
MLP_GPUS=1
MLP_PARAM_LABEL="h256_l3_drop0.1_ep100_bs256_lr0.001_wd0.0001_pat10_seed123"
MLP_ARGS="--hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123"

RESNET_CPUS=4
RESNET_MEM="64G"
RESNET_TIME="24:00:00"
RESNET_GPUS=1
RESNET_PARAM_LABEL="h128_b3_drop0.1_ep200_bs256_lr0.001_wd0.0001_pat15_seed123"
RESNET_ARGS=""

# Fail rather than silently using CPU if a scheduled GPU is unavailable.
PYTORCH_REQUIRE_GPU=true

# Optional SHAP overrides used by submit_shap.sh.
# If left unset, SHAP jobs fall back to STEP_6 resources and CONDA_ENV_R.
# SHAP_CPUS=8
# SHAP_MEM="64G"
# SHAP_TIME="24:00:00"
# SHAP_CONDA_ENV="$CONDA_ENV_R"
# SHAP_ARRAY_CONCURRENCY=10
# SHAP_AGG_CPUS=4
# SHAP_AGG_MEM="16G"
# SHAP_AGG_TIME="02:00:00"

# ─── Optional Cross-Dataset Generalization Overrides ─────────────────────────
# submit_cross_datasets.sh uses STEP_5_* for linear/tree jobs and STEP_6_* for
# neural-network jobs by default. Uncomment these only if cross-dataset jobs need
# different resources.
#
# CROSS_LINEAR_CPUS=32
# CROSS_LINEAR_MEM="128G"
# CROSS_LINEAR_TIME="12:00:00"
# CROSS_LINEAR_CONDA_ENV="$CONDA_ENV_R"
#
# CROSS_NN_CPUS=16
# CROSS_NN_MEM="64G"
# CROSS_NN_TIME="24:00:00"
# CROSS_NN_CONDA_ENV="$CONDA_ENV_R"
# CROSS_NN_TF_CONDA_ENV="your_r_tensorflow_env"
#
# ─── Optional Dense Genome-wide Bin Overrides ────────────────────────────────
# The dense genome-wide combined workflow has 7 steps:
#   1 = QC
#   2 = data splitting
#   3 = genome-wide binning
#   4 = metacell creation
#   5 = feature extraction
#   6 = linear models
#   7 = neural network
#
# If these are left unset, submit_datasets_bins_dense.sh falls back to the
# standard STEP_1 ... STEP_6 settings as follows:
#   dense step 1 -> STEP_1
#   dense step 2 -> STEP_2
#   dense step 3 -> STEP_3
#   dense step 4 -> STEP_3
#   dense step 5 -> STEP_4
#   dense step 6 -> STEP_5
#   dense step 7 -> STEP_6
#
# Uncomment and tune these if the genome-wide dense workflow needs different
# resources than the standard combined pipeline.
#
# DENSE_STEP_1_CPUS=8
# DENSE_STEP_1_MEM="64G"
# DENSE_STEP_1_TIME="04:00:00"
#
# DENSE_STEP_2_CPUS=4
# DENSE_STEP_2_MEM="32G"
# DENSE_STEP_2_TIME="01:00:00"
#
# DENSE_STEP_3_CPUS=32
# DENSE_STEP_3_MEM="192G"
# DENSE_STEP_3_TIME="24:00:00"
#
# DENSE_STEP_4_CPUS=32
# DENSE_STEP_4_MEM="256G"
# DENSE_STEP_4_TIME="24:00:00"
#
# DENSE_STEP_5_CPUS=32
# DENSE_STEP_5_MEM="256G"
# DENSE_STEP_5_TIME="12:00:00"
#
# DENSE_STEP_6_CPUS=32
# DENSE_STEP_6_MEM="128G"
# DENSE_STEP_6_TIME="12:00:00"
#
# DENSE_STEP_7_CPUS=16
# DENSE_STEP_7_MEM="64G"
# DENSE_STEP_7_TIME="24:00:00"
