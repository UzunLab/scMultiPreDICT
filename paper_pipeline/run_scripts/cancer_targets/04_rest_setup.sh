#!/bin/bash
# Remaining cancer targets (03_rest_targets.py), combined and RNA-only arms, at the settings of the top-100 runs.
# Reads the existing splits and k20 metacells; features, exports, results and logs go to their own folder.
# Phase "configs": copies each sample's config and each arm's settings with the changes below.
# Phase "submit":  feature extraction, linear and random forest, XGBoost, MLP and ResNet.
# Phases "atac_configs" and "atac_submit": the same for the ATAC-only arm, which also builds its metacells.
# Usage: bash 04_rest_setup.sh configs|atac_configs
#        bash 04_rest_setup.sh submit|atac_submit [--dry-run]

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Phase from the first argument
PHASE="${1:?Give the phase: configs or submit}"
# Run folder, code checkout, results folder, output folder, setup folder and cancer samples
PEAK=${SCMP_RUNS_ROOT}
REPO=${SCMP_REPO}
CORE=${SCMP_REPO}
RESULTS=${SCMP_RESULTS_ROOT}
ROOT=$RESULTS/CANCER_REST_TARGETS_2026-11-07
SETUP="$PEAK/CANCER_REST_TARGETS"
SAMPLES="Squamous_Carcinoma_CA5 Squamous_Carcinoma_CA8 Squamous_Carcinoma_HC1 Squamous_Carcinoma_HC2 LUAD_T255 LUAD_T264"

case "$PHASE" in
  configs)
    # Config of each arm and sample
    for ARM in scRNA_scATAC scRNA_only; do
      for SAMPLE in $SAMPLES; do
        OUT="$SETUP/$ARM/configs/$SAMPLE"
        mkdir -p "$OUT"
        # Own target list, features and results; no fitted models saved; PyTorch exports next to the features
        sed -E \
          -e "s|^CANCER_TARGET_GENE_FILE <- .*|CANCER_TARGET_GENE_FILE <- \"$ROOT/targets/$SAMPLE.txt\"|" \
          -e "s|^BASE_FEATURES_DIR <- .*|BASE_FEATURES_DIR <- \"$ROOT/$ARM/data/processed\"|" \
          -e "s|^BASE_RESULTS_DIR <- .*|BASE_RESULTS_DIR <- \"$ROOT/$ARM/results\"\nBASE_PYTORCH_EXPORT_DIR <- \"$ROOT/$ARM/data/processed\"|" \
          -e "s|^SAVE_TRAINED_MODELS <- .*|SAVE_TRAINED_MODELS <- FALSE|" \
          "$PEAK/$ARM/configs/$SAMPLE/config.R" > "$OUT/config.R"
        # The RNA-only export always writes under BASE_OUTPUT_DIR, so its networks must read from there
        if [ "$ARM" = scRNA_only ]; then sed -i '/^BASE_PYTORCH_EXPORT_DIR <- /d' "$OUT/config.R"; fi
      done
    done
    # Settings: own configs and logs; the longest model step gets 4 days and the combined arm 16 CPUs
    mkdir -p "$SETUP/scRNA_scATAC/settings" "$SETUP/scRNA_only/settings"
    sed -E \
      -e "s|^CONFIGS_DIR=.*|CONFIGS_DIR=\"$SETUP/scRNA_scATAC/configs\"|" \
      -e "s|^LOG_BASE_DIR=.*|LOG_BASE_DIR=\"$ROOT/scRNA_scATAC/logs\"|" \
      -e 's|^STEP_5_CPUS=.*|STEP_5_CPUS=16|' \
      -e 's|^STEP_5_TIME=.*|STEP_5_TIME="4-00:00:00"|' \
      "$PEAK/scRNA_scATAC/jobs/settings/combined_submit_settings.sh" > "$SETUP/scRNA_scATAC/settings/settings.sh"
    sed -E \
      -e "s|^CONFIGS_DIR=.*|CONFIGS_DIR=\"$SETUP/scRNA_only/configs\"|" \
      -e "s|^LOG_BASE_DIR=.*|LOG_BASE_DIR=\"$ROOT/scRNA_only/logs\"|" \
      -e 's|^STEP_3_TIME=.*|STEP_3_TIME="4-00:00:00"|' \
      "$PEAK/scRNA_only/jobs/settings/rna_submit_settings.sh" > "$SETUP/scRNA_only/settings/settings.sh"
    ;;
  submit)
    # Pass --dry-run through; samples as a comma-separated list
    EXTRA=()
    [ "${2:-}" = "--dry-run" ] && EXTRA+=(--dry-run)
    DATASETS=$(echo "$SAMPLES" | tr ' ' ',')
    # Network settings of the top-100 runs, without saving weights
    export MLP_ARGS="--hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123 --no-save-model"
    export RESNET_ARGS="--no-save-model"
    # Features (step 4 combined, step 2 RNA-only), linear and random forest, then XGBoost, MLP and ResNet
    cd "$REPO"
    bash combined/submit_datasets.sh --settings "$SETUP/scRNA_scATAC/settings/settings.sh" --datasets "$DATASETS" \
      --start-step 4 --stop-step 5 --new-models xgboost,mlp,resnet "${EXTRA[@]}"
    bash rna_only/submit_datasets.sh --settings "$SETUP/scRNA_only/settings/settings.sh" --datasets "$DATASETS" \
      --start-step 2 --stop-step 3 --new-models xgboost,mlp,resnet "${EXTRA[@]}"
    ;;
  rna_networks)
    # MLP and ResNet of the RNA-only samples named in the third argument, from their finished export
    # Pass --dry-run through
    EXTRA=()
    [ "${3:-}" = "--dry-run" ] && EXTRA+=(--dry-run)
    export MLP_ARGS="--hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123 --no-save-model"
    export RESNET_ARGS="--no-save-model"
    cd "$REPO"
    bash submit_new_models.sh --arm rna_only --settings "$SETUP/scRNA_only/settings/settings.sh" \
      --datasets "${2:?Give the samples, comma separated}" --models mlp,resnet --use-existing-export "${EXTRA[@]}"
    ;;
  atac_configs)
    # Config of each sample
    for SAMPLE in $SAMPLES; do
      OUT="$SETUP/scATAC_only/configs/$SAMPLE"
      mkdir -p "$OUT"
      # Current ATAC-only config with the cancer sample, the existing splits, own outputs and all eligible genes as targets
      sed -E \
        -e "s|PBMC_10K_D1_NK|$SAMPLE|g" \
        -e "s|^COMBINED_PIPELINE_DIR <- .*|COMBINED_PIPELINE_DIR <- \"$RESULTS/scRNA_scATAC/data/processed\"\nRNA_METACELL_DIR <- \"$RESULTS/scRNA_only/data/processed\"|" \
        -e "s|^BASE_OUTPUT_DIR <- .*|BASE_OUTPUT_DIR <- \"$ROOT/scATAC_only/data/processed\"|" \
        -e "s|^BASE_METACELLS_DIR <- .*|BASE_METACELLS_DIR <- \"$ROOT/scATAC_only/data/processed\"|" \
        -e "s|^BASE_FEATURES_DIR <- .*|BASE_FEATURES_DIR <- \"$ROOT/scATAC_only/data/processed\"|" \
        -e "s|^BASE_RESULTS_DIR <- .*|BASE_RESULTS_DIR <- \"$ROOT/scATAC_only/results\"|" \
        -e "s|^MODEL_GENE_SET <- .*|MODEL_GENE_SET <- \"Cancer_targets\"|" \
        -e "s|^RANDOM_GENE_FILE <- .*|RANDOM_GENE_FILE <- \"\"\nANALYSIS_MODE <- \"cancer\"\nCANCER_TARGET_GENE_FILE <- \"$ROOT/targets/atac_only/$SAMPLE.txt\"\nCANCER_TARGET_SET_NAME <- \"Cancer_targets\"\nACTIVE_TARGET_GENE_FILES <- setNames(list(CANCER_TARGET_GENE_FILE), CANCER_TARGET_SET_NAME)|" \
        "$PEAK/TARGETS1000/scATAC_only/configs/PBMC_10K_D1_NK/config.R" > "$OUT/config.R"
    done
    # Settings: own configs and logs
    mkdir -p "$SETUP/scATAC_only/settings"
    sed -E \
      -e "s|^CONFIGS_DIR=.*|CONFIGS_DIR=\"$SETUP/scATAC_only/configs\"|" \
      -e "s|^LOG_BASE_DIR=.*|LOG_BASE_DIR=\"$ROOT/scATAC_only/logs\"|" \
      "$PEAK/TARGETS1000/scATAC_only/jobs/settings/atac_submit_settings.sh" > "$SETUP/scATAC_only/settings/settings.sh"
    ;;
  atac_submit)
    # Pass --dry-run through; samples as a comma-separated list
    EXTRA=()
    [ "${2:-}" = "--dry-run" ] && EXTRA+=(--dry-run)
    DATASETS=$(echo "$SAMPLES" | tr ' ' ',')
    # Code checkout of the main ATAC-only runs
    export SCMP_REPO="$CORE"
    cd "$CORE"
    # Metacells, features, linear and random forest, then XGBoost, MLP and ResNet
    bash atac_only/submit_datasets.sh --settings "$SETUP/scATAC_only/settings/settings.sh" --datasets "$DATASETS" \
      --start-step 1 --stop-step 3 --new-models xgboost,mlp,resnet "${EXTRA[@]}"
    ;;
  *)
    echo "Unknown phase: $PHASE" >&2
    exit 1
    ;;
esac
