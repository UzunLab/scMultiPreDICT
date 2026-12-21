#!/bin/bash
# XGBoost, PyTorch export, MLP and ResNet on the 500 bp bin features, for the combined and ATAC-only arms.
# Writes the bin overlay configs first (make_bin_overlay_configs.R), then submits through submit_new_models.sh with
# the *_bins settings files. Requires the bin feature extraction to have finished for every dataset.
# Usage: bash submit_bin_new_models.sh dataset1,dataset2,... [--root DIR] [--dry-run]
#        --root: folder holding <arm folder>/configs and <arm folder>/jobs/settings (default Peak_Approach;
#                Peak_Approach/TARGETS1000 for the target redesign)
# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Code checkout, run folder and samples; --root defaults to the run folder
REPO=${SCMP_REPO}
S=${SCMP_RUNS_ROOT}
DATASETS=${1:?Usage: bash submit_bin_new_models.sh dataset1,dataset2,... [--root DIR] [--dry-run]}
shift
ROOT=$S
EXTRA=()
# Read the options
while [ $# -gt 0 ]; do
    case "$1" in
        --root) ROOT=$2; shift 2 ;;
        --dry-run) EXTRA+=(--dry-run); shift ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done
# R environment and its library
E=${SCMP_R_ENV}
export LC_ALL=C.UTF-8 LANG=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE=""

# Bin overlay configs for both arms
"$E/bin/Rscript" "${SCMP_REPO}/run_scripts/bins_runs/make_bin_overlay_configs.R" "$DATASETS" "$ROOT"

cd "$REPO"
# New models of the combined, then the ATAC-only arm
bash submit_new_models.sh --arm combined --settings "$ROOT/scRNA_scATAC/jobs/settings/combined_submit_settings_bins.sh" \
    --datasets "$DATASETS" --models xgboost,mlp,resnet "${EXTRA[@]}"
bash submit_new_models.sh --arm atac_only --settings "$ROOT/scATAC_only/jobs/settings/atac_submit_settings_bins.sh" \
    --datasets "$DATASETS" --models xgboost,mlp,resnet "${EXTRA[@]}"
