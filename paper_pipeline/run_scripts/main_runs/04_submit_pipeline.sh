#!/bin/bash
# Submits the manifest datasets through the three arms at default parameters (HVG targets, models saved).
# Phase "splits": combined step 2 (data split and target genes), which the other two arms read.
# Phase "models": combined steps 3-5, RNA-only and ATAC-only steps 1-3, plus XGBoost, MLP and ResNet.
# Usage: bash 04_submit_pipeline.sh splits|models [--dry-run]
#        MANIFEST=/path/to/bmmc_manifest.tsv bash 04_submit_pipeline.sh splits   (another manifest)

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Code checkout, run folder, manifest, phase and --dry-run
REPO=${SCMP_REPO}
S=${SCMP_RUNS_ROOT}
MANIFEST="${MANIFEST:-${SCMP_RESULTS_ROOT}/DATASET_PREP_2026-10-19/dataset_manifest.tsv}"
PHASE="${1:?Give the phase: splits or models}"
EXTRA=()
[ "${2:-}" = "--dry-run" ] && EXTRA+=(--dry-run)
# Comma-separated dataset names from the manifest
DATASETS=$(tail -n +2 "$MANIFEST" | cut -f1 | paste -sd,)
cd "$REPO"

case "$PHASE" in
    splits)
        # Combined step 2 only
        bash combined/submit_datasets.sh --settings "$S/scRNA_scATAC/jobs/settings/combined_submit_settings.sh" \
            --datasets "$DATASETS" --start-step 2 --stop-step 2 "${EXTRA[@]}"
        ;;
    models)
        # arm, settings file, first step, last step
        while read -r ARM SETTINGS START STOP; do
            echo "===== $ARM"
            bash "$ARM/submit_datasets.sh" --settings "$S/$SETTINGS" --datasets "$DATASETS" \
                --start-step "$START" --stop-step "$STOP" --new-models xgboost,mlp,resnet "${EXTRA[@]}"
        done <<'ARMS'
combined scRNA_scATAC/jobs/settings/combined_submit_settings.sh 3 5
rna_only scRNA_only/jobs/settings/rna_submit_settings.sh 1 3
atac_only scATAC_only/jobs/settings/atac_submit_settings.sh 1 3
ARMS
        ;;
    *) echo "Unknown phase: $PHASE (use splits or models)"; exit 1 ;;
esac
