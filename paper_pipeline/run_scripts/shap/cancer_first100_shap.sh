#!/bin/bash
# Random forest SHAP for the first 100 cancer targets per sample (results in RESULTS/<arm>), whose feature
# files were deleted to free space. Rebuilds the features with the original configs (same metacells and code, so the
# features the models were trained on), then runs SHAP per gene (saved random forest; retrained with the same seed when
# not saved, as in the cancer-rest SHAP). One arm at a time: about 120 GB of features per arm, deleted after its SHAP.
# Phases:
#   features <arm>          feature extraction per sample (RNA only: step 2; RNA + ATAC: step 4); a waiter job per sample
#                           then runs "shap <arm> <sample>"
#   shap <arm> [sample]     SHAP array over the sample's modelled genes (genes with a random forest result folder)
# arm: rna | combined
# Outputs: RESULTS/<arm>/data/processed/features_extracted/<sample>/... (temporary), RESULTS/<arm>/results/shap_analysis/
#          <sample>/... (read by manuscript/04_feature_importance/02_shap_collect.R); logs and generated settings in logs/cancer_first100/<arm>/
# Usage: bash cancer_first100_shap.sh features rna

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Phase and arm; code, runs and results folders, and this script
PHASE=$1; ARM=$2
REPO=${SCMP_REPO}
PA=${SCMP_RUNS_ROOT}
RES=${SCMP_RESULTS_ROOT}
SELF=${SCMP_REPO}/run_scripts/shap/cancer_first100_shap.sh
# Lung cancer samples
SAMPLES="Squamous_Carcinoma_CA5 Squamous_Carcinoma_CA8 Squamous_Carcinoma_HC1 Squamous_Carcinoma_HC2 LUAD_T255 LUAD_T264"

# Arm folder, pipeline, feature step and random forest result folder (below the sample)
case $ARM in
  rna)      A=scRNA_only;   PIPE=$REPO/rna_only; STEP=2; RF=pca/k20/all_expr_det10pct/rf100_seed123/Cancer_targets ;;
  combined) A=scRNA_scATAC; PIPE=$REPO/combined; STEP=4; RF=pca_lsi/k20/w250kb_all_expr_det10pct/rf100_seed123/peak_approach/Cancer_targets ;;
  *) echo "arm must be rna or combined"; exit 1 ;;
esac
# Log folder of this arm
LOG=$RES/MANUSCRIPT_FIGURES/logs/cancer_first100/$ARM
mkdir -p "$LOG"

# Settings: the cancer-rest settings with the original configs and this log folder
for kind in settings settings_shap; do
  printf 'source %s\nCONFIGS_DIR=%s\nLOG_BASE_DIR=%s\n' "$PA/CANCER_REST_TARGETS/$A/settings/$kind.sh" "$PA/$A/configs" "$LOG" > "$LOG/$kind.sh"
done

if [ "$PHASE" = features ]; then
  # Settings; CPU, memory and time of the feature step
  source "$LOG/settings.sh"
  c=STEP_${STEP}_CPUS; m=STEP_${STEP}_MEM; t=STEP_${STEP}_TIME
  # Each sample: feature job, then a waiter job that submits its SHAP
  for s in $SAMPLES; do
    # Stop if the sample's features already exist (never overwrite)
    out=$(ls -d "$RES/$A/data/processed/features_extracted/$s" 2>/dev/null || true)
    [ -n "$out" ] && { echo "Features exist for $s, skipped: $out"; continue; }
    # Feature extraction job
    j=$(sbatch --parsable --job-name="feature_extract_first100_$s" -p "$PARTITION" -N 1 --ntasks-per-node=1 -c "${!c}" \
          --mem="${!m}" --time="${!t}" --output="$LOG/feature_extract_${s}_%j.log" --error="$LOG/feature_extract_${s}_%j.err" \
          --export="ALL,CONFIG_PATH=$PA/$A/configs/$s/config.R,STEP_NUM=$STEP,PIPELINE_DIR=$PIPE,CONDA_ENV_NAME=$CONDA_ENV_R" \
          "$PIPE/slurm/run_step.sbatch")
    # Waiter job that runs the SHAP phase after the features
    w=$(sbatch --parsable --job-name="first100_shap_submit_$s" -p "$PARTITION" -c 1 --mem=2G --time=00:30:00 \
          --dependency="afterok:$j" --output="$LOG/shap_submit_${s}_%j.log" --wrap "bash $SELF shap $ARM $s")
    echo "$s features $j, SHAP submit $w"
  done
elif [ "$PHASE" = shap ]; then
  # Each sample, or the one given
  for s in ${3:-$SAMPLES}; do
    # Genes: the sample's random forest result folders
    find "$RES/$A/results/models/LINEAR_AND_TREE_BASED/$s/$RF" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort > "$LOG/genes_$s.txt"
    echo "$s: $(wc -l < "$LOG/genes_$s.txt") genes"
    # Memory per task by feature size (as in the cancer-rest SHAP): CA5 160G, HC1 96G, others 64G
    case $s in Squamous_Carcinoma_CA5) MEM=160G ;; Squamous_Carcinoma_HC1) MEM=96G ;; *) MEM=64G ;; esac
    # SHAP array on the saved random forests; retrained when missing
    SHAP_MEM=$MEM bash "$PIPE/submit_shap.sh" --settings "$LOG/settings_shap.sh" --config "$PA/$A/configs/$s/config.R" --gene-set Cancer_targets \
      --backend random_forest --gene-file "$LOG/genes_$s.txt" --rf-retrain-if-missing TRUE --array-concurrency 20
  done
fi
