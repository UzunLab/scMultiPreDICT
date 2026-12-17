#!/bin/bash
# Submission settings of the target redesign for the three arms, written to Peak_Approach/TARGETS1000/<arm>/jobs/settings/.
# Each file is a copy of the arm's current settings with: the TARGETS1000 configs, logs under TARGETS1000_2026-10-22/<arm>/,
# MLP and ResNet weights not saved, 32 CPUs for the linear/RF step, and longer time limits for 1,000+ targets per context.
# Usage: bash 03_redesign_settings.sh

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Run and results folders, and the MLP options without saving weights
PEAK=${SCMP_RUNS_ROOT}
NEW_RESULTS=${SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22
MLP_ARGS_NO_SAVE="--hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123 --no-save-model"

# Replace one setting with sed and stop if the pattern is not in the file
set_value() {
  local file=$1 pattern=$2 replacement=$3
  grep -qE "$pattern" "$file" || { echo "Setting not found in $file: $pattern"; exit 1; }
  sed -i -E "s#${pattern}#${replacement}#" "$file"
}

# arm folder, settings file, feature-extraction step, linear/RF step
while read -r ARM FILE FEATURE_STEP MODEL_STEP; do
  # Copy the arm's settings
  SRC=$PEAK/$ARM/jobs/settings/$FILE
  DST=$PEAK/TARGETS1000/$ARM/jobs/settings/$FILE
  mkdir -p "$(dirname "$DST")"
  cp "$SRC" "$DST"
  # Own configs and log folder
  set_value "$DST" '^CONFIGS_DIR="[^"]*"' "CONFIGS_DIR=\"$PEAK/TARGETS1000/$ARM/configs\""
  set_value "$DST" '^LOG_BASE_DIR="[^"]*"' "LOG_BASE_DIR=\"$NEW_RESULTS/$ARM/logs\""
  # ResNet weights not saved unless RESNET_ARGS is set in the shell
  set_value "$DST" '^RESNET_ARGS="\$\{RESNET_ARGS:-\}"' 'RESNET_ARGS="${RESNET_ARGS:---no-save-model}"'
  set_value "$DST" '^RESNET_TIME="[^"]*"' 'RESNET_TIME="24:00:00"'
  # Time limits of the feature and linear/RF steps, and 32 CPUs for the latter
  set_value "$DST" "^STEP_${FEATURE_STEP}_TIME=\"[^\"]*\"" "STEP_${FEATURE_STEP}_TIME=\"2-00:00:00\""
  set_value "$DST" "^STEP_${MODEL_STEP}_TIME=\"[^\"]*\"" "STEP_${MODEL_STEP}_TIME=\"4-00:00:00\""
  set_value "$DST" "^STEP_${MODEL_STEP}_CPUS=[0-9]+" "STEP_${MODEL_STEP}_CPUS=32"
  # MLP weights not saved; XGBoost and PyTorch export time limits
  cat >> "$DST" <<EOF

# Target redesign: MLP weights not saved, longer XGBoost and PyTorch export limits
MLP_ARGS="$MLP_ARGS_NO_SAVE"
XGB_TIME="2-00:00:00"
PYTORCH_EXPORT_TIME="1-00:00:00"
EOF
  echo "wrote $DST"
done <<'ARMS'
scRNA_scATAC combined_submit_settings.sh 4 5
scRNA_only rna_submit_settings.sh 2 3
scATAC_only atac_submit_settings.sh 2 3
ARMS
