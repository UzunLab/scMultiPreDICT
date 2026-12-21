#!/bin/bash
# Submits ATAC-only random forest TreeSHAP for the to-run targets of manuscript/04_feature_importance/04c_shap_gene_sets_atac_all_targets.R:
# one SHAP array per population (whole tissues and cell types), at most CONC tasks of each array at once.
# Job IDs are appended to submitted_jobs.tsv in the gene-list folder.
# Usage: bash submit_shap_atac_all.sh [--submit]      (dry run unless --submit)

# Stop on errors, unset variables and failed pipes
set -euo pipefail
SUBMIT=${1:-}
# SCMP_REPO must be set
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Configs, to-run gene lists, SHAP settings file and array concurrency
T=${SCMP_RUNS_ROOT}/TARGETS1000
G=${SCMP_RESULTS_ROOT}/MANUSCRIPT_FIGURES/tables/targets1000_preliminary/shap_genes_v3/atac_all
SHAPSET=scATAC_only/jobs/settings/atac_submit_settings_shap.sh
CONC=${CONC:-25}
# Run from the ATAC-only pipeline folder
cd "$SCMP_REPO/atac_only"

for list in "$G"/*_to_run.txt; do
  ctx=$(basename "$list" _to_run.txt)
  # Skip populations with nothing left to run
  n=$(grep -c . "$list" || true)
  [ "$n" -gt 0 ] || continue
  # Running or pending SHAP job of this population (no second array for the same population)
  if squeue -h -u "$USER" -o "%j" | grep -q "shap.*$ctx\$"; then echo "$ctx: SHAP job in queue, skipped"; continue; fi
  # Dry run prints the plan
  if [ "$SUBMIT" != --submit ]; then echo "[dry] $ctx: SHAP $n genes"; continue; fi
  # Submit the SHAP array and keep its job id
  j=$(bash submit_shap.sh --settings "$T/$SHAPSET" --datasets "$ctx" --gene-set HVG --backend random_forest \
        --rf-retrain-if-missing TRUE --array-concurrency "$CONC" --gene-file "$list" 2>&1 | awk '/SHAP array job:/ {print $NF}')
  printf "%s\t%s\t%s\n" "$ctx" "$n" "$j" | tee -a "$G/submitted_jobs.tsv"
done
