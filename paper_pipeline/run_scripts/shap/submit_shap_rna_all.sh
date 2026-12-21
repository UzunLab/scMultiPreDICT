#!/bin/bash
# Submits RNA-only random forest TreeSHAP for the to-run targets of manuscript/04_feature_importance/04b_shap_gene_sets_all_targets.R.
#   cells               one SHAP array per cell type (to-run list)
#   tissue <ctx> <i>    one whole-tissue chunk: feature extraction of the chunk's genes into
#                       data/processed_shap_subset_v3/<ctx>_chunk<i>, then the SHAP array once it is written
#                       (one chunk at a time; its subset folder is deleted, with audit logging, after its SHAP completes)
# Memory per SHAP task follows the population's feature file size. Array concurrency: CONC.
# Usage: bash submit_shap_rna_all.sh cells [--submit]
#        bash submit_shap_rna_all.sh tissue <context> <chunk> [--submit]      (dry run unless --submit)

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Mode; context, chunk and --submit for whole-tissue chunks
MODE=${1:?cells or tissue}
if [ "$MODE" = tissue ]; then CTX=${2:?context}; CHUNK=${3:?chunk}; SUBMIT=${4:-}; else SUBMIT=${2:-}; fi
# SCMP_REPO must be set
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Configs, results, to-run gene lists, logs, settings files, feature parameters and array concurrency
T=${SCMP_RUNS_ROOT}/TARGETS1000
R=${SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22
G=${SCMP_RESULTS_ROOT}/MANUSCRIPT_FIGURES/tables/targets1000_preliminary/shap_genes_v3/rna_all
LOG=${SCMP_RESULTS_ROOT}/MANUSCRIPT_FIGURES/logs/shap_v3
SHAPSET=scRNA_only/jobs/settings/rna_submit_settings_shap.sh
FEATSET=scRNA_only/jobs/settings/rna_submit_settings.sh
PARAMS=pca/k20/hvg1000
CONC=${CONC:-4}
# Log folder; run from the paper_pipeline folder
mkdir -p "$LOG"
cd "$SCMP_REPO"

# Memory of a SHAP task from the feature file size (GB)
mem_for() {
  local s=$1
  if [ "$s" -le 10 ]; then echo 32G; elif [ "$s" -le 25 ]; then echo 64G; elif [ "$s" -le 35 ]; then echo 96G; else echo 128G; fi
}

if [ "$MODE" = cells ]; then
  # Each cell-type to-run list
  for list in "$G"/*_to_run.txt; do
    ctx=$(basename "$list" _to_run.txt)
    # Skip contexts split into chunks (whole tissues) and empty lists
    [ -e "$G/${ctx}_to_run_chunk1.txt" ] && continue
    n=$(grep -c . "$list" || true)
    [ "$n" -gt 0 ] || continue
    # Running or pending SHAP job of this context (no second array for the same context)
    if squeue -h -u "$USER" -o "%j" | grep -q "shap.*$ctx\$"; then echo "$ctx: SHAP job in queue, skipped"; continue; fi
    # Feature file of the context; SHAP memory from its size
    f=$R/scRNA_only/data/processed/features_extracted/$ctx/$PARAMS/HVG/gene_specific_features.rds
    m=$(mem_for "$(du -s --apparent-size -BG "$f" | cut -f1 | tr -d G)")
    # Dry run prints the plan
    if [ "$SUBMIT" != --submit ]; then echo "[dry] $ctx: SHAP $n genes ($m)"; continue; fi
    # Submit the SHAP array and keep its job id
    j=$(SHAP_MEM=$m bash rna_only/submit_shap.sh --settings "$T/$SHAPSET" --datasets "$ctx" --gene-set HVG --gene-file "$list" \
          --backend random_forest --rf-retrain-if-missing TRUE --array-concurrency $CONC 2>&1 | grep -oE '[0-9]{7}' | tail -1 || true)
    echo "$ctx: $n genes ($m), SHAP $j"
  done
else
  # To-run list of this chunk; stop if missing
  list=$G/${CTX}_to_run_chunk${CHUNK}.txt
  [ -s "$list" ] || { echo "no list $list"; exit 1; }
  n=$(grep -c . "$list")
  # Subset feature folder of this chunk; stop if it exists
  sub=$R/scRNA_only/data/processed_shap_subset_v3/${CTX}_chunk${CHUNK}
  [ -e "$sub" ] && { echo "$sub exists"; exit 1; }
  # RNA-only subsets of ~500 genes are 20-40 GB; SHAP tasks need ~1.6-1.8x the file
  tm=128G
  # Dry run prints the plan
  if [ "$SUBMIT" != --submit ]; then echo "[dry] $CTX chunk $CHUNK: extract $n genes -> $sub, then SHAP ($tm)"; exit 0; fi
  # Feature extraction of the chunk's genes into the subset folder
  j=$(SCMP_FEATURES_BASE_DIR=$sub SCMP_HVG_GENE_FILE=$list bash rna_only/submit_datasets.sh --settings "$T/$FEATSET" \
        --datasets "$CTX" --start-step 2 --stop-step 2 2>&1 | grep -oE '[0-9]{7}' | tail -1 || true)
  [ -n "$j" ] || { echo "$CTX chunk $CHUNK: feature extraction NOT submitted"; exit 1; }
  # Waiter job that submits the SHAP array after the extraction
  w=$(sbatch --parsable -p compute -c 1 --mem=2G --time=00:30:00 --dependency=afterok:$j --job-name=submit_shap_v3_${CTX}_chunk$CHUNK \
        -o "$LOG/submit_${CTX}_chunk${CHUNK}_%j.log" --wrap "export SCMP_REPO=$SCMP_REPO; cd $SCMP_REPO; SCMP_FEATURES_BASE_DIR=$sub SHAP_MEM=$tm \
        bash rna_only/submit_shap.sh --settings $T/$SHAPSET --datasets $CTX --gene-set HVG --gene-file $list \
        --backend random_forest --rf-retrain-if-missing TRUE --array-concurrency $CONC")
  echo "$CTX chunk $CHUNK: $n genes, extraction $j, SHAP submitter $w"
fi
