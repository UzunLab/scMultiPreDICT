#!/bin/bash
# Cross-sample transfer of the target redesign: test samples of dataset_preparation/13_crosssample_manifest.R (e.g. E7.5_rep1) modelled on
# their reference's targets (e.g. E7.5_rep2), then reference <-> test transfer on consensus peaks.
# Phase "configs":   configs of the three arms in Peak_Approach/TARGETS1000/<arm>/configs/, copied from the test
#                    config_from config (manifest) with the edits of main_runs/02_redesign_configs.sh, the reference context's target
#                    list as HVG_GENE_FILE, and the SCMP_REPO / SCMP_HVG_GENE_FILE overrides.
# Phase "tissue":    combined step 2 of the test tissues (data split).
# Phase "celltypes": combined step 2 of the test cell types (split labels of their tissue).
# Phase "pairs":     combined/submit_cross_dataset_peak_consensus.sh for every reference:test pair (linear models + RF,
#                    refit mode, HVG targets), both directions.
# Pipeline phases run from the paper_pipeline folder (SCMP_REPO).
# Phase "reverse":   after "pairs": reverse transfer and RNA-only baselines on the same consensus features.
# Usage: SCMP_REPO=<paper_pipeline folder> [ONLY=<regex of contexts>] bash setup.sh configs|tissue|celltypes|pairs|reverse [--dry-run]

# Stop on errors, unset variables and failed pipes; SCMP_REPO must be set
set -euo pipefail
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Run and results folders, cross-sample manifest, code checkout and combined settings
PEAK=${SCMP_RUNS_ROOT}
RESULTS=${SCMP_RESULTS_ROOT}
NEW_RESULTS=$RESULTS/TARGETS1000_2026-10-22
PROCESSED=$NEW_RESULTS/scRNA_scATAC/data/processed
MANIFEST=$RESULTS/DATASET_PREP_2026-11-04/crosssample_manifest.tsv
MAIN_REPO=${SCMP_REPO}
SETTINGS=$PEAK/TARGETS1000/scRNA_scATAC/jobs/settings/combined_submit_settings.sh
# Phase and --dry-run
PHASE="${1:?Give the phase: configs, tissue, celltypes or pairs}"
EXTRA=()
[ "${2:-}" = "--dry-run" ] && EXTRA+=(--dry-run)

# Test contexts (manifest order, those matching ONLY when set), their reference, whole tissue and config source
ONLY="${ONLY:-.}"
CONTEXTS=$(awk -F'\t' 'NR > 1 {print $1}' "$MANIFEST" | grep -E "$ONLY")
column_of() { awk -F'\t' -v c="$1" -v k="$2" 'NR == 1 {for (i = 1; i <= NF; i++) col[$i] = i} NR > 1 && $1 == c {print $col[k]}' "$MANIFEST"; }
reference_of() { column_of "$1" reference; }
tissue_of() { column_of "$1" tissue; }
TISSUES=$(for c in $CONTEXTS; do if [ "$(tissue_of "$c")" = "$c" ]; then echo "$c"; fi; done)
CELL_TYPES=$(for c in $CONTEXTS; do if [ "$(tissue_of "$c")" != "$c" ]; then echo "$c"; fi; done)

# Replace one setting with sed and stop if the pattern is not in the file
set_value() {
  local file=$1 pattern=$2 replacement=$3
  grep -qE "$pattern" "$file" || { echo "Setting not found in $file: $pattern"; exit 1; }
  sed -i -E "s#${pattern}#${replacement}#" "$file"
}
# Target list of a reference context: union file for a whole tissue, its own 1,000 HVGs for a cell type
target_file() {
  local ref=$1
  if [ -f "$PROCESSED/target_genes/$ref/target_genes_union_celltypes.txt" ]; then echo "$PROCESSED/target_genes/$ref/target_genes_union_celltypes.txt"
  else echo "$PROCESSED/target_genes/$ref/target_genes_hvg_1000.txt"; fi
}

case "$PHASE" in
  configs)
    # Configs of each test context and arm
    for CONTEXT in $CONTEXTS; do
      # Whole tissue, reference and its target list; stop if the list is missing
      TISSUE=$(tissue_of "$CONTEXT"); REF=$(reference_of "$CONTEXT"); TARGETS=$(target_file "$REF")
      [ -f "$TARGETS" ] || { echo "Reference target list not found: $TARGETS"; exit 1; }
      for ARM in scRNA_scATAC scRNA_only scATAC_only; do
        # Source config of this arm and the new config path
        SRC=$PEAK/$ARM/configs/$(column_of "$CONTEXT" config_from)/config.R
        DST=$PEAK/TARGETS1000/$ARM/configs/$CONTEXT/config.R
        mkdir -p "$(dirname "$DST")"
        # Results paths of all three arms moved under TARGETS1000_2026-10-22
        sed -E "s#${RESULTS}/(scRNA_scATAC|scRNA_only|scATAC_only)/#${NEW_RESULTS}/\1/#g" "$SRC" > "$DST"
        # Sample name, 1,000 targets, no saved models, 25 kb HVG window (combined), at least 1 peak per gene (ATAC arms), 32 cores and 32 genes per batch
        set_value "$DST" '^SAMPLE_NAME <- "[^"]*"' "SAMPLE_NAME <- \"$CONTEXT\""
        set_value "$DST" '^N_HVG_GENES <- [0-9]+' 'N_HVG_GENES <- 1000'
        set_value "$DST" '"SCMP_SAVE_TRAINED_MODELS", "TRUE"' '"SCMP_SAVE_TRAINED_MODELS", "FALSE"'
        if [ "$ARM" = scRNA_scATAC ]; then set_value "$DST" '^HVG_WINDOW_KB( *)<- [0-9]+' 'HVG_WINDOW_KB\1<- 25'; fi
        if [ "$ARM" != scRNA_only ]; then set_value "$DST" '^MIN_PEAKS_PER_GENE <- [0-9]+' 'MIN_PEAKS_PER_GENE <- 1'; fi
        set_value "$DST" '^N_CORES <- [0-9]+' 'N_CORES <- 32'
        set_value "$DST" '^MAX_CORES_TRAINING <- [0-9]+' 'MAX_CORES_TRAINING <- 32'
        if grep -qE '^GENES_PER_BATCH <- ' "$DST"; then set_value "$DST" '^GENES_PER_BATCH <- [0-9]+' 'GENES_PER_BATCH <- 32'
        else sed -i '/^MAX_CORES_TRAINING <- /a GENES_PER_BATCH <- 32          # Genes per parallel batch' "$DST"; fi
        # Targets of the reference context (no target selection on the test sample)
        set_value "$DST" '^HVG_GENE_FILE <- "[^"]*"' "HVG_GENE_FILE <- \"$TARGETS\""
        if [ "$ARM" = scATAC_only ]; then sed -i '/^HVG_GENE_FILE <- /a ATAC_FEATURES_N_HVG_GENES <- 100000  # No cap on the target list' "$DST"; fi
        # Cell type (combined arm, which makes the splits): split labels of its whole tissue
        if [ "$CONTEXT" != "$TISSUE" ] && [ "$ARM" = scRNA_scATAC ]; then
          sed -i "/^HVG_GENE_FILE <- /a SPLIT_FROM_FILE <- \"$PROCESSED/splits/$TISSUE/cell_data_splits.csv\"  # Split labels from the whole-tissue split" "$DST"
        fi
        # Overrides of the other redesign configs
        sed -i -E 's#^HVG_GENE_FILE <- "([^"]*)"#HVG_GENE_FILE <- Sys.getenv("SCMP_HVG_GENE_FILE", "\1")  \# SCMP_HVG_GENE_FILE: target list of a sensitivity run#' "$DST"
        sed -i -E "s#^REPO_DIR <- \"$MAIN_REPO\"#REPO_DIR <- Sys.getenv(\"SCMP_REPO\", \"$MAIN_REPO\")  \# SCMP_REPO selects another checkout (e.g. the paper_pipeline folder)#" "$DST"
        echo "wrote $ARM/$CONTEXT (targets of $REF)"
      done
    done ;;
  tissue|celltypes)
    # Samples of the phase, comma-separated; then step 2 (data split)
    LIST=$(echo $TISSUES | tr ' ' ',')
    [ "$PHASE" = celltypes ] && LIST=$(echo $CELL_TYPES | tr ' ' ',')
    cd "$SCMP_REPO"
    bash combined/submit_datasets.sh --settings "$SETTINGS" --datasets "$LIST" --start-step 2 --stop-step 2 "${EXTRA[@]}" ;;
  pairs)
    cd "$SCMP_REPO"
    # Split object of a sample
    split_rds() { echo "$PROCESSED/splits/$1/$1_seurat_obj_with_splits.rds"; }
    # Consensus peaks, features and cross-sample models of each reference:test pair
    for TEST in $CONTEXTS; do
      REF=$(reference_of "$TEST")
      echo "===== $REF <-> $TEST"
      bash combined/submit_cross_dataset_peak_consensus.sh --settings "$SETTINGS" --gene-set HVG --models linear \
        --model-mode refit --pairs "$REF:$TEST" --seurat-a "$(split_rds "$REF")" --seurat-b "$(split_rds "$TEST")" \
        --config-a "$PEAK/TARGETS1000/scRNA_scATAC/configs/$REF/config.R" --config-b "$PEAK/TARGETS1000/scRNA_scATAC/configs/$TEST/config.R" \
        --consensus-dir "$PROCESSED/consensus_peaks/${REF}_vs_${TEST}" "${EXTRA[@]}"
    done ;;
  reverse)
    # After "pairs": test -> reference transfer and RNA-only baselines of both directions, on the pairs' consensus features
    cd "$SCMP_REPO"
    # Forward and backward pair lists
    FORWARD=""; BACKWARD=""
    for TEST in $CONTEXTS; do REF=$(reference_of "$TEST"); FORWARD="$FORWARD,$REF:$TEST"; BACKWARD="$BACKWARD,$TEST:$REF"; done
    COMMON=(--settings "$SETTINGS" --gene-set HVG --models linear --model-mode refit --feature-arm peak_consensus --run-label peak_consensus)
    bash combined/submit_cross_datasets.sh "${COMMON[@]}" --pairs "${BACKWARD#,}" "${EXTRA[@]}"
    bash combined/submit_cross_datasets.sh "${COMMON[@]}" --pairs "${FORWARD#,}${BACKWARD}" --predictors rna "${EXTRA[@]}" ;;
  *) echo "Unknown phase: $PHASE (use configs, tissue, celltypes, pairs or reverse)"; exit 1 ;;
esac
