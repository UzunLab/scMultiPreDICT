#!/bin/bash
# Embryo time course of the target redesign (E8.0, E8.5 and E8.75 replicate 1; contexts of dataset_preparation/11_timecourse_manifest.R),
# set up as the main redesign contexts (main_runs/02_redesign_configs.sh, main_runs/05_union_targets.R, main_runs/04_submit_pipeline.sh).
# Phase "configs":   configs of the three arms in Peak_Approach/TARGETS1000/<arm>/configs/, copied from each sample's
#                    current config with the edits of main_runs/02_redesign_configs.sh and the SCMP_REPO / SCMP_HVG_GENE_FILE
#                    overrides of the other redesign configs.
# Phase "tissue":    combined step 2 of the whole tissues (data split).
# Phase "celltypes": combined step 2 of the cell types (tissue split labels, 1,000 own target genes each).
# Phase "union":     whole-tissue targets = union of its cell types' targets.
# Phase "models":    combined steps 3-5, RNA-only and ATAC-only steps 1-3, plus XGBoost, MLP and ResNet.
# Pipeline phases run from the paper_pipeline folder (SCMP_REPO).
# Usage: SCMP_REPO=<paper_pipeline folder> bash timecourse_setup.sh configs|tissue|celltypes|union|models [--dry-run]

# Stop on errors, unset variables and failed pipes; SCMP_REPO must be set
set -euo pipefail
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Run and results folders, manifest, code checkout, phase and --dry-run
PEAK=${SCMP_RUNS_ROOT}
RESULTS=${SCMP_RESULTS_ROOT}
NEW_RESULTS=$RESULTS/TARGETS1000_2026-10-22
MANIFEST=$RESULTS/DATASET_PREP_2026-11-03/timecourse_manifest.tsv
MAIN_REPO=${SCMP_REPO}
PHASE="${1:?Give the phase: configs, tissue, celltypes, union or models}"
EXTRA=()
[ "${2:-}" = "--dry-run" ] && EXTRA+=(--dry-run)

# Whole tissues (manifest rows with a gene_filter_celltypes list) and the cell types of each
TISSUES=$(awk -F'\t' 'NR > 1 && $10 != "" {print $1}' "$MANIFEST")
cell_types_of() { awk -F'\t' -v t="$1" 'NR > 1 && $10 == "" && index($1, t "_") == 1 {print $1}' "$MANIFEST"; }
ALL_CELL_TYPES=$(for t in $TISSUES; do cell_types_of "$t"; done)

# Replace one setting with sed and stop if the pattern is not in the file
set_value() {
  local file=$1 pattern=$2 replacement=$3
  grep -qE "$pattern" "$file" || { echo "Setting not found in $file: $pattern"; exit 1; }
  sed -i -E "s#${pattern}#${replacement}#" "$file"
}

case "$PHASE" in
  configs)
    # Config of each tissue and cell type in each arm, copied from the tissue's current config
    for TISSUE in $TISSUES; do
      for CONTEXT in $TISSUE $(cell_types_of "$TISSUE"); do
        for ARM in scRNA_scATAC scRNA_only scATAC_only; do
          SRC=$PEAK/$ARM/configs/$TISSUE/config.R
          DST=$PEAK/TARGETS1000/$ARM/configs/$CONTEXT/config.R
          mkdir -p "$(dirname "$DST")"
          # Results paths of all three arms moved under TARGETS1000_2026-10-22
          sed -E "s#${RESULTS}/(scRNA_scATAC|scRNA_only|scATAC_only)/#${NEW_RESULTS}/\1/#g" "$SRC" > "$DST"
          # Sample name, 1,000 targets and no saved models
          set_value "$DST" '^SAMPLE_NAME <- "[^"]*"' "SAMPLE_NAME <- \"$CONTEXT\""
          set_value "$DST" '^N_HVG_GENES <- [0-9]+' 'N_HVG_GENES <- 1000'
          set_value "$DST" '"SCMP_SAVE_TRAINED_MODELS", "TRUE"' '"SCMP_SAVE_TRAINED_MODELS", "FALSE"'
          # Target peak rule (combined arm) and minimum peaks per gene (combined and ATAC-only arms)
          if [ "$ARM" = scRNA_scATAC ]; then set_value "$DST" '^HVG_WINDOW_KB( *)<- [0-9]+' 'HVG_WINDOW_KB\1<- 25'; fi
          if [ "$ARM" != scRNA_only ]; then set_value "$DST" '^MIN_PEAKS_PER_GENE <- [0-9]+' 'MIN_PEAKS_PER_GENE <- 1'; fi
          # 32 genes trained in parallel per batch in the linear/RF and XGBoost steps (capped by the job's CPUs)
          set_value "$DST" '^N_CORES <- [0-9]+' 'N_CORES <- 32'
          set_value "$DST" '^MAX_CORES_TRAINING <- [0-9]+' 'MAX_CORES_TRAINING <- 32'
          if grep -qE '^GENES_PER_BATCH <- ' "$DST"; then set_value "$DST" '^GENES_PER_BATCH <- [0-9]+' 'GENES_PER_BATCH <- 32'
          else sed -i '/^MAX_CORES_TRAINING <- /a GENES_PER_BATCH <- 32          # Genes per parallel batch' "$DST"; fi
          # Whole tissue: union of its cell types' target genes
          if [ "$CONTEXT" = "$TISSUE" ]; then
            set_value "$DST" '^HVG_GENE_FILE <- ""' "HVG_GENE_FILE <- \"$NEW_RESULTS/scRNA_scATAC/data/processed/target_genes/$TISSUE/target_genes_union_celltypes.txt\""
            # ATAC-only feature step: no cap on the target list (it otherwise keeps the first N_HVG_GENES)
            if [ "$ARM" = scATAC_only ]; then sed -i '/^HVG_GENE_FILE <- /a ATAC_FEATURES_N_HVG_GENES <- 100000  # No cap on the target list' "$DST"; fi
          fi
          # Cell type (combined arm, which makes the splits): split labels of its whole tissue
          if [ "$CONTEXT" != "$TISSUE" ] && [ "$ARM" = scRNA_scATAC ]; then
            grep -qE '^HVG_GENE_FILE <- ""' "$DST" || { echo "Setting not found in $DST: HVG_GENE_FILE"; exit 1; }
            sed -i "/^HVG_GENE_FILE <- \"\"/a SPLIT_FROM_FILE <- \"$NEW_RESULTS/scRNA_scATAC/data/processed/splits/$TISSUE/cell_data_splits.csv\"  # Split labels from the whole-tissue split" "$DST"
          fi
          # Overrides of the other redesign configs: target list of a sensitivity run, checkout of the pipeline
          sed -i -E 's#^HVG_GENE_FILE <- "([^"]*)"#HVG_GENE_FILE <- Sys.getenv("SCMP_HVG_GENE_FILE", "\1")  \# SCMP_HVG_GENE_FILE: target list of a sensitivity run#' "$DST"
          sed -i -E "s#^REPO_DIR <- \"$MAIN_REPO\"#REPO_DIR <- Sys.getenv(\"SCMP_REPO\", \"$MAIN_REPO\")  \# SCMP_REPO selects another checkout (e.g. the paper_pipeline folder)#" "$DST"
          echo "wrote $ARM/$CONTEXT"
        done
      done
    done ;;
  tissue|celltypes)
    # Whole tissues, or the cell types comma-separated; then step 2 (data split)
    CONTEXTS=$(echo $TISSUES | tr ' ' ',')
    [ "$PHASE" = celltypes ] && CONTEXTS=$(echo $ALL_CELL_TYPES | tr ' ' ',')
    cd "$SCMP_REPO"
    bash combined/submit_datasets.sh --settings "$PEAK/TARGETS1000/scRNA_scATAC/jobs/settings/combined_submit_settings.sh" \
      --datasets "$CONTEXTS" --start-step 2 --stop-step 2 "${EXTRA[@]}" ;;
  union)
    # R environment; union targets of each whole tissue
    E=${SCMP_R_ENV}
    for TISSUE in $TISSUES; do
      LC_ALL=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE="" "$E/bin/Rscript" -e '
        a <- commandArgs(TRUE); dir <- a[1]; tissue <- a[2]; cts <- a[-(1:2)]
        # Union of the cell types target genes, written as the tissue HVG_GENE_FILE
        targets <- setNames(lapply(file.path(dir, cts, "target_genes_hvg_1000.txt"), readLines), cts)
        union_genes <- sort(unique(unlist(targets)))
        dir.create(file.path(dir, tissue), recursive = TRUE, showWarnings = FALSE)
        writeLines(union_genes, file.path(dir, tissue, "target_genes_union_celltypes.txt"))
        cat(sprintf("%s: %d union targets from %d cell types\n", tissue, length(union_genes), length(cts)))' \
        "$NEW_RESULTS/scRNA_scATAC/data/processed/target_genes" "$TISSUE" $(cell_types_of "$TISSUE")
    done ;;
  models)
    # All contexts, comma-separated
    DATASETS=$(echo $TISSUES $ALL_CELL_TYPES | tr ' ' ',')
    cd "$SCMP_REPO"
    # arm, settings file, first step, last step
    while read -r ARM SETTINGS START STOP; do
      echo "===== $ARM"
      bash "$ARM/submit_datasets.sh" --settings "$PEAK/TARGETS1000/$SETTINGS" --datasets "$DATASETS" \
        --start-step "$START" --stop-step "$STOP" --new-models xgboost,mlp,resnet "${EXTRA[@]}"
    done <<'ARMS'
combined scRNA_scATAC/jobs/settings/combined_submit_settings.sh 3 5
rna_only scRNA_only/jobs/settings/rna_submit_settings.sh 1 3
atac_only scATAC_only/jobs/settings/atac_submit_settings.sh 1 3
ARMS
    ;;
  *) echo "Unknown phase: $PHASE (use configs, tissue, celltypes, union or models)"; exit 1 ;;
esac
