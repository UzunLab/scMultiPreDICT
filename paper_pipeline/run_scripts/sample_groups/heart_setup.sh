#!/bin/bash
# Human heart right ventricle (ENCODE ENCDO411EVD) as an internal benchmark tissue, set up as the main redesign contexts
# from the manifest of dataset_preparation/10_heart_source.R.
# Phase "inputs":    input objects, whole tissue first; its peaks are reused by the cell types (held until it finishes).
# Phase "configs":   configs of the three arms in Peak_Approach/TARGETS1000/<arm>/configs/, copied from the PBMC tissue
#                    config with this tissue's sample name, fragments and QC thresholds.
# Phase "tissue":    combined step 2 of the whole tissue (data split).
# Phase "celltypes": combined step 2 of the cell types (tissue split labels, 1,000 own target genes each).
# Phase "union":     whole-tissue targets = union of its cell types' targets.
# Phase "models":    combined steps 3-5, RNA-only and ATAC-only steps 1-3, plus XGBoost, MLP and ResNet.
# Phase "bins":      500 bp bin features and linear and random forest models of the combined and ATAC-only arms.
# Phase "atac_bins_rerun": ATAC-only bins again from the metacell step.
# Phase "bin_models": XGBoost, MLP and ResNet on the bin features.
# All phases run from the paper_pipeline folder (SCMP_REPO).
# Usage: SCMP_REPO=<paper_pipeline folder> bash heart_setup.sh inputs|configs|tissue|celltypes|union|models|bins|atac_bins_rerun|bin_models [--dry-run]

# Stop on errors, unset variables and failed pipes; SCMP_REPO must be set
set -euo pipefail
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Run, results and preparation folders, manifest, code checkout, base config sample and fragment file
PEAK=${SCMP_RUNS_ROOT}
RESULTS=${SCMP_RESULTS_ROOT}
NEW_RESULTS=$RESULTS/TARGETS1000_2026-10-22
PREP=$RESULTS/DATASET_PREP_2026-11-06
MANIFEST=$PREP/heart_rv_manifest.tsv
MAIN_REPO=${SCMP_REPO}
BASE=PBMC_10K_D1_All
FRAGMENTS=${SCMP_DATA_ROOT}/HUMAN_HEART_RV_ENCODE/fragments_atac_barcodes.tsv.gz
# Phase and --dry-run
PHASE="${1:?Give the phase: inputs, configs, tissue, celltypes, union, models, bins or bin_models}"
EXTRA=()
[ "${2:-}" = "--dry-run" ] && EXTRA+=(--dry-run)

# Whole tissue (first manifest row) and its cell types
TISSUE=$(awk -F'\t' 'NR == 2 {print $1}' "$MANIFEST")
CELL_TYPES=$(awk -F'\t' 'NR > 2 {print $1}' "$MANIFEST")
N_ROWS=$(awk 'END {print NR - 1}' "$MANIFEST")

# min/max features, max % mt, min/max ATAC counts, min/max RNA counts, max nucleosome signal, min TSS enrichment
QC_VALUES="500 9000 5 2000 200000 1000 40000 1.5 2"
QC_KEYS="QC_MIN_FEATURES_RNA QC_MAX_FEATURES_RNA QC_MAX_PERCENT_MT QC_MIN_COUNT_ATAC QC_MAX_COUNT_ATAC QC_MIN_COUNT_RNA
         QC_MAX_COUNT_RNA QC_MAX_NUCLEOSOME_SIGNAL QC_MIN_TSS_ENRICHMENT"

# Replace one setting with sed and stop if the pattern is not in the file
set_value() {
  local file=$1 pattern=$2 replacement=$3
  grep -qE "$pattern" "$file" || { echo "Setting not found in $file: $pattern"; exit 1; }
  sed -i -E "s#${pattern}#${replacement}#" "$file"
}

case "$PHASE" in
  inputs)
    # Input objects written under the redesign's processed folder
    OPTIONS=(--job-name=build_HUMAN_HEART_RV --output="$PREP/logs/build_heart_%A_%a.log" --error="$PREP/logs/build_heart_%A_%a.err"
             --export=ALL,MANIFEST=$MANIFEST,SCMP_PROCESSED_DIR=$NEW_RESULTS/scRNA_scATAC/data/processed)
    # Whole tissue first, then the cell types after it succeeds
    FIRST=$(sbatch --parsable --array=1 "${OPTIONS[@]}" "${SCMP_REPO}/dataset_preparation/run_build_inputs.sbatch")
    REST=$(sbatch --parsable --array=2-"$N_ROWS" --dependency=afterok:"$FIRST" "${OPTIONS[@]}" "${SCMP_REPO}/dataset_preparation/run_build_inputs.sbatch")
    echo "tissue input object: $FIRST; cell-type input objects: $REST" ;;
  configs)
    # Config of each context and arm, copied from the base tissue
    for CONTEXT in $TISSUE $CELL_TYPES; do
      for ARM in scRNA_scATAC scRNA_only scATAC_only; do
        SRC=$PEAK/TARGETS1000/$ARM/configs/$BASE/config.R
        DST=$PEAK/TARGETS1000/$ARM/configs/$CONTEXT/config.R
        mkdir -p "$(dirname "$DST")"
        cp "$SRC" "$DST"
        set_value "$DST" '^SAMPLE_NAME <- "[^"]*"' "SAMPLE_NAME <- \"$CONTEXT\""
        # Fragments of this tissue; raw count inputs unused (inputs built by 02_build_input_object.R)
        if grep -qE '^INPUT_FRAGMENTS <- ' "$DST"; then set_value "$DST" '^INPUT_FRAGMENTS <- "[^"]*"' "INPUT_FRAGMENTS <- \"$FRAGMENTS\""; fi
        sed -i -E 's#^(INPUT_(MTX|FEATURES|BARCODES)) <- "[^"]*"#\1 <- ""#' "$DST"
        # QC thresholds of this tissue
        if [ "$ARM" = scRNA_scATAC ]; then
          set -- $QC_VALUES
          for KEY in $QC_KEYS; do set_value "$DST" "^$KEY <- [0-9.]+" "$KEY <- $1"; shift; done
        fi
        # Target list and split source of the base tissue config replaced for this context
        sed -i -E "s#target_genes/$BASE/#target_genes/$TISSUE/#" "$DST"
        if [ "$CONTEXT" != "$TISSUE" ]; then
          # Cell type: its own targets; the tissue-only union list and uncapped target-list setting removed
          sed -i -E 's#^HVG_GENE_FILE <- Sys.getenv\("SCMP_HVG_GENE_FILE", "[^"]*"\)#HVG_GENE_FILE <- Sys.getenv("SCMP_HVG_GENE_FILE", "")#' "$DST"
          sed -i '/^ATAC_FEATURES_N_HVG_GENES <- /d' "$DST"
          # Combined arm, which makes the splits: split labels of the whole tissue
          if [ "$ARM" = scRNA_scATAC ]; then
            sed -i "/^HVG_GENE_FILE <- /a SPLIT_FROM_FILE <- \"$NEW_RESULTS/scRNA_scATAC/data/processed/splits/$TISSUE/cell_data_splits.csv\"  # Split labels from the whole-tissue split" "$DST"
          fi
        fi
        echo "wrote $ARM/$CONTEXT"
      done
    done ;;
  tissue|celltypes)
    # Whole tissue, or the cell types comma-separated; then step 2 (data split)
    CONTEXTS=$TISSUE
    [ "$PHASE" = celltypes ] && CONTEXTS=$(echo $CELL_TYPES | tr ' ' ',')
    cd "$SCMP_REPO"
    bash combined/submit_datasets.sh --settings "$PEAK/TARGETS1000/scRNA_scATAC/jobs/settings/combined_submit_settings.sh" \
      --datasets "$CONTEXTS" --start-step 2 --stop-step 2 "${EXTRA[@]}" ;;
  union)
    # R environment
    E=${SCMP_R_ENV}
    LC_ALL=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE="" "$E/bin/Rscript" -e '
      a <- commandArgs(TRUE); dir <- a[1]; tissue <- a[2]; cts <- a[-(1:2)]
      # Union of the cell types target genes, written as the tissue HVG_GENE_FILE
      targets <- setNames(lapply(file.path(dir, cts, "target_genes_hvg_1000.txt"), readLines), cts)
      union_genes <- sort(unique(unlist(targets)))
      dir.create(file.path(dir, tissue), recursive = TRUE, showWarnings = FALSE)
      writeLines(union_genes, file.path(dir, tissue, "target_genes_union_celltypes.txt"))
      cat(sprintf("%s: %d union targets from %d cell types\n", tissue, length(union_genes), length(cts)))' \
      "$NEW_RESULTS/scRNA_scATAC/data/processed/target_genes" "$TISSUE" $CELL_TYPES ;;
  models)
    # Cell types, comma-separated
    CONTEXTS=$(echo $CELL_TYPES | tr ' ' ',')
    cd "$SCMP_REPO"
    # Whole tissue on the memory nodes, cell types on the compute nodes
    # arm, settings file, first step, last step
    while read -r ARM SETTINGS START STOP; do
      echo "===== $ARM"
      bash "$ARM/submit_datasets.sh" --settings "$PEAK/TARGETS1000/${SETTINGS}_highmem.sh" --datasets "$TISSUE" \
        --start-step "$START" --stop-step "$STOP" --new-models xgboost,mlp,resnet "${EXTRA[@]}"
      bash "$ARM/submit_datasets.sh" --settings "$PEAK/TARGETS1000/${SETTINGS}.sh" --datasets "$CONTEXTS" \
        --start-step "$START" --stop-step "$STOP" --new-models xgboost,mlp,resnet "${EXTRA[@]}"
    done <<'ARMS'
combined scRNA_scATAC/jobs/settings/combined_submit_settings 3 5
rna_only scRNA_only/jobs/settings/rna_submit_settings 1 3
atac_only scATAC_only/jobs/settings/atac_submit_settings 1 3
ARMS
    ;;
  bins)
    CONTEXTS=$(echo $CELL_TYPES | tr ' ' ',')
    # Genome bins to linear and random forest models
    cd "$SCMP_REPO"
    # arm, settings file, first step, last step
    while read -r ARM SETTINGS START STOP; do
      echo "===== $ARM bins"
      bash "$ARM/submit_datasets_bins_dense.sh" --settings "$PEAK/TARGETS1000/${SETTINGS}_highmem.sh" --datasets "$TISSUE" \
        --start-step "$START" --stop-step "$STOP" "${EXTRA[@]}"
      bash "$ARM/submit_datasets_bins_dense.sh" --settings "$PEAK/TARGETS1000/${SETTINGS}.sh" --datasets "$CONTEXTS" \
        --start-step "$START" --stop-step "$STOP" "${EXTRA[@]}"
    done <<'ARMS'
combined scRNA_scATAC/jobs/settings/combined_submit_settings 3 6
atac_only scATAC_only/jobs/settings/atac_submit_settings 1 4
ARMS
    ;;
  atac_bins_rerun)
    # ATAC-only bins from the metacell step to linear and random forest models, reusing the finished genome bins
    CONTEXTS=$(echo $CELL_TYPES | tr ' ' ',')
    cd "$SCMP_REPO"
    bash atac_only/submit_datasets_bins_dense.sh --settings "$PEAK/TARGETS1000/scATAC_only/jobs/settings/atac_submit_settings_highmem.sh" \
      --datasets "$TISSUE" --start-step 2 --stop-step 4 "${EXTRA[@]}"
    bash atac_only/submit_datasets_bins_dense.sh --settings "$PEAK/TARGETS1000/scATAC_only/jobs/settings/atac_submit_settings.sh" \
      --datasets "$CONTEXTS" --start-step 2 --stop-step 4 "${EXTRA[@]}"
    ;;
  bin_models)
    # XGBoost, MLP and ResNet on the finished bin features; whole tissue on the memory nodes
    DATASETS=$(echo $TISSUE $CELL_TYPES | tr ' ' ',')
    CONTEXTS=$(echo $CELL_TYPES | tr ' ' ',')
    # Bin overlay configs for all contexts
    E=${SCMP_R_ENV}
    LC_ALL=C.UTF-8 LANG=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE="" \
      "$E/bin/Rscript" "${SCMP_REPO}/run_scripts/bins_runs/make_bin_overlay_configs.R" "$DATASETS" "$PEAK/TARGETS1000"
    cd "$SCMP_REPO"
    # arm, arm folder, settings file prefix
    while read -r ARM FOLDER SETTINGS; do
      bash submit_new_models.sh --arm "$ARM" --settings "$PEAK/TARGETS1000/$FOLDER/jobs/settings/${SETTINGS}_bins_highmem.sh" \
        --datasets "$TISSUE" --models xgboost,mlp,resnet "${EXTRA[@]}"
      bash submit_new_models.sh --arm "$ARM" --settings "$PEAK/TARGETS1000/$FOLDER/jobs/settings/${SETTINGS}_bins.sh" \
        --datasets "$CONTEXTS" --models xgboost,mlp,resnet "${EXTRA[@]}"
    done <<'ARMS'
combined scRNA_scATAC combined_submit_settings
atac_only scATAC_only atac_submit_settings
ARMS
    ;;
  *) echo "Unknown phase: $PHASE (use inputs, configs, tissue, celltypes, union, models, bins or bin_models)"; exit 1 ;;
esac
