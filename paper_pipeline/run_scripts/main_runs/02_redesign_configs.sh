#!/bin/bash
# Configs of the target redesign for the three arms, one per context, written to Peak_Approach/TARGETS1000/<arm>/configs/.
# Each config is a copy of its tissue's current config with: outputs under TARGETS1000_2026-10-22/<arm>/, its SAMPLE_NAME,
# 1,000 target genes, target peak rule >= 1 peak within +/- 25 kb, fitted models not saved by default, 32 genes trained
# in parallel, and for whole
# tissues the union of its cell types' target genes as HVG_GENE_FILE.
# Usage: bash 02_redesign_configs.sh [--dry-run]

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Run and results folders, and --dry-run
PEAK=${SCMP_RUNS_ROOT}
RESULTS=${SCMP_RESULTS_ROOT}
NEW_RESULTS=$RESULTS/TARGETS1000_2026-10-22
DRY_RUN=false
[ "${1:-}" = "--dry-run" ] && DRY_RUN=true

# Whole tissue, its current config, and its cell types
declare -A TISSUE_CONFIG=( [E7.5_rep2]=E7.5_rep2 [PBMC_10K_D1_All]=PBMC_10K_D1_All [MOUSE_BRAIN_All]=MOUSE_BRAIN_All [BMMC_s4d1_All]=BMMC_s4d1_All )
declare -A CELL_TYPES=(
  [E7.5_rep2]="E7.5_rep2_ExE_ectoderm E7.5_rep2_Rostral_neurectoderm E7.5_rep2_ExE_endoderm E7.5_rep2_Nascent_mesoderm E7.5_rep2_Mesenchyme"
  [PBMC_10K_D1_All]="PBMC_10K_D1_Tcells PBMC_10K_D1_Mono PBMC_10K_D1_NK PBMC_10K_D1_Bcell"
  [MOUSE_BRAIN_All]="MOUSE_BRAIN_Neurons MOUSE_BRAIN_Oligodendrocytes MOUSE_BRAIN_Astrocytes MOUSE_BRAIN_Endothelial MOUSE_BRAIN_Microglia"
  [BMMC_s4d1_All]="BMMC_s4d1_NK BMMC_s4d1_CD8pos_T BMMC_s4d1_Transitional_B BMMC_s4d1_CD14pos_Mono BMMC_s4d1_Naive_CD20pos_B" )

# Replace one setting with sed and stop if the pattern is not in the file
set_value() {
  local file=$1 pattern=$2 replacement=$3
  grep -qE "$pattern" "$file" || { echo "Setting not found in $file: $pattern"; exit 1; }
  sed -i -E "s#${pattern}#${replacement}#" "$file"
}

# Config of each tissue and cell type in each arm
for TISSUE in "${!TISSUE_CONFIG[@]}"; do
  for CONTEXT in $TISSUE ${CELL_TYPES[$TISSUE]}; do
    for ARM in scRNA_scATAC scRNA_only scATAC_only; do
      # Source config and new config path; skip on a dry run
      SRC=$PEAK/$ARM/configs/${TISSUE_CONFIG[$TISSUE]}/config.R
      DST=$PEAK/TARGETS1000/$ARM/configs/$CONTEXT/config.R
      if $DRY_RUN; then echo "would write $ARM/$CONTEXT from ${TISSUE_CONFIG[$TISSUE]}"; continue; fi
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
      echo "wrote $ARM/$CONTEXT"
    done
  done
done
