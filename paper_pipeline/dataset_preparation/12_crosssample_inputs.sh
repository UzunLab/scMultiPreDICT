#!/bin/bash
# Inputs of 13_crosssample_manifest.R that no other script writes (run as one-off commands for the manuscript; collected here):
# - PBMC donor 2 cell-type labels: hpca.main of the donor-2 source object (source_objects/pbmc_donor2_preprocessing.R)
# - Reference gene lists of E7.5_rep2 and PBMC donor 1: the whole tissue's union targets plus each population's 1,000
#   targets and RNA predictors (RNA + ATAC and RNA-only feature vocabularies), so the test sample keeps those genes
# Needs SCMP_RESULTS_ROOT and SCMP_SOURCE_ROOT (README.md) and Rscript with Seurat and Signac on PATH.
# Run after the reference samples' pipeline runs (targets and features) are finished.
# Usage: bash 12_crosssample_inputs.sh
# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Run folder, output folder and PBMC donor 2 source object; create the output folders
R="${SCMP_RESULTS_ROOT:?Set SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22"
O="$SCMP_RESULTS_ROOT/DATASET_PREP_2026-11-04"
SRC="${SCMP_SOURCE_ROOT:?Set SCMP_SOURCE_ROOT}/Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed/seurat_obj/Human_PBMC_Dataset/PBMC_10K_D2_Tcells_fullPBMC_with_cell_annotations_multiome_processed.rds"
mkdir -p "$O/labels" "$O/keep_genes"

# PBMC donor 2 labels (barcode, celltype)
LC_ALL=C.UTF-8 Rscript -e 'suppressMessages(library(Seurat)); a <- commandArgs(TRUE); o <- readRDS(a[1]); d <- data.frame(barcode = colnames(o), celltype = o$hpca.main); write.table(d, a[2], sep = "\t", quote = FALSE, row.names = FALSE); print(sort(table(d$celltype), decreasing = TRUE)[1:5])' \
  "$SRC" "$O/labels/PBMC_10K_D2_celltype_labels.tsv"

# Union targets of the whole tissue, then targets and RNA predictors of each population; one gene per line, sorted
reference_genes() {
  local tissue=$1; shift
  { cat "$R/scRNA_scATAC/data/processed/target_genes/$tissue/target_genes_union_celltypes.txt"
    for c in "$@"; do
      f="$R/scRNA_scATAC/data/processed/target_genes/$c/target_genes_hvg_1000.txt"; [ -f "$f" ] && cat "$f"
      cat "$R/scRNA_scATAC/data/processed/features_extracted/$c/pca_lsi/k20/w250kb_hvg1000/rna_predictor_vocabulary_ordered.txt" \
          "$R/scRNA_only/data/processed/features_extracted/$c/pca/k20/hvg1000/rna_predictor_vocabulary_ordered.txt" 2>/dev/null || true
    done; } | grep -v '^\s*$' | sort -u
}
# Reference genes of E7.5_rep2 and PBMC donor 1, then their line counts
reference_genes E7.5_rep2 E7.5_rep2 E7.5_rep2_ExE_ectoderm E7.5_rep2_Rostral_neurectoderm E7.5_rep2_ExE_endoderm \
  E7.5_rep2_Nascent_mesoderm E7.5_rep2_Mesenchyme > "$O/keep_genes/E7.5_rep2_reference_genes.txt"
reference_genes PBMC_10K_D1_All PBMC_10K_D1_All PBMC_10K_D1_Tcells PBMC_10K_D1_Mono PBMC_10K_D1_NK PBMC_10K_D1_Bcell \
  > "$O/keep_genes/PBMC_10K_D1_reference_genes.txt"
wc -l "$O"/keep_genes/*_reference_genes.txt
