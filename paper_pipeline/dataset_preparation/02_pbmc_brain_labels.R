# Cell-type label files (barcode, celltype) for the PBMC and mouse brain samples of the target redesign, from the
# annotations stored in their source objects: PBMC hpca.main, mouse brain mouse.main.
# Output: DATASET_PREP_2026-10-22/labels/<sample>_celltype_labels.tsv
# Usage: Rscript 02_pbmc_brain_labels.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({ library(Seurat); library(Signac); library(readr) })

# Output folder
PREP_DIR <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-22")
# Sample, source object and annotation column
SOURCES <- list(
  PBMC_10K_D1 = list(rds = file.path(SOURCE_ROOT, "Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed/seurat_obj/Human_PBMC_Dataset/Human_PBMC_With_Cell_Annotations_Multiome_processed.rds"),
                     column = "hpca.main"),
  MOUSE_BRAIN = list(rds = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj/Mouse_Brain_With_Cell_Annotations_Multiome_processed.rds"),
                     column = "mouse.main"))
# Create the label folder
dir.create(file.path(PREP_DIR, "labels"), recursive = TRUE, showWarnings = FALSE)

# Write the barcode and label of every cell, and print the cells per label
for (sample in names(SOURCES)) {
  meta <- readRDS(SOURCES[[sample]]$rds)@meta.data
  labels <- data.frame(barcode = rownames(meta), celltype = as.character(meta[[SOURCES[[sample]]$column]]))
  out <- file.path(PREP_DIR, "labels", paste0(sample, "_celltype_labels.tsv"))
  write_tsv(labels, out)
  cat(sprintf("%s: %d cells -> %s\n", sample, nrow(labels), out))
  print(sort(table(labels$celltype), decreasing = TRUE))
}
