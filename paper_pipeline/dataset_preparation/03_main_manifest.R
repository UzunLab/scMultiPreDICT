# Build manifest for the target redesign (embryo E7.5_rep2, PBMC D1, mouse brain): one whole-tissue row per sample
# and one row per cell type with >= MIN_CELLS cells.
# Whole tissue: genes detected in >= 10% of the cells of at least one of its cell types; peaks = union of a MACS2
# call on all fragments and one call per labelled population with >= PEAK_CALL_MIN_CELLS cells.
# Cell type: genes detected in >= 10% of its cells; peaks = its sample's whole-tissue peak set.
# Outputs: DATASET_PREP_2026-10-22/cells/<context>.txt, DATASET_PREP_2026-10-22/redesign_manifest.tsv
# Usage: Rscript 03_main_manifest.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({ library(readr); library(dplyr) })

# Output folders, smallest cell type kept, smallest population used for peak calling, and the raw E7.5_rep2 matrix prefix
PREP_DIR <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-22")
PROCESSED_DIR <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22/scRNA_scATAC/data/processed")
MIN_CELLS <- 450
PEAK_CALL_MIN_CELLS <- 100
EMBRYO_RAW <- file.path(EMBRYO_RAW_DIR, "E7.5_rep2/GSM6205417_E7.5_rep2_GEX_")

# Sample, whole-tissue context name, genome, source object, label file, raw 10x matrix prefix and cell-type names
SAMPLES <- list(
  list(tissue = "E7.5_rep2", genome = "mm10", raw = EMBRYO_RAW,
       source = file.path(RESULTS_ROOT, "scRNA_scATAC/data/processed/splits/E7.5_rep2/E7.5_rep2_seurat_obj_with_splits.rds"),
       labels = file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-19/labels/E7.5_rep2_celltype_labels.tsv"),
       names = c(ExE_ectoderm = "E7.5_rep2_ExE_ectoderm", Rostral_neurectoderm = "E7.5_rep2_Rostral_neurectoderm",
                 ExE_endoderm = "E7.5_rep2_ExE_endoderm", Nascent_mesoderm = "E7.5_rep2_Nascent_mesoderm",
                 Mesenchyme = "E7.5_rep2_Mesenchyme")),
  list(tissue = "PBMC_10K_D1_All", genome = "hg38", raw = "",
       source = file.path(SOURCE_ROOT, "Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed/seurat_obj/Human_PBMC_Dataset/Human_PBMC_With_Cell_Annotations_Multiome_processed.rds"),
       labels = file.path(PREP_DIR, "labels/PBMC_10K_D1_celltype_labels.tsv"),
       names = c(T_cells = "PBMC_10K_D1_Tcells", Monocyte = "PBMC_10K_D1_Mono", NK_cell = "PBMC_10K_D1_NK", B_cell = "PBMC_10K_D1_Bcell")),
  list(tissue = "MOUSE_BRAIN_All", genome = "mm10", raw = "",
       source = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj/Mouse_Brain_With_Cell_Annotations_Multiome_processed.rds"),
       labels = file.path(PREP_DIR, "labels/MOUSE_BRAIN_celltype_labels.tsv"),
       names = c(Neurons = "MOUSE_BRAIN_Neurons", Oligodendrocytes = "MOUSE_BRAIN_Oligodendrocytes", Astrocytes = "MOUSE_BRAIN_Astrocytes",
                 `Endothelial cells` = "MOUSE_BRAIN_Endothelial", Microglia = "MOUSE_BRAIN_Microglia"))
)
# Create the barcode folder
dir.create(file.path(PREP_DIR, "cells"), recursive = TRUE, showWarnings = FALSE)

# One whole-tissue row and one row per cell type for each sample
rows <- list()
for (s in SAMPLES) {
  labels <- read_tsv(s$labels, show_col_types = FALSE)
  sizes <- table(labels$celltype)
  # Cell types of the design: listed and with >= MIN_CELLS cells
  types <- names(s$names)[names(s$names) %in% names(sizes)[sizes >= MIN_CELLS]]
  if (length(types) != length(s$names)) stop("Cell types below ", MIN_CELLS, " cells in ", s$tissue, ": ", paste(setdiff(names(s$names), types), collapse = ", "))
  # Raw matrix files of the sample, or empty when the source object's counts are used
  raw <- if (nzchar(s$raw)) paste0(s$raw, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")) else c("", "", "")
  # Whole-tissue peaks, used by the cell-type rows
  tissue_peaks <- file.path(PROCESSED_DIR, "seurat_obj", s$tissue, "macs2", paste0(s$tissue, "_peaks.rds"))
  # Whole tissue: all cells of the source object
  rows[[length(rows) + 1]] <- tibble(dataset = s$tissue, genome = s$genome, n_cells = nrow(labels), source_rds = s$source,
                                     cells_file = "", labels_file = s$labels, raw_mtx = raw[1], raw_features = raw[2], raw_barcodes = raw[3],
                                     gene_filter_celltypes = paste(types, collapse = ","), peak_call_min_cells = as.character(PEAK_CALL_MIN_CELLS),
                                     peaks_file = "")
  for (ct in types) {
    # Barcodes of the cell type (unlabelled cells excluded)
    in_type <- labels$celltype %in% ct
    cells_file <- file.path(PREP_DIR, "cells", paste0(s$names[[ct]], ".txt"))
    writeLines(labels$barcode[in_type], cells_file)
    rows[[length(rows) + 1]] <- tibble(dataset = s$names[[ct]], genome = s$genome, n_cells = sum(in_type), source_rds = s$source,
                                       cells_file = cells_file, labels_file = s$labels, raw_mtx = raw[1], raw_features = raw[2], raw_barcodes = raw[3],
                                       gene_filter_celltypes = "", peak_call_min_cells = "", peaks_file = tissue_peaks)
  }
}
# Save and print the manifest
manifest <- bind_rows(rows)
write_tsv(manifest, file.path(PREP_DIR, "redesign_manifest.tsv"), na = "")
print(as.data.frame(manifest %>% select(dataset, n_cells, gene_filter_celltypes, peak_call_min_cells)))
cat("Wrote", file.path(PREP_DIR, "redesign_manifest.tsv"), "\n")
