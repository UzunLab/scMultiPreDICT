# Build manifest for the embryo time course of the target redesign (E8.0, E8.5 and E8.75 replicate 1, own targets),
# as 03_main_manifest.R did for E7.5_rep2: one whole-tissue row per sample and one row per labelled cell type with
# >= MIN_CELLS cells (authors' celltype.predicted labels).
# Whole tissue: genes detected in >= 10% of the cells of at least one of its cell types; peaks = union of a MACS2
# call on all fragments and one call per labelled population with >= PEAK_CALL_MIN_CELLS cells.
# Cell type: genes detected in >= 10% of its cells; peaks = its sample's whole-tissue peak set.
# Outputs: DATASET_PREP_2026-11-03/cells/<context>.txt, DATASET_PREP_2026-11-03/timecourse_manifest.tsv
# Usage: Rscript 11_timecourse_manifest.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({ library(readr); library(dplyr) })

# Output and label folders, raw data folder, smallest cell type kept, and smallest population used for peak calling
RESULTS <- RESULTS_ROOT
PREP_DIR <- file.path(RESULTS, "DATASET_PREP_2026-11-03")
PROCESSED_DIR <- file.path(RESULTS, "TARGETS1000_2026-10-22/scRNA_scATAC/data/processed")
LABEL_DIR <- file.path(RESULTS, "DATASET_PREP_2026-10-19/labels")
RAW_DIR <- EMBRYO_RAW_DIR
MIN_CELLS <- 450
PEAK_CALL_MIN_CELLS <- 100
# Sample and the GEO prefix of its raw 10x matrix
SAMPLES <- c(E8.0_rep1 = "GSM6205419", E8.5_rep1 = "GSM6205423", E8.75_rep1 = "GSM6205425")
# Short context names of long labels (as in the earlier design)
SHORT_NAMES <- c(Forebrain_Midbrain_Hindbrain = "FMH")
dir.create(file.path(PREP_DIR, "cells"), recursive = TRUE, showWarnings = FALSE)

# One whole-tissue row and one row per cell type for each sample
rows <- list()
for (s in names(SAMPLES)) {
  # Source object and labels of the sample
  source_rds <- file.path(RESULTS, "scRNA_scATAC/data/processed/splits", s, paste0(s, "_seurat_obj_with_splits.rds"))
  labels_file <- file.path(LABEL_DIR, paste0(s, "_celltype_labels.tsv"))
  labels <- read_tsv(labels_file, show_col_types = FALSE)
  # Labelled populations with >= MIN_CELLS cells, largest first
  sizes <- sort(table(labels$celltype[!is.na(labels$celltype) & labels$celltype != "unlabelled"]), decreasing = TRUE)
  types <- names(sizes)[sizes >= MIN_CELLS]
  # Raw matrix files of the sample; stop if they or the source object are missing
  raw <- file.path(RAW_DIR, s, paste0(SAMPLES[[s]], "_", s, "_GEX_", c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")))
  if (!all(file.exists(c(source_rds, raw)))) stop("Missing source object or raw matrix for ", s)
  # Whole-tissue peaks, used by the cell-type rows
  tissue_peaks <- file.path(PROCESSED_DIR, "seurat_obj", s, "macs2", paste0(s, "_peaks.rds"))
  # Whole tissue: all cells of the source object
  rows[[length(rows) + 1]] <- tibble(dataset = s, genome = "mm10", n_cells = nrow(labels), source_rds = source_rds,
                                     cells_file = "", labels_file = labels_file, raw_mtx = raw[1], raw_features = raw[2],
                                     raw_barcodes = raw[3], gene_filter_celltypes = paste(types, collapse = ","),
                                     peak_call_min_cells = as.character(PEAK_CALL_MIN_CELLS), peaks_file = "")
  for (ct in types) {
    # Context name and barcode file of the cell type
    context <- paste0(s, "_", if (ct %in% names(SHORT_NAMES)) SHORT_NAMES[[ct]] else ct)
    in_type <- labels$celltype %in% ct
    cells_file <- file.path(PREP_DIR, "cells", paste0(context, ".txt"))
    writeLines(labels$barcode[in_type], cells_file)
    rows[[length(rows) + 1]] <- tibble(dataset = context, genome = "mm10", n_cells = sum(in_type), source_rds = source_rds,
                                       cells_file = cells_file, labels_file = labels_file, raw_mtx = raw[1],
                                       raw_features = raw[2], raw_barcodes = raw[3], gene_filter_celltypes = "",
                                       peak_call_min_cells = "", peaks_file = tissue_peaks)
  }
}
# Save and print the manifest
manifest <- bind_rows(rows)
write_tsv(manifest, file.path(PREP_DIR, "timecourse_manifest.tsv"), na = "")
print(as.data.frame(manifest %>% select(dataset, n_cells, gene_filter_celltypes)))
cat("Wrote", file.path(PREP_DIR, "timecourse_manifest.tsv"), "\n")
