# Build manifest for the test samples of the cross-sample transfer (E7.5_rep2 -> E7.5_rep1, PBMC D1 -> D2), as 03_main_manifest.R
# did for the reference: one whole-tissue row and one row per cell type of the reference with >= MIN_CELLS cells.
# Every row keeps the reference's targets and RNA predictors (keep_genes_file) on top of the 10% detection filter, so
# the reference models' genes are present in the test sample.
# Whole tissue: peaks = union of a MACS2 call on all fragments and one call per labelled population with
# >= PEAK_CALL_MIN_CELLS cells. Cell type: peaks = its sample's whole-tissue peak set.
# Outputs: DATASET_PREP_2026-11-04/cells/<context>.txt, DATASET_PREP_2026-11-04/crosssample_manifest.tsv
# Usage: Rscript 13_crosssample_manifest.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({ library(readr); library(dplyr) })

# Output folders, raw data folder, smallest cell type kept, and smallest population used for peak calling
RESULTS <- RESULTS_ROOT
PREP_DIR <- file.path(RESULTS, "DATASET_PREP_2026-11-04")
PROCESSED_DIR <- file.path(RESULTS, "TARGETS1000_2026-10-22/scRNA_scATAC/data/processed")
RAW_DIR <- EMBRYO_RAW_DIR
MIN_CELLS <- 450
PEAK_CALL_MIN_CELLS <- 100
# Per test sample: whole-tissue name and context prefix of the test sample and of its reference, genome, source object,
# labels, raw 10x matrix prefix ("" = counts of the source object), reference genes, the config copied for its three
# arms (config_from), and its cell types (label = context suffix, as in the reference)
SAMPLES <- list(
  list(tissue = "E7.5_rep1", prefix = "E7.5_rep1", ref_tissue = "E7.5_rep2", ref_prefix = "E7.5_rep2", genome = "mm10",
       source = file.path(RESULTS, "scRNA_scATAC/data/processed/splits/E7.5_rep1/E7.5_rep1_seurat_obj_with_splits.rds"),
       labels = file.path(RESULTS, "DATASET_PREP_2026-10-19/labels/E7.5_rep1_celltype_labels.tsv"),
       raw = file.path(RAW_DIR, "E7.5_rep1/GSM6205416_E7.5_rep1_GEX_"),
       keep_genes = file.path(PREP_DIR, "keep_genes/E7.5_rep2_reference_genes.txt"), config_from = "E7.5_rep1",
       cell_types = c(ExE_ectoderm = "ExE_ectoderm", Rostral_neurectoderm = "Rostral_neurectoderm", ExE_endoderm = "ExE_endoderm",
                      Nascent_mesoderm = "Nascent_mesoderm", Mesenchyme = "Mesenchyme")),
  list(tissue = "PBMC_10K_D2_All", prefix = "PBMC_10K_D2", ref_tissue = "PBMC_10K_D1_All", ref_prefix = "PBMC_10K_D1", genome = "hg38",
       source = file.path(SOURCE_ROOT, "Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed/seurat_obj/Human_PBMC_Dataset/PBMC_10K_D2_Tcells_fullPBMC_with_cell_annotations_multiome_processed.rds"),
       labels = file.path(PREP_DIR, "labels/PBMC_10K_D2_celltype_labels.tsv"), raw = "",
       keep_genes = file.path(PREP_DIR, "keep_genes/PBMC_10K_D1_reference_genes.txt"), config_from = "PBMC_10K_D1_All",
       cell_types = c(T_cells = "Tcells", Monocyte = "Mono", NK_cell = "NK", B_cell = "Bcell"))
)
# Create the barcode folder
dir.create(file.path(PREP_DIR, "cells"), recursive = TRUE, showWarnings = FALSE)

# One whole-tissue row and one row per cell type for each test sample
rows <- list()
for (s in SAMPLES) {
  labels <- read_tsv(s$labels, show_col_types = FALSE)
  sizes <- table(labels$celltype)
  # Cell types of the reference with >= MIN_CELLS cells in the test sample
  types <- names(s$cell_types)[names(s$cell_types) %in% names(sizes)[sizes >= MIN_CELLS]]
  if (length(types) < length(s$cell_types)) cat("Below", MIN_CELLS, "cells in", s$tissue, ":", setdiff(names(s$cell_types), types), "\n")
  # Raw matrix files of the sample, or empty when the source object's counts are used; stop if an input is missing
  raw <- if (nzchar(s$raw)) paste0(s$raw, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")) else c("", "", "")
  if (!all(file.exists(c(s$source, s$labels, s$keep_genes, raw[nzchar(raw)])))) stop("Missing input for ", s$tissue)
  # Whole-tissue peaks, used by the cell-type rows
  tissue_peaks <- file.path(PROCESSED_DIR, "seurat_obj", s$tissue, "macs2", paste0(s$tissue, "_peaks.rds"))
  # Whole tissue: all cells of the source object
  rows[[length(rows) + 1]] <- tibble(dataset = s$tissue, reference = s$ref_tissue, genome = s$genome, n_cells = nrow(labels),
                                     source_rds = s$source, cells_file = "", labels_file = s$labels, raw_mtx = raw[1],
                                     raw_features = raw[2], raw_barcodes = raw[3], gene_filter_celltypes = paste(types, collapse = ","),
                                     peak_call_min_cells = as.character(PEAK_CALL_MIN_CELLS), peaks_file = "",
                                     keep_genes_file = s$keep_genes, config_from = s$config_from, tissue = s$tissue)
  for (ct in types) {
    # Context name and barcode file of the cell type
    context <- paste0(s$prefix, "_", s$cell_types[[ct]])
    in_type <- labels$celltype %in% ct
    cells_file <- file.path(PREP_DIR, "cells", paste0(context, ".txt"))
    writeLines(labels$barcode[in_type], cells_file)
    rows[[length(rows) + 1]] <- tibble(dataset = context, reference = paste0(s$ref_prefix, "_", s$cell_types[[ct]]), genome = s$genome,
                                       n_cells = sum(in_type), source_rds = s$source, cells_file = cells_file,
                                       labels_file = s$labels, raw_mtx = raw[1], raw_features = raw[2], raw_barcodes = raw[3],
                                       gene_filter_celltypes = "", peak_call_min_cells = "", peaks_file = tissue_peaks,
                                       keep_genes_file = s$keep_genes, config_from = s$config_from, tissue = s$tissue)
  }
}
# Save and print the manifest
manifest <- bind_rows(rows)
write_tsv(manifest, file.path(PREP_DIR, "crosssample_manifest.tsv"), na = "")
print(as.data.frame(manifest %>% select(dataset, reference, n_cells)))
cat("Wrote", file.path(PREP_DIR, "crosssample_manifest.tsv"), "\n")
