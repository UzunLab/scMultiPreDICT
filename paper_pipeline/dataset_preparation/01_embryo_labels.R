# Builds the dataset manifest for the new whole-tissue and mouse embryo cell-type datasets.
# Mouse embryo: attaches the authors' celltype.predicted labels (GSE205117) to each sample's QC cells,
# writes per-sample label files and cell-type counts, and selects the two largest cell types across
# development (Forebrain_Midbrain_Hindbrain, ExE_endoderm) in samples where they have >= MIN_CELLS cells.
# Whole tissue: PBMC donor 1 and mouse brain, all QC cells of the existing annotated objects.
# Usage: Rscript 01_embryo_labels.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

# Output, splits and config folders, the authors' metadata, and the embryo samples
OUT_DIR <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-19")
SPLITS_DIR <- file.path(RESULTS_ROOT, "scRNA_scATAC/data/processed/splits")
CONFIG_DIR <- file.path(RUNS_ROOT, "scRNA_scATAC/configs")
EMBRYO_METADATA <- file.path(DATA_ROOT, "mESC_GSE205117_ANNO/GSE205117_cell_metadata.txt.gz")
EMBRYO_SAMPLES <- c("E7.5_rep1", "E7.5_rep2", "E7.75_rep1", "E8.0_rep1", "E8.0_rep2", "E8.5_rep1", "E8.5_rep2",
                    "E8.75_rep1", "E8.75_rep2", "E8.5_CRISPR_T_WT", "E8.5_CRISPR_T_KO")
# Selected cell types and the short name used in dataset names
EMBRYO_CELLTYPES <- c(Forebrain_Midbrain_Hindbrain = "FMH", ExE_endoderm = "ExE_endoderm")
# Minimum cells per dataset (about the size of the smallest existing dataset, PBMC D1 B cells)
MIN_CELLS <- 450

# Create the label and barcode folders
dir.create(file.path(OUT_DIR, "labels"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "cells"), recursive = TRUE, showWarnings = FALSE)

# Value of a quoted string assignment in a config file
config_value <- function(config_file, name) {
  line <- grep(sprintf("^%s <- ", name), readLines(config_file), value = TRUE)[1]
  sub('^[^"]*"([^"]*)".*$', "\\1", line)
}

# Authors' cell metadata: sample, barcode and predicted cell type
embryo_meta <- read_tsv(EMBRYO_METADATA, show_col_types = FALSE, col_select = c(sample, barcode, celltype.predicted))

label_rows <- list()
for (s in EMBRYO_SAMPLES) {
  # QC cells of the sample, from the existing split table
  qc_cells <- read_csv(file.path(SPLITS_DIR, s, "cell_data_splits.csv"), show_col_types = FALSE)$cell_barcode
  # Authors' label for each QC cell ("unmatched" if the barcode is absent)
  labels <- tibble(barcode = qc_cells) %>%
    left_join(embryo_meta %>% filter(sample == s) %>% select(barcode, celltype = celltype.predicted), by = "barcode") %>%
    mutate(celltype = ifelse(is.na(celltype), "unlabelled", celltype))
  write_tsv(labels, file.path(OUT_DIR, "labels", paste0(s, "_celltype_labels.tsv")))
  label_rows[[s]] <- labels %>% mutate(Sample = s)
}
# Labels of all samples in one table
labels_all <- bind_rows(label_rows)

# Cells per cell type and sample
counts <- labels_all %>% count(celltype, Sample) %>%
  pivot_wider(names_from = Sample, values_from = n, values_fill = 0) %>%
  select(celltype, all_of(EMBRYO_SAMPLES)) %>%
  mutate(Total = rowSums(across(all_of(EMBRYO_SAMPLES)))) %>% arrange(desc(Total))
write_csv(counts, file.path(OUT_DIR, "embryo_celltype_counts_per_sample.csv"))

# Embryo cell-type datasets: selected cell types in samples with enough cells
embryo_rows <- labels_all %>% filter(celltype %in% names(EMBRYO_CELLTYPES)) %>%
  count(Sample, celltype, name = "n_cells") %>% filter(n_cells >= MIN_CELLS) %>%
  mutate(dataset = paste0(Sample, "_", EMBRYO_CELLTYPES[celltype]))
for (i in seq_len(nrow(embryo_rows))) {
  # One barcode per line for each selected dataset
  cells <- labels_all %>% filter(Sample == embryo_rows$Sample[i], celltype == embryo_rows$celltype[i]) %>% pull(barcode)
  writeLines(cells, file.path(OUT_DIR, "cells", paste0(embryo_rows$dataset[i], ".txt")))
}
embryo_manifest <- embryo_rows %>% rowwise() %>% mutate(
  sibling_config = Sample,
  genome = "mm10",
  source_rds = file.path(SPLITS_DIR, Sample, paste0(Sample, "_seurat_obj_with_splits.rds")),
  cells_file = file.path(OUT_DIR, "cells", paste0(dataset, ".txt")),
  labels_file = file.path(OUT_DIR, "labels", paste0(Sample, "_celltype_labels.tsv")),
  # RNA counts from the raw matrix so genes are filtered within the cell type
  raw_mtx = config_value(file.path(CONFIG_DIR, Sample, "config.R"), "INPUT_MTX"),
  raw_features = config_value(file.path(CONFIG_DIR, Sample, "config.R"), "INPUT_FEATURES"),
  raw_barcodes = config_value(file.path(CONFIG_DIR, Sample, "config.R"), "INPUT_BARCODES")
) %>% ungroup()

# Whole-tissue datasets: all QC cells of the annotated full objects
tissue_manifest <- tribble(
  ~dataset, ~sibling_config, ~genome, ~source_rds, ~n_cells,
  "PBMC_10K_D1_All", "PBMC_10K_D1_Tcells", "hg38",
  file.path(SOURCE_ROOT, "Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed/seurat_obj/Human_PBMC_Dataset/Human_PBMC_With_Cell_Annotations_Multiome_processed.rds"), 8763L,
  "MOUSE_BRAIN_All", "MOUSE_BRAIN_Neurons", "mm10",
  file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj/Mouse_Brain_With_Cell_Annotations_Multiome_processed.rds"), 14128L
) %>% mutate(cells_file = "", labels_file = "", raw_mtx = "", raw_features = "", raw_barcodes = "")

# Save and print the manifest
manifest <- bind_rows(tissue_manifest, embryo_manifest) %>%
  select(dataset, sibling_config, genome, n_cells, source_rds, cells_file, labels_file, raw_mtx, raw_features, raw_barcodes)
write_tsv(manifest, file.path(OUT_DIR, "dataset_manifest.tsv"), na = "")
print(manifest %>% select(dataset, sibling_config, genome, n_cells), n = Inf)
cat("Wrote", file.path(OUT_DIR, "dataset_manifest.tsv"), "\n")
