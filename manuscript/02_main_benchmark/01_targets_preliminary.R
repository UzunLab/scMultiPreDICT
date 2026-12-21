# Base tables of the main analysis (1,000 HVG targets per cell type; whole-tissue targets = union of its cell types'
# targets), read by the later scripts of this folder:
#   targets1000_complete_contexts               populations with every model complete, per arm
#   targets1000_A_median_spearman               median test Spearman per population, model and arm
#   targets1000_C_tissue_vs_celltype_per_gene   per gene of each cell type (random forest): cell-type model, tissue model on
#                                               the cell type's test cells, tissue model on all tissue test cells
# Populations without results in an arm are left out of that arm.
# Inputs: per-gene test metrics of the three arms (load_test_metrics), target gene lists and test predictions of the
#         main runs
# Outputs: tables/targets1000_preliminary/<table>.csv
# Usage: Rscript 02_main_benchmark/01_targets_preliminary.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Results of the main runs and the folder this script writes to
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# Populations of the main analysis: tissue, level, parent whole tissue and display label
CONTEXTS <- INTERNAL_CONTEXTS %>%
  mutate(Label = ifelse(Level == "Tissue", paste(Tissue, "whole tissue"), Label)) %>%
  dplyr::select(Dataset, Tissue, Level, Parent, Label) %>% mutate(Label = factor(Label, levels = unique(Label)))

# Target genes of each population (cell types: its 1,000 HVGs; tissues: union of its cell types)
target_file <- function(ds) {
  dir <- file.path(T1000_ROOT, "scRNA_scATAC/data/processed/target_genes", ds)
  if (ds %in% CONTEXTS$Parent) file.path(dir, "target_genes_union_celltypes.txt") else file.path(dir, "target_genes_hvg_1000.txt")
}
TARGETS <- setNames(lapply(CONTEXTS$Dataset, function(ds) readLines(target_file(ds))), CONTEXTS$Dataset)

# Test metrics of all arms; an arm's population is kept only when every model has at least 99% of its target genes
metrics <- bind_rows(lapply(names(ARM_LABELS), function(a) load_test_metrics(a, root = T1000_ROOT, datasets = CONTEXTS$Dataset))) %>%
  mutate(Arm = factor(Arm, levels = ARM_LABELS))
complete <- metrics %>% group_by(Dataset, Arm, Model) %>% summarise(n = n_distinct(Gene), .groups = "drop") %>%
  mutate(expected = lengths(TARGETS)[Dataset]) %>% group_by(Dataset, Arm) %>%
  summarise(done = n_distinct(Model) == nrow(MODEL_INFO) && all(n >= 0.99 * expected), .groups = "drop") %>% filter(done)
metrics <- metrics %>% semi_join(complete, by = c("Dataset", "Arm")) %>% left_join(CONTEXTS, by = "Dataset")
save_table(complete, "targets1000_complete_contexts")
message("Contexts complete per arm: ", paste(capture.output(print(table(complete$Arm))), collapse = " "))

# ---------------------------------------------------------------------------------------------------------------
# A. Median test Spearman per population, model and arm
# ---------------------------------------------------------------------------------------------------------------
medians <- metrics %>% group_by(Dataset, Label, Tissue, Level, Arm, Model) %>%
  summarise(Median_Spearman = median(Spearman, na.rm = TRUE), n_genes = n(), .groups = "drop") %>%
  left_join(MODEL_INFO %>% select(Model, Model_label = Label), by = "Model")
save_table(medians, "targets1000_A_median_spearman")

# ---------------------------------------------------------------------------------------------------------------
# C. Cell type vs whole tissue on the same genes and test cells: each cell type's 1,000 targets, its model's test Spearman
#    against the tissue model's predictions for the same genes scored on the cell type's test cells (random forest)
# ---------------------------------------------------------------------------------------------------------------
# Folder of per-gene results of one arm and population (linear and tree models)
gene_dir <- function(arm, ds) {
  hits <- Sys.glob(file.path(T1000_ROOT, ARM_DIR[[arm]], "results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath(arm)))
  if (length(hits)) hits[1] else NA_character_
}
# Test predictions of one gene with the first two columns named Cell_ID and Actual (RNA-only files use cell, actual)
read_predictions <- function(f) {
  p <- read.csv(f, check.names = FALSE)
  names(p)[1:2] <- c("Cell_ID", "Actual")
  p
}
# Spearman of the tissue model's random forest predictions over the given test cells, per gene
tissue_on_cells <- function(arm, tissue, genes, cells) {
  dir <- gene_dir(arm, tissue)
  bind_rows(lapply(genes, function(g) {
    f <- file.path(dir, g, "predictions_test.csv")
    if (!file.exists(f)) return(NULL)
    p <- read_predictions(f)
    p <- p[p$Cell_ID %in% cells, , drop = FALSE]
    # NA when the random forest has no predictions for this gene
    rf <- suppressWarnings(as.numeric(p$RandomForest))
    rho <- if (nrow(p) >= 3 && sum(!is.na(rf)) >= 3) suppressWarnings(cor(as.numeric(p$Actual), rf, method = "spearman", use = "complete.obs")) else NA_real_
    data.frame(Gene = g, Spearman = rho)
  }))
}
# Arm key (rna, atac, combined) of each arm label
arm_key <- setNames(names(ARM_LABELS), ARM_LABELS)
# One block of rows per cell type and arm, when both the cell type and its tissue are complete in that arm
pairs <- list()
for (i in which(CONTEXTS$Level == "Cell type")) {
  ct <- CONTEXTS$Dataset[i]; tissue <- CONTEXTS$Parent[i]
  for (arm_label in c("RNA-only", "ATAC-only", "Combined")) {
    if (!all(c(ct, tissue) %in% complete$Dataset[complete$Arm == arm_label])) next
    arm <- arm_key[[arm_label]]
    # Cell-type random forest test Spearman per target gene
    ct_rf <- metrics %>% filter(Dataset == ct, Arm == arm_label, Model == "RandomForest") %>% select(Gene, Cell_type = Spearman)
    # Test cells of the cell type, read from one of its prediction files
    cells <- read_predictions(file.path(gene_dir(arm, ct), ct_rf$Gene[1], "predictions_test.csv"))$Cell_ID
    # Tissue random forest scored on the cell type's test cells, and on all tissue test cells
    tissue_sub <- tissue_on_cells(arm, tissue, ct_rf$Gene, cells) %>% rename(Tissue_same_cells = Spearman)
    tissue_all <- metrics %>% filter(Dataset == tissue, Arm == arm_label, Model == "RandomForest", Gene %in% ct_rf$Gene) %>%
      select(Gene, Tissue_all_cells = Spearman)
    pairs[[length(pairs) + 1]] <- ct_rf %>% left_join(tissue_sub, by = "Gene") %>% left_join(tissue_all, by = "Gene") %>%
      mutate(Dataset = ct, Arm = arm_label, n_test_cells = length(cells))
    message("Paired ", ct, " (", arm_label, "): ", nrow(ct_rf), " genes, ", length(cells), " test cells")
  }
}
# All cell types and arms in one table, with population annotations
if (length(pairs)) {
  pairs <- bind_rows(pairs) %>% left_join(CONTEXTS, by = "Dataset") %>% mutate(Arm = factor(Arm, levels = ARM_LABELS))
  save_table(pairs, "targets1000_C_tissue_vs_celltype_per_gene")
}
