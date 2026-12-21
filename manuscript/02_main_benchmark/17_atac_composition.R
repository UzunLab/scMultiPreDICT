# Tables for Figure 3c,d: is whole-tissue ATAC-only predictability driven by differences between cell types? For the
# five whole tissues (1,000-target runs, called peaks, random forest; the trained models are not refitted):
#   Analysis 1  each gene's test Spearman of the tissue model over all tissue test cells (pooled) and within each
#               cell type's test cells (cell types with >= MIN_TEST test cells in which the target and the prediction
#               vary); per gene, the median over its eligible cell types
#   Analysis 2  eta^2 of each gene's training target by cell type (share of target variance between cell-type means,
#               training cells only) against its pooled test Spearman; Spearman correlations, also partial on the gene's
#               mean training expression and number of window peaks
#   Quadrants   genes by mean training expression and mean accessibility of their window peaks (training cells), split
#               at the tissue medians: high/high, high expression/low accessibility, low expression/high accessibility,
#               low/low; test Spearman per quadrant
# Targets are the values the models see (kNN-smoothed log1p expression; test cells smoothed among test cells of the
# whole tissue, whose neighbours can be of another cell type), so eta^2 is that of the smoothed target.
# Inputs: per-gene predictions of the tissue ATAC-only runs, the tissue split objects (cell types), the tissue feature
#         files (window peaks)
# Outputs: tables/main/fig3_composition_per_gene.csv (read by 06_fig3_atac_only.R and 18_atac_composition_controls.R),
#          fig3_composition_within_celltype.csv, fig3_composition_tests.csv
# Usage: Rscript 02_main_benchmark/17_atac_composition.R   (as a job: loads the split objects and feature files)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(Matrix) })

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
# Whole tissues (dataset = display name); fewest test cells a cell type needs for a within-cell-type score
TISSUES <- INTERNAL_TISSUE_DATASETS
MIN_TEST <- 30
# Expression/accessibility quadrants, in display order
QUADRANTS <- c("High expression, high accessibility", "High expression, low accessibility",
               "Low expression, high accessibility", "Low expression, low accessibility")

# Spearman; NA with fewer than 3 values or a constant vector
spearman <- function(x, y) if (length(x) >= 3 && sd(x) > 0 && sd(y) > 0) cor(x, y, method = "spearman") else NA_real_

per_gene <- list(); within <- list()
# Whole tissues with a complete ATAC-only run
complete_atac <- read.csv(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "targets1000_complete_contexts.csv")) %>%
  dplyr::filter(Arm == "ATAC-only") %>% dplyr::pull(Dataset)
for (ds in names(TISSUES)) {
  message(ds)
  # Tissues whose ATAC-only run is not complete yet (script 02_main_benchmark/01_targets_preliminary.R) are skipped
  if (!ds %in% complete_atac) { message("  skipped: ATAC-only run not complete"); next }
  md <- readRDS(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/splits", ds, paste0(ds, "_seurat_obj_with_splits.rds")))@meta.data
  # Cell-type column: celltype, or cell_type; unlabelled cells count as no cell type
  labels <- setNames(as.character(if ("celltype" %in% names(md)) md$celltype else md$cell_type), rownames(md))
  labels[labels %in% UNLABELLED] <- NA
  # ATAC-only per-gene result folder of the tissue (peaks, default parameters) and its genes
  model_dir <- Sys.glob(file.path(T1000_ROOT, "scATAC_only/results/models/LINEAR_AND_TREE_BASED", ds, "lsi/k20/w250kb/*/peak_approach/HVG"))[1]
  genes <- unique(read_metrics(file.path(model_dir, "aggregated_metrics.csv"))$Gene)
  # Mean accessibility of each gene's window peaks and number of peaks, training cells
  features <- readRDS(file.path(T1000_ROOT, "scATAC_only/data/processed/features_extracted", ds, "lsi/k20/w250kb/HVG/gene_specific_features.rds"))
  access <- rbindlist(lapply(intersect(genes, names(features)), function(g) {
    X <- features[[g]]$train$X
    data.table(Gene = g, Mean_access = mean(Matrix::rowSums(X) / ncol(X)), N_peaks = ncol(X))
  }))
  rm(features); gc()
  tissue_genes <- list()
  for (g in genes) {
    # Test (observed, random forest) and training (observed) values of the gene, with each cell's cell type
    te <- fread(file.path(model_dir, g, "predictions_test.csv"), select = c("cell", "actual", "RandomForest"))
    tr <- fread(file.path(model_dir, g, "predictions_train.csv"), select = c("cell", "actual"))
    te[, Celltype := labels[cell]]; tr[, Celltype := labels[cell]]
    # Analysis 1: pooled and within each cell type
    w <- te[!is.na(Celltype), .(N_test = .N, Within = spearman(RandomForest, actual)), by = Celltype][N_test >= MIN_TEST & !is.na(Within)]
    if (nrow(w)) within[[length(within) + 1]] <- cbind(Dataset = ds, Gene = g, w)
    # Analysis 2: share of training-target variance between cell-type means
    trl <- tr[!is.na(Celltype)]
    ss_tot <- sum((trl$actual - mean(trl$actual))^2)
    ss_between <- trl[, .(n = .N, m = mean(actual)), by = Celltype][, sum(n * (m - mean(trl$actual))^2)]
    # Gene row: pooled and median within-cell-type Spearman, eta^2, mean training expression, test cells
    tissue_genes[[length(tissue_genes) + 1]] <- data.table(Dataset = ds, Gene = g, Pooled = spearman(te$RandomForest, te$actual),
                                                   Within_median = if (nrow(w)) median(w$Within) else NA_real_,
                                                   N_celltypes = nrow(w), Eta2 = if (ss_tot > 0) ss_between / ss_tot else NA_real_,
                                                   Mean_expr = mean(tr$actual), N_test = nrow(te))
  }
  # Gene rows of the tissue with accessibility and number of peaks
  per_gene[[ds]] <- merge(rbindlist(tissue_genes), access, by = "Gene", all.x = TRUE)
}
# All tissues in one table
genes <- rbindlist(per_gene, fill = TRUE)[, Tissue := factor(TISSUES[Dataset], levels = TISSUES)]
# Quadrants at each tissue's medians of mean expression and mean accessibility
genes[, Quadrant := factor(paste(ifelse(Mean_expr >= median(Mean_expr, na.rm = TRUE), "High", "Low"), "expression,",
                                 ifelse(Mean_access >= median(Mean_access, na.rm = TRUE), "high", "low"), "accessibility"),
                           levels = QUADRANTS), by = Tissue]
# Per gene and cell type within-cell-type scores; both tables saved
within_dt <- rbindlist(within)[, Tissue := factor(TISSUES[Dataset], levels = TISSUES)]
fwrite(genes, file.path(TABLE_DIR, "fig3_composition_per_gene.csv"))
fwrite(within_dt, file.path(TABLE_DIR, "fig3_composition_within_celltype.csv"))

# Analysis 2 tests per tissue: Spearman of pooled Spearman with eta^2, and partial on mean expression and peaks (ranks)
partial <- function(y, x, z) {
  d <- na.omit(data.frame(y = rank(y), x = rank(x), z))
  if (nrow(d) < 10) return(NA_real_)
  z_cols <- d[, setdiff(names(d), c("y", "x")), drop = FALSE]
  z_cols[] <- lapply(z_cols, rank)
  cor(resid(lm(d$y ~ ., data = z_cols)), resid(lm(d$x ~ ., data = z_cols)))
}
# Per tissue: genes, median pooled and within scores, and the two correlations with eta^2
tests <- genes[, .(Genes = .N, Median_pooled = median(Pooled, na.rm = TRUE), Median_within = median(Within_median, na.rm = TRUE),
                   Genes_with_within = sum(!is.na(Within_median)),
                   Rho_eta2 = cor(Pooled, Eta2, method = "spearman", use = "complete.obs"),
                   Partial_rho_eta2 = partial(Pooled, Eta2, data.frame(Mean_expr = Mean_expr, N_peaks = N_peaks))), by = Tissue]
fwrite(tests, file.path(TABLE_DIR, "fig3_composition_tests.csv"))
# Tests and the median pooled score per quadrant in the log
print(tests)
print(genes[, .(Genes = .N, Median_pooled = round(median(Pooled, na.rm = TRUE), 3)), by = .(Tissue, Quadrant)][order(Tissue, Quadrant)])

message("Saved composition analysis")
