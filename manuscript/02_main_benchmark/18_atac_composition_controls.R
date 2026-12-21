# Table for Figure 3d: controls for the composition analysis of whole-tissue ATAC-only predictability
# (02_main_benchmark/17_atac_composition.R), five whole tissues, called peaks, random forest:
#   Cell-type mean baseline  each test cell predicted by its cell type's mean training target; pooled test Spearman per
#                            gene (a diagnostic: the cell types are RNA-based annotations, not an ATAC-only predictor)
#   Covariates               detection rate (% of training cells with RNA counts of the target), variance and mean of the
#                            training target, number of window peaks; partial Spearman of pooled test Spearman with eta^2
#                            on all of them
# Inputs: tables/main/fig3_composition_per_gene.csv (02_main_benchmark/17_atac_composition.R), the tissue split objects (cell types, RNA
#         counts), feature files (training and test cells, targets)
# Outputs: tables/main/fig3_composition_controls_per_gene.csv, fig3_composition_controls_tests.csv (read by 06_fig3_atac_only.R)
# Usage: Rscript 02_main_benchmark/18_atac_composition_controls.R   (as a job: loads the split objects and feature files)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(Matrix) })

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
# Whole tissues (dataset = display name)
TISSUES <- INTERNAL_TISSUE_DATASETS
# Spearman; NA with fewer than 3 values or a constant vector
spearman <- function(x, y) if (length(x) >= 3 && sd(x) > 0 && sd(y) > 0) cor(x, y, method = "spearman") else NA_real_

# Per-gene composition table of 17_atac_composition.R
composition <- fread(file.path(TABLE_DIR, "fig3_composition_per_gene.csv"))
results <- list()
# Whole tissues with a complete ATAC-only run
complete_atac <- read.csv(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "targets1000_complete_contexts.csv")) %>%
  dplyr::filter(Arm == "ATAC-only") %>% dplyr::pull(Dataset)
for (ds in names(TISSUES)) {
  message(ds, " ", Sys.time())
  # Tissues whose ATAC-only run is not complete yet (script 02_main_benchmark/01_targets_preliminary.R) are skipped
  if (!ds %in% complete_atac) { message("  skipped: ATAC-only run not complete"); next }
  # Split object of the tissue: cell metadata and RNA counts (object freed after use)
  obj <- readRDS(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/splits", ds, paste0(ds, "_seurat_obj_with_splits.rds")))
  md <- obj@meta.data
  # Cell-type column: celltype, or cell_type; unlabelled cells count as no cell type
  labels <- setNames(as.character(if ("celltype" %in% names(md)) md$celltype else md$cell_type), rownames(md))
  labels[labels %in% UNLABELLED] <- NA
  counts <- obj[["RNA"]]$counts
  rm(obj); gc()
  # ATAC-only feature file of the tissue (training and test cells and targets per gene); genes in the composition table
  features <- readRDS(file.path(T1000_ROOT, "scATAC_only/data/processed/features_extracted", ds, "lsi/k20/w250kb/HVG/gene_specific_features.rds"))
  genes <- intersect(composition[Dataset == ds, Gene], names(features))
  # Detection rate of the targets in the training cells (raw RNA counts)
  train_cells <- features[[genes[1]]]$train$cells
  in_counts <- intersect(genes, rownames(counts))
  detection <- setNames(100 * Matrix::rowMeans(counts[in_counts, train_cells, drop = FALSE] > 0), in_counts)
  rm(counts); gc()
  # Per gene: baseline Spearman, training target variance and detection rate
  results[[ds]] <- rbindlist(lapply(genes, function(g) {
    f <- features[[g]]
    ct_tr <- labels[f$train$cells]; ct_te <- labels[f$test$cells]
    # Cell-type mean baseline (training means; a cell type absent from training gets the overall training mean)
    means <- tapply(f$train$y, ct_tr, mean)
    base <- ifelse(is.na(means[ct_te]), mean(f$train$y), means[ct_te])
    data.table(Dataset = ds, Gene = g, Celltype_mean_baseline = spearman(base, f$test$y), Target_variance = var(f$train$y),
               Detection_pct = unname(detection[g]))
  }))
  rm(features); gc()
}
# Composition table with the control columns added
controls <- merge(composition, rbindlist(results), by = c("Dataset", "Gene"), all.x = TRUE)
controls[, Tissue := factor(TISSUES[Dataset], levels = TISSUES)]
fwrite(controls, file.path(TABLE_DIR, "fig3_composition_controls_per_gene.csv"))

# Partial Spearman of pooled Spearman with eta^2 on the covariates (ranks, linear residuals)
partial <- function(y, x, z) {
  d <- na.omit(data.frame(y = y, x = x, z))
  if (nrow(d) < 10) return(NA_real_)
  d[] <- lapply(d, rank)
  z_cols <- d[, setdiff(names(d), c("y", "x")), drop = FALSE]
  cor(resid(lm(d$y ~ ., data = z_cols)), resid(lm(d$x ~ ., data = z_cols)))
}
# Per tissue: medians of the scores and baseline, Spearman with eta^2 and the partial on all covariates
tests <- controls[, .(Genes = .N, Median_pooled = median(Pooled, na.rm = TRUE), Median_within = median(Within_median, na.rm = TRUE),
                      Median_celltype_mean_baseline = median(Celltype_mean_baseline, na.rm = TRUE),
                      Rho_eta2 = cor(Pooled, Eta2, method = "spearman", use = "complete.obs"),
                      Partial_rho_eta2_all_covariates = partial(Pooled, Eta2, data.frame(Mean_expr, Detection_pct, Target_variance, N_peaks))),
                  by = Tissue]
fwrite(tests, file.path(TABLE_DIR, "fig3_composition_controls_tests.csv"))
print(tests)
message("Saved composition controls")
