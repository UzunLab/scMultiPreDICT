#!/usr/bin/env Rscript
# ============================================================================
# Step 05b: Cross-Dataset XGBoost Generalization (refit mode)
# ============================================================================
# Per gene: aligns the source and external predictors with
# prepare_cross_gene_data() (shared predictor names, source training-column
# order, min-max scaling fitted on the source training split; as 05a), trains
# XGBoost with the settings of 10_xgboost_model.R on the source training split
# (early stopping on the source validation split), and scores the source
# train/validation/test splits and the external splits.
#
# Output: <output-dir>/<gene>/metrics.csv (columns as 05a's metrics.csv),
#         <output-dir>/all_genes_cross_dataset_metrics.csv, processing_status.csv
#
# Example:
#   Rscript combined/R/05b_cross_dataset_xgboost.R \
#     --train-features .../features_extracted/PBMC_10K_D1_NK/pca/k20/hvg1000 \
#     --test-features  .../features_extracted/PBMC_10K_D2_NK/pca/k20/hvg1000 \
#     --train-dataset PBMC_10K_D1_NK --test-dataset PBMC_10K_D2_NK --feature-arm rna_only \
#     --output-dir .../CROSS_DATASET/XGBOOST/PBMC_10K_D1_NK_to_PBMC_10K_D2_NK/pca/rna_only/mode_refit/HVG \
#     --gene-set HVG --external-splits test --cores 8
# ============================================================================

# Folder of this script, taken from the --file= argument
get_script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  dirname(normalizePath(f[1]))
}
# Load the shared cross-dataset helpers and the libraries
source(file.path(get_script_dir(), "utils", "cross_dataset_utils.R"))
suppressPackageStartupMessages({ library(xgboost); library(parallel) })

# Parse the command-line options and stop if a required one is missing
opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
for (req in c("train_features", "test_features", "train_dataset", "test_dataset", "feature_arm", "output_dir")) {
  if (is.null(opts[[req]])) stop(sprintf("--%s is required", gsub("_", "-", req)))
}
# Gene set, external splits, cores, seed and output folder
GENE_SET <- opts$gene_set %||% "HVG"
EXTERNAL_SPLITS <- parse_split_list(opts$external_splits, default = "test")
CORES <- parse_int(opts$cores, 1L)
SEED <- parse_int(opts$seed, 123L)
OUT <- opts$output_dir
# Settings of the internal XGBoost runs (10_xgboost_model.R defaults, no tuning)
XGB <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 6L, subsample = 0.8, colsample_bytree = 0.8,
            min_child_weight = 1, gamma = 0, alpha = 0, lambda = 1, nthread = 1L)
XGB_NROUNDS <- 500L
XGB_EARLY_STOPPING_ROUNDS <- 20L

# Never overwrite: stop when the output folder already holds results
if (dir.exists(OUT) && length(list.files(OUT))) stop(OUT, " is not empty; move it before rerunning")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Load the per-gene features of both datasets
train_features <- load_gene_features(opts$train_features, GENE_SET)
test_features <- load_gene_features(opts$test_features, GENE_SET)
# Target genes present in both datasets, optionally limited by --genes
genes <- sort(intersect(names(train_features), names(test_features)))
if (!is.null(opts$genes)) genes <- intersect(genes, trimws(strsplit(opts$genes, ",")[[1]]))
# Print the run settings
cat(sprintf("%s -> %s | %s | %d genes | external splits: %s | cores: %d\n", opts$train_dataset, opts$test_dataset,
            opts$feature_arm, length(genes), paste(EXTERNAL_SPLITS, collapse = ","), CORES))

# Align, train and score one gene
run_gene <- function(gene) {
  # Shared predictors scaled on the source training split
  prepared <- prepare_cross_gene_data(train_features[[gene]], test_features[[gene]], gene,
                                      opts$train_dataset, opts$test_dataset, external_splits = EXTERNAL_SPLITS)
  # Stop for this gene if the data could not be prepared
  if (!identical(prepared$status, "success")) return(list(gene = gene, status = "failed", error = prepared$error))
  # Evaluation sets
  ev <- prepared$eval_sets
  set.seed(SEED)
  # XGBoost matrices for source training and validation
  dtrain <- xgb.DMatrix(ev$SourceTrain$X, label = ev$SourceTrain$y)
  dval <- xgb.DMatrix(ev$SourceVal$X, label = ev$SourceVal$y)
  # Train with early stopping on the source validation split
  model <- xgb.train(params = XGB, data = dtrain, nrounds = XGB_NROUNDS, watchlist = list(train = dtrain, val = dval),
                     early_stopping_rounds = XGB_EARLY_STOPPING_ROUNDS, verbose = 0)
  # Metric rows for every evaluation set
  m <- do.call(rbind, lapply(ev, function(e) make_metric_row("XGBoost", e, as.numeric(predict(model, e$X)))))
  # Gene, dataset, feature and best-iteration columns
  m <- cbind(m, Gene = gene, GeneSet = GENE_SET, TrainDataset = opts$train_dataset, TestDataset = opts$test_dataset,
             FeatureArm = opts$feature_arm, ModelMode = "refit", N_Common_Features = prepared$n_common_features,
             N_Source_Features = prepared$n_source_features, N_External_Features = prepared$n_external_features,
             Best_Iteration = as.integer(model$best_iteration %||% NA))
  # Save the per-gene metrics
  dir.create(file.path(OUT, gene), showWarnings = FALSE)
  utils::write.csv(m, file.path(OUT, gene, "metrics.csv"), row.names = FALSE)
  # Return the status and metrics
  list(gene = gene, status = "success", error = "", metrics = m)
}

# Run all genes in parallel; record a failure if an error occurs
t0 <- Sys.time()
res <- mclapply(genes, function(g) tryCatch(run_gene(g), error = function(e) list(gene = g, status = "failed", error = conditionMessage(e))),
                mc.cores = CORES)
# Status table of all genes
status <- data.frame(Gene = vapply(res, `[[`, "", "gene"), Status = vapply(res, `[[`, "", "status"),
                     Error = vapply(res, function(r) r$error %||% "", ""))
# Save the status table
utils::write.csv(status, file.path(OUT, "processing_status.csv"), row.names = FALSE)
# Genes that succeeded
ok <- Filter(function(r) identical(r$status, "success"), res)
# Save the combined metrics and print median Spearman per split
if (length(ok)) {
  allm <- do.call(rbind, lapply(ok, `[[`, "metrics"))
  utils::write.csv(allm, file.path(OUT, "all_genes_cross_dataset_metrics.csv"), row.names = FALSE)
  print(aggregate(Spearman ~ Split, allm, median))
}
# Print the gene count and runtime
cat(sprintf("Done: %d/%d genes in %.0f s\n", length(ok), length(genes), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
