# ============================================================================
# Step 10: Gene Expression Prediction - XGBoost
# ============================================================================
# Standalone addition to the pipeline, following the same pattern as the
# SHAP scripts (07-09) and the cross-dataset variants (05a/06a): a new
# script rather than an edit to 05_linear_tree_models.R, so the existing
# OLS/Ridge/Lasso/ElasticNet/RandomForest step is untouched.
#
# Trains one model (gradient-boosted trees via xgboost) per gene, on the
# SAME gene-specific feature matrices Step_040 already produced — so results
# are directly comparable to 05's output (same metrics.csv / predictions_*.csv
# schema, just one model column instead of five).
#
# Input:  Gene-specific features from Step_040 (same feature files 05 reads)
# Output: models/XGBOOST/<sample>/... — metrics, predictions, feature
#         importance, and (optionally) the fitted model, mirroring 05's
#         per-gene output layout under its own directory tree so it never
#         collides with 05's output.
#
# Usage:
#   export SCMULTIPREDICT_CONFIG=/path/to/your/config.R
#   Rscript combined/R/10_xgboost_model.R
#
# Optional config.R overrides (all have defaults if omitted, same convention
# as GENES_PER_BATCH / RF_NUM_THREADS in the existing pipeline):
#   XGB_NROUNDS               Max boosting rounds                (default: 500)
#   XGB_MAX_DEPTH              Max tree depth                     (default: 6)
#   XGB_ETA                    Learning rate                      (default: 0.05)
#   XGB_SUBSAMPLE               Row subsample ratio                (default: 0.8)
#   XGB_COLSAMPLE_BYTREE        Column subsample ratio per tree    (default: 0.8)
#   XGB_MIN_CHILD_WEIGHT        Min sum of instance weight in leaf (default: 1)
#   XGB_GAMMA                   Min loss reduction for a split     (default: 0)
#   XGB_ALPHA                   L1 regularization                  (default: 0)
#   XGB_LAMBDA                  L2 regularization                  (default: 1)
#   XGB_EARLY_STOPPING_ROUNDS   Rounds w/o val improvement to stop (default: 20)
#   XGB_NUM_THREADS             Threads per model (per-gene work is already
#                                parallelized across genes, so this should
#                                usually stay 1 — same reasoning as RF_NUM_THREADS)
# ============================================================================

# ----------------------------------------------------------------------------
# Locate + source config.R (identical boilerplate to every other step script)
# ----------------------------------------------------------------------------
# Folder of this script, taken from the --file= argument ("." if not run with Rscript)
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  return(".")
}
script_dir <- get_script_dir()

# Path given in SCMULTIPREDICT_CONFIG (empty if not set)
env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
# Use the external config if one was given, else the config next to this script
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) {
    config_path <- "config_template.R"
  }
}

# Stop if no config file was found
if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

# Load the config settings
cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Possible locations of the shared resource monitor helper
resource_monitor_candidates <- c(
  file.path(script_dir, "..", "shared", "R", "resource_monitor.R"),
  file.path(script_dir, "..", "..", "shared", "R", "resource_monitor.R"),
  file.path(getwd(), "shared", "R", "resource_monitor.R"),
  file.path(getwd(), "..", "shared", "R", "resource_monitor.R")
)
# Keep the first location that exists
resource_monitor_candidates <- normalizePath(resource_monitor_candidates, mustWork = FALSE)
resource_monitor_path <- resource_monitor_candidates[file.exists(resource_monitor_candidates)][1]
# Load the helper or stop if it is missing
if (!is.na(resource_monitor_path) && file.exists(resource_monitor_path)) {
  source(resource_monitor_path)
} else {
  stop("Resource monitor helper not found. Checked: ", paste(resource_monitor_candidates, collapse = "; "))
}

# ============================================================================
# LOAD REQUIRED LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(xgboost)
  library(dplyr)
  library(Matrix)
  library(parallel)
  library(doParallel)
})

create_output_directories()  # standard dirs from config.R (harmless no-op for ones that already exist)

# ============================================================================
# PARAMETERS
# ============================================================================
# Gene set from the config
GENE_SET <- as.character(MODEL_GENE_SET)
# Gene set override from SCMULTIPREDICT_GENE_SET, if set
gene_set_override <- trimws(Sys.getenv("SCMULTIPREDICT_GENE_SET", unset = ""))
if (nzchar(gene_set_override)) {
  # Map aliases to HVG, Random_genes or both
  normalized_override <- switch(
    tolower(gene_set_override),
    "hvg" = "HVG",
    "random" = "Random_genes",
    "random_genes" = "Random_genes",
    "both" = "both",
    gene_set_override
  )
  # Stop if the label is not path-safe
  if (!identical(normalized_override, "both") &&
      !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", normalized_override)) {
    stop("Invalid SCMULTIPREDICT_GENE_SET: ", gene_set_override,
         ". Use 'both' or a path-safe target-set label.", call. = FALSE)
  }
  GENE_SET <- normalized_override
  cat(sprintf("[INFO] Overriding MODEL_GENE_SET with SCMULTIPREDICT_GENE_SET=%s\n", GENE_SET))
}
# Seed and whether to save trained models (default TRUE)
RANDOM_SEED <- SEED_MODEL
SAVE_TRAINED_MODELS <- if (exists("SAVE_TRAINED_MODELS", inherits = TRUE)) {
  isTRUE(get("SAVE_TRAINED_MODELS", inherits = TRUE))
} else {
  TRUE
}

# XGBoost hyperparameters — optional in config.R, sensible defaults otherwise
# Config value if defined, else the default
opt <- function(name, default) if (exists(name, inherits = TRUE)) get(name, inherits = TRUE) else default
XGB_NROUNDS             <- as.integer(opt("XGB_NROUNDS", 500L))
XGB_MAX_DEPTH           <- as.integer(opt("XGB_MAX_DEPTH", 6L))
XGB_ETA                 <- as.numeric(opt("XGB_ETA", 0.05))
XGB_SUBSAMPLE           <- as.numeric(opt("XGB_SUBSAMPLE", 0.8))
XGB_COLSAMPLE_BYTREE    <- as.numeric(opt("XGB_COLSAMPLE_BYTREE", 0.8))
XGB_MIN_CHILD_WEIGHT    <- as.numeric(opt("XGB_MIN_CHILD_WEIGHT", 1))
XGB_GAMMA               <- as.numeric(opt("XGB_GAMMA", 0))
XGB_ALPHA               <- as.numeric(opt("XGB_ALPHA", 0))
XGB_LAMBDA              <- as.numeric(opt("XGB_LAMBDA", 1))
XGB_EARLY_STOPPING_ROUNDS <- as.integer(opt("XGB_EARLY_STOPPING_ROUNDS", 20L))
XGB_NUM_THREADS         <- as.integer(opt("XGB_NUM_THREADS", if (exists("RF_NUM_THREADS", inherits = TRUE)) RF_NUM_THREADS else 1L))

# Optional global validation tuning. Candidate configurations are evaluated on
# representative genes, then one configuration is locked for all final models.
# Tuning on or off, number of configurations and genes, seed and rounds
XGB_TUNE <- isTRUE(opt("XGB_TUNE", FALSE))
XGB_TUNE_N_CONFIGS <- max(1L, as.integer(opt("XGB_TUNE_N_CONFIGS", 20L)))
XGB_TUNE_GENES_PER_SET <- max(1L, as.integer(opt("XGB_TUNE_GENES_PER_SET", 5L)))
XGB_TUNE_SEED <- as.integer(opt("XGB_TUNE_SEED", RANDOM_SEED))
XGB_TUNE_NROUNDS <- max(1L, as.integer(opt("XGB_TUNE_NROUNDS", 2000L)))
XGB_TUNE_EARLY_STOPPING_ROUNDS <- max(1L, as.integer(opt("XGB_TUNE_EARLY_STOPPING_ROUNDS", 50L)))
# Values tried for each hyperparameter
XGB_TUNE_MAX_DEPTH_VALUES <- as.integer(opt("XGB_TUNE_MAX_DEPTH_VALUES", c(2L, 3L, 4L, 6L)))
XGB_TUNE_ETA_VALUES <- as.numeric(opt("XGB_TUNE_ETA_VALUES", c(0.01, 0.03, 0.05, 0.1)))
XGB_TUNE_MIN_CHILD_WEIGHT_VALUES <- as.numeric(opt("XGB_TUNE_MIN_CHILD_WEIGHT_VALUES", c(1, 5, 10)))
XGB_TUNE_SUBSAMPLE_VALUES <- as.numeric(opt("XGB_TUNE_SUBSAMPLE_VALUES", c(0.6, 0.8, 1.0)))
XGB_TUNE_COLSAMPLE_BYTREE_VALUES <- as.numeric(opt("XGB_TUNE_COLSAMPLE_BYTREE_VALUES", c(0.5, 0.8, 1.0)))
XGB_TUNE_GAMMA_VALUES <- as.numeric(opt("XGB_TUNE_GAMMA_VALUES", c(0, 0.1, 1)))
XGB_TUNE_ALPHA_VALUES <- as.numeric(opt("XGB_TUNE_ALPHA_VALUES", c(0, 0.1, 1)))
XGB_TUNE_LAMBDA_VALUES <- as.numeric(opt("XGB_TUNE_LAMBDA_VALUES", c(1, 5, 10)))

# Worker count: Slurm, else N_CORES, else detected cores, capped at MAX_CORES_TRAINING
resolve_training_cores <- function() {
  slurm_cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA)))
  configured_cores <- if (exists("N_CORES", inherits = TRUE)) {
    suppressWarnings(as.integer(N_CORES))
  } else {
    NA_integer_
  }
  detected_cores <- suppressWarnings(as.integer(parallel::detectCores()))
  requested_cores <- if (!is.na(slurm_cores) && slurm_cores > 0L) {
    slurm_cores
  } else if (!is.na(configured_cores) && configured_cores > 0L) {
    configured_cores
  } else if (!is.na(detected_cores) && detected_cores > 0L) {
    detected_cores
  } else {
    1L
  }

  # Cap from MAX_CORES_TRAINING if set
  max_cores <- if (exists("MAX_CORES_TRAINING", inherits = TRUE)) {
    suppressWarnings(as.integer(MAX_CORES_TRAINING))
  } else {
    requested_cores
  }
  if (is.na(max_cores) || max_cores < 1L) max_cores <- requested_cores
  max(1L, min(requested_cores, max_cores))
}
# Number of parallel workers
NUM_CORES <- resolve_training_cores()

# Genes per parallel batch (default 20)
GENES_PER_BATCH <- if (exists("GENES_PER_BATCH", inherits = TRUE)) {
  max(1L, as.integer(GENES_PER_BATCH))
} else {
  20L
}

# Set the seed
set.seed(RANDOM_SEED)

# Print the run settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 100: Model Training (XGBoost)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", SAMPLE_NAME))
cat(sprintf("  Gene set to process: %s\n", GENE_SET))
cat(sprintf("  Random seed: %d\n", RANDOM_SEED))
cat(sprintf("  XGBoost: nrounds=%d max_depth=%d eta=%g subsample=%g colsample_bytree=%g child=%g gamma=%g alpha=%g lambda=%g early_stop=%d\n",
            XGB_NROUNDS, XGB_MAX_DEPTH, XGB_ETA, XGB_SUBSAMPLE, XGB_COLSAMPLE_BYTREE,
            XGB_MIN_CHILD_WEIGHT, XGB_GAMMA, XGB_ALPHA, XGB_LAMBDA, XGB_EARLY_STOPPING_ROUNDS))
cat(sprintf("  Global validation tuning: %s\n", if (XGB_TUNE) "enabled" else "disabled"))
cat(sprintf("  Parallel cores: %d | Genes per batch: %d | Threads per model: %d\n",
            NUM_CORES, GENES_PER_BATCH, XGB_NUM_THREADS))
cat(sprintf("  Save trained models: %s\n", if (SAVE_TRAINED_MODELS) "yes" else "no"))

# ============================================================================
# HELPER FUNCTIONS (identical to 05_linear_tree_models.R, duplicated here
# deliberately — this script is meant to stand alone, same convention as
# 05a_cross_dataset_linear_tree_models.R)
# ============================================================================
# Min-max scaling with given mins and ranges; zero-variance columns set to 0
scale_mm <- function(M, mn, rg, zv = integer(0)) {
  M <- as.matrix(M)
  M <- sweep(M, 2, mn, "-")
  M <- sweep(M, 2, rg, "/")
  if (length(zv)) M[, zv] <- 0
  return(M)
}
# RMSE, R², Spearman and Pearson
rmse <- function(y, p) sqrt(mean((y - p)^2, na.rm = TRUE))
r2 <- function(y, p) {
  ss_res <- sum((y - p)^2, na.rm = TRUE)
  ss_tot <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
  return(1 - ss_res / ss_tot)
}
sp <- function(y, p) suppressWarnings(stats::cor(y, p, method = "spearman", use = "complete.obs"))
pe <- function(y, p) suppressWarnings(stats::cor(y, p, method = "pearson", use = "complete.obs"))
# Best boosting round of a model (1-based; NA if unknown)
get_best_iteration <- function(model) {
  direct_value <- model$best_iteration
  if (!is.null(direct_value) && length(direct_value) == 1L && is.finite(direct_value)) {
    return(as.integer(direct_value))
  }
  attribute_value <- suppressWarnings(as.integer(xgboost::xgb.attr(model, "best_iteration")))
  if (length(attribute_value) == 1L && !is.na(attribute_value)) {
    # Booster attributes use zero-based indexing; report an R-style round.
    return(attribute_value + 1L)
  }
  NA_integer_
}

# ============================================================================
# GLOBAL VALIDATION-BASED HYPERPARAMETER TUNING
# ============================================================================
# Median of the finite values (NA if none)
median_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) stats::median(x) else NA_real_
}

# Min-max scaled training and validation data of one gene, without the target gene
prepare_tuning_data <- function(gene_data, gene_name) {
  # Training and validation features and targets
  X_tr <- as.matrix(gene_data$train$X)
  X_va <- as.matrix(gene_data$validation$X)
  y_tr <- as.numeric(gene_data$train$y)
  y_va <- as.numeric(gene_data$validation$y)

  # Stop if a matrix is empty or the splits do not match
  if (nrow(X_tr) == 0L || nrow(X_va) == 0L || ncol(X_tr) == 0L) {
    stop("Empty training or validation matrix")
  }
  if (!identical(colnames(X_tr), colnames(X_va))) {
    stop("Training and validation feature columns differ")
  }
  if (length(y_tr) != nrow(X_tr) || length(y_va) != nrow(X_va)) {
    stop("Predictor and outcome lengths differ")
  }

  # Drop the target gene from the predictors
  keep <- colnames(X_tr) != gene_name
  X_tr <- X_tr[, keep, drop = FALSE]
  X_va <- X_va[, keep, drop = FALSE]
  if (ncol(X_tr) == 0L) stop("No predictors remain after target removal")
  # Stop if any input is not finite
  if (!all(is.finite(X_tr)) || !all(is.finite(X_va)) ||
      !all(is.finite(y_tr)) || !all(is.finite(y_va))) {
    stop("Non-finite tuning inputs")
  }

  # Training min and range; zero ranges set to 1
  mins <- apply(X_tr, 2, min)
  ranges <- apply(X_tr, 2, max) - mins
  zero_var <- !is.finite(ranges) | ranges == 0
  ranges[zero_var] <- 1
  # Min-max scale both splits
  X_tr <- scale_mm(X_tr, mins, ranges, which(zero_var))
  X_va <- scale_mm(X_va, mins, ranges, which(zero_var))
  list(X_train = X_tr, y_train = y_tr, X_val = X_va, y_val = y_va)
}

# Random sample of hyperparameter configurations, always including the config defaults
build_tuning_candidates <- function() {
  # Values tried for each hyperparameter
  value_lists <- list(
    max_depth = unique(XGB_TUNE_MAX_DEPTH_VALUES),
    eta = unique(XGB_TUNE_ETA_VALUES),
    min_child_weight = unique(XGB_TUNE_MIN_CHILD_WEIGHT_VALUES),
    subsample = unique(XGB_TUNE_SUBSAMPLE_VALUES),
    colsample_bytree = unique(XGB_TUNE_COLSAMPLE_BYTREE_VALUES),
    gamma = unique(XGB_TUNE_GAMMA_VALUES),
    alpha = unique(XGB_TUNE_ALPHA_VALUES),
    lambda = unique(XGB_TUNE_LAMBDA_VALUES)
  )
  # Stop if any value list is empty
  if (any(lengths(value_lists) == 0L)) stop("Every XGBoost tuning value list must be non-empty")

  # All combinations plus the default configuration first
  grid <- do.call(expand.grid, c(value_lists, stringsAsFactors = FALSE))
  baseline <- data.frame(
    max_depth = XGB_MAX_DEPTH, eta = XGB_ETA,
    min_child_weight = XGB_MIN_CHILD_WEIGHT, subsample = XGB_SUBSAMPLE,
    colsample_bytree = XGB_COLSAMPLE_BYTREE, gamma = XGB_GAMMA,
    alpha = XGB_ALPHA, lambda = XGB_LAMBDA
  )
  grid <- unique(rbind(baseline, grid))
  # Keep the default and a random sample of the rest
  set.seed(XGB_TUNE_SEED)
  n_keep <- min(XGB_TUNE_N_CONFIGS, nrow(grid))
  selected_rows <- 1L
  if (n_keep > 1L) {
    selected_rows <- c(1L, sample(seq.int(2L, nrow(grid)), n_keep - 1L, replace = FALSE))
  }
  # Number the configurations
  candidates <- grid[selected_rows, , drop = FALSE]
  rownames(candidates) <- NULL
  candidates$Config_ID <- sprintf("config_%03d", seq_len(nrow(candidates)))
  candidates[, c("Config_ID", names(value_lists)), drop = FALSE]
}

# Validation metrics of one configuration on each tuning gene
evaluate_tuning_candidate <- function(candidate, tuning_genes) {
  rows <- vector("list", length(tuning_genes))
  for (i in seq_along(tuning_genes)) {
    gene_info <- tuning_genes[[i]]
    # Train on the training split with early stopping on the validation split; record a failure on error
    rows[[i]] <- tryCatch({
      prepared <- prepare_tuning_data(gene_info$data, gene_info$name)
      dtrain <- xgboost::xgb.DMatrix(prepared$X_train, label = prepared$y_train)
      dval <- xgboost::xgb.DMatrix(prepared$X_val, label = prepared$y_val)
      set.seed(XGB_TUNE_SEED)
      model <- xgboost::xgb.train(
        params = list(
          objective = "reg:squarederror", eta = candidate$eta,
          max_depth = as.integer(candidate$max_depth),
          min_child_weight = candidate$min_child_weight,
          subsample = candidate$subsample, colsample_bytree = candidate$colsample_bytree,
          gamma = candidate$gamma, alpha = candidate$alpha, lambda = candidate$lambda,
          nthread = XGB_NUM_THREADS
        ),
        data = dtrain, nrounds = XGB_TUNE_NROUNDS,
        watchlist = list(train = dtrain, val = dval),
        early_stopping_rounds = XGB_TUNE_EARLY_STOPPING_ROUNDS, verbose = 0
      )
      # Validation predictions and metrics
      pred <- as.numeric(stats::predict(model, prepared$X_val))
      data.frame(
        Config_ID = candidate$Config_ID, Gene = gene_info$name, GeneSet = gene_info$gene_set,
        Status = "success", Error = NA_character_, Val_R2 = r2(prepared$y_val, pred),
        Val_RMSE = rmse(prepared$y_val, pred), Val_Spearman = sp(prepared$y_val, pred),
        Best_Iteration = get_best_iteration(model), stringsAsFactors = FALSE
      )
    }, error = function(e) {
      data.frame(
        Config_ID = candidate$Config_ID, Gene = gene_info$name, GeneSet = gene_info$gene_set,
        Status = "failed", Error = conditionMessage(e), Val_R2 = NA_real_,
        Val_RMSE = NA_real_, Val_Spearman = NA_real_, Best_Iteration = NA_integer_,
        stringsAsFactors = FALSE
      )
    })
  }
  # One table of all tuning genes
  dplyr::bind_rows(rows)
}

# Tune on a random sample of genes per gene set and pick one configuration for all genes
run_global_xgb_tuning <- function(input_dir, gene_sets) {
  tuning_genes <- list()
  # Random sample of genes from each gene set
  for (set_index in seq_along(gene_sets)) {
    gene_set_name <- gene_sets[[set_index]]
    feature_file <- file.path(input_dir, gene_set_name, "gene_specific_features.rds")
    gene_features <- readRDS(feature_file)
    available_names <- sort(names(gene_features))
    if (!length(available_names)) stop("No named genes available for XGBoost tuning in ", gene_set_name)
    set.seed(XGB_TUNE_SEED + set_index - 1L)
    chosen <- sample(available_names, min(XGB_TUNE_GENES_PER_SET, length(available_names)), replace = FALSE)
    for (gene_name in chosen) {
      tuning_genes[[length(tuning_genes) + 1L]] <- list(
        name = gene_name, gene_set = gene_set_name, data = gene_features[[gene_name]]
      )
    }
  }

  # Configurations to try
  candidates <- build_tuning_candidates()
  cat(sprintf("\nXGBoost tuning: %d configurations across %d representative genes\n",
              nrow(candidates), length(tuning_genes)))
  cat("Tuning genes:", paste(vapply(tuning_genes, function(x) paste0(x$gene_set, ":", x$name), character(1)), collapse = ", "), "\n")

  # Evaluate one configuration with one BLAS/OpenMP thread
  evaluate_index <- function(i) {
    Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
    evaluate_tuning_candidate(as.list(candidates[i, , drop = FALSE]), tuning_genes)
  }
  # Run configurations in parallel on Unix, else serially
  indices <- seq_len(nrow(candidates))
  tuning_workers <- min(NUM_CORES, length(indices))
  if (.Platform$OS.type == "unix" && tuning_workers > 1L) {
    details_list <- parallel::mclapply(indices, evaluate_index, mc.cores = tuning_workers, mc.preschedule = TRUE)
  } else {
    details_list <- lapply(indices, evaluate_index)
  }
  # Combine results and add the hyperparameters
  details <- dplyr::bind_rows(details_list)
  details <- dplyr::left_join(details, candidates, by = "Config_ID")

  # Per configuration: success rate and median validation R², Spearman and RMSE, best first
  summary <- details %>%
    group_by(Config_ID, max_depth, eta, min_child_weight, subsample, colsample_bytree, gamma, alpha, lambda) %>%
    summarise(
      N_Genes = n(), N_Success = sum(Status == "success"),
      Success_Rate = mean(Status == "success"),
      Median_Val_R2 = median_finite(Val_R2),
      Positive_R2_Fraction = if (any(is.finite(Val_R2))) mean(Val_R2[is.finite(Val_R2)] > 0) else NA_real_,
      Median_Val_Spearman = median_finite(Val_Spearman),
      Median_Val_RMSE = median_finite(Val_RMSE), .groups = "drop"
    ) %>%
    arrange(desc(Success_Rate), desc(Median_Val_R2), desc(Positive_R2_Fraction),
            desc(Median_Val_Spearman), Median_Val_RMSE)

  # Stop if no configuration gave a finite R²
  if (!nrow(summary) || !any(is.finite(summary$Median_Val_R2))) {
    stop("No XGBoost tuning configuration produced a finite validation R2")
  }
  # Best configuration with a finite median R²
  best <- summary[which(is.finite(summary$Median_Val_R2))[1L], , drop = FALSE]
  cat("Selected XGBoost configuration:\n")
  print(best, width = Inf)
  # Return candidates, per-gene results, summary, best configuration and tuning genes
  list(candidates = candidates, details = details, summary = summary, best = best,
       tuning_genes = data.frame(
         Gene = vapply(tuning_genes, function(x) x$name, character(1)),
         GeneSet = vapply(tuning_genes, function(x) x$gene_set, character(1)),
         stringsAsFactors = FALSE
       ))
}

# ============================================================================
# MAIN TRAINING FUNCTION FOR ONE GENE
# ============================================================================
train_xgboost_for_gene <- function(gene_data, gene_name, gene_set_name, output_base_dir,
                                    save_trained_model = TRUE) {
  # Start the per-gene wall/CPU timer and memory monitor
  gene_timing_start <- proc.time()
  gene_resource_monitor <- scmp_start_resource_monitor()
  gene_resource_stats <- NULL
  # Stop the memory monitor on exit if it was not stopped normally
  on.exit({
    if (is.null(gene_resource_stats)) {
      try(scmp_stop_resource_monitor(gene_resource_monitor), silent = TRUE)
    }
  }, add = TRUE)

  cat(sprintf("\n=== Processing Gene: %s ===\n", gene_name))

  # ---- Extract data ----
  X_tr <- gene_data$train$X;      y_tr <- gene_data$train$y;      cells_tr <- gene_data$train$cells
  X_va <- gene_data$validation$X; y_va <- gene_data$validation$y; cells_va <- gene_data$validation$cells
  X_te <- gene_data$test$X;       y_te <- gene_data$test$y;       cells_te <- gene_data$test$cells

  # The three splits in one list for checking
  split_inputs <- list(
    train = list(X = X_tr, y = y_tr, cells = cells_tr),
    validation = list(X = X_va, y = y_va, cells = cells_va),
    test = list(X = X_te, y = y_te, cells = cells_te)
  )
  # Stop if training feature names are missing or duplicated
  training_features <- colnames(X_tr)
  if (is.null(training_features) || anyDuplicated(training_features)) {
    stop("Training predictors must have unique, non-missing column names.", call. = FALSE)
  }
  # Stop if any split is empty, has different columns, mismatched lengths or non-finite values
  for (split_name in names(split_inputs)) {
    split_data <- split_inputs[[split_name]]
    if (nrow(split_data$X) == 0L || ncol(split_data$X) == 0L) {
      stop(sprintf("%s predictors are empty for %s.", split_name, gene_name), call. = FALSE)
    }
    if (!identical(colnames(split_data$X), training_features)) {
      stop(sprintf("%s feature columns/order do not match training data for %s.", split_name, gene_name), call. = FALSE)
    }
    if (length(split_data$y) != nrow(split_data$X) || length(split_data$cells) != nrow(split_data$X)) {
      stop(sprintf("%s X/y/cell lengths do not match for %s.", split_name, gene_name), call. = FALSE)
    }
    if (!all(is.finite(as.matrix(split_data$X))) || !all(is.finite(split_data$y))) {
      stop(sprintf("%s predictors or outcomes contain non-finite values for %s.", split_name, gene_name), call. = FALSE)
    }
  }

  # Feature names before target removal
  original_features <- colnames(X_tr)

  # Print the feature and cell counts
  cat(sprintf("  Features: %d peaks + %d HVG features = %d total\n",
              gene_data$n_peaks, gene_data$n_hvg_features, gene_data$n_total_features))
  cat(sprintf("  Train: %d cells, Val: %d cells, Test: %d cells\n",
              nrow(X_tr), nrow(X_va), nrow(X_te)))

  # ---- Remove target gene from predictors, if present (same safety check as Step_050) ----
  # Columns whose name is exactly the target gene
  hvg_feature_names <- colnames(X_tr)
  target_in_features <- hvg_feature_names == gene_name
  if (any(target_in_features)) {
    cat(sprintf("  Target gene '%s' found in predictors - removing it\n", gene_name))
    X_tr <- X_tr[, !target_in_features, drop = FALSE]
    X_va <- X_va[, !target_in_features, drop = FALSE]
    X_te <- X_te[, !target_in_features, drop = FALSE]
    original_features <- original_features[!target_in_features]
  }
  # Stop if no predictor is left
  if (ncol(X_tr) == 0L) {
    stop(sprintf("No predictor features remain after removing target gene '%s'.", gene_name), call. = FALSE)
  }

  # ---- Scale features (trees don't need it, but keeps X comparable/reusable
  #      across model scripts and matches Step_050's preprocessing) ----
  # Per-feature min, max and range on the training cells; zero ranges set to 1
  mins   <- apply(as.matrix(X_tr), 2, min, na.rm = TRUE)
  maxs   <- apply(as.matrix(X_tr), 2, max, na.rm = TRUE)
  ranges <- maxs - mins
  zerov  <- which(!is.finite(ranges) | ranges == 0)
  if (length(zerov)) ranges[zerov] <- 1

  # Min-max scale all splits with the training min and range
  X_tr <- scale_mm(X_tr, mins, ranges, zerov)
  X_va <- scale_mm(X_va, mins, ranges, zerov)
  X_te <- scale_mm(X_te, mins, ranges, zerov)

  # Restore the cell IDs as row names
  rownames(X_tr) <- cells_tr
  rownames(X_va) <- cells_va
  rownames(X_te) <- cells_te

  # ---- Train ----
  cat("  -> Training XGBoost... ")
  # Seed for this gene's fit
  set.seed(RANDOM_SEED)

  # Train with early stopping on the validation split; stop for this gene if it fails
  xgb_model <- tryCatch({
    dtrain <- xgboost::xgb.DMatrix(data = as.matrix(X_tr), label = y_tr)
    dval   <- xgboost::xgb.DMatrix(data = as.matrix(X_va), label = y_va)

    xgboost::xgb.train(
      params = list(
        objective = "reg:squarederror",
        eta = XGB_ETA,
        max_depth = XGB_MAX_DEPTH,
        subsample = XGB_SUBSAMPLE,
        colsample_bytree = XGB_COLSAMPLE_BYTREE,
        min_child_weight = XGB_MIN_CHILD_WEIGHT,
        gamma = XGB_GAMMA,
        alpha = XGB_ALPHA,
        lambda = XGB_LAMBDA,
        nthread = XGB_NUM_THREADS
      ),
      data = dtrain,
      nrounds = XGB_NROUNDS,
      watchlist = list(train = dtrain, val = dval),
      early_stopping_rounds = XGB_EARLY_STOPPING_ROUNDS,
      verbose = 0
    )
  }, error = function(e) {
    cat(sprintf("FAILED: %s\n", conditionMessage(e)))
    stop(sprintf("XGBoost training failed for %s: %s", gene_name, conditionMessage(e)), call. = FALSE)
  })
  # Best boosting round
  best_iteration <- get_best_iteration(xgb_model)
  cat(sprintf("done (best_iteration=%s)\n", if (is.na(best_iteration)) "unknown" else best_iteration))

  # ---- Predict ----
  # Predictions for each split (NA if no model)
  make_preds <- function(model_obj) {
    if (is.null(model_obj)) {
      return(list(train = rep(NA_real_, nrow(X_tr)), val = rep(NA_real_, nrow(X_va)), test = rep(NA_real_, nrow(X_te))))
    }
    list(
      train = as.numeric(stats::predict(model_obj, as.matrix(X_tr))),
      val   = as.numeric(stats::predict(model_obj, as.matrix(X_va))),
      test  = as.numeric(stats::predict(model_obj, as.matrix(X_te)))
    )
  }
  preds <- make_preds(xgb_model)

  # ---- Metrics (same schema as Step_050's metrics.csv, one model row per split) ----
  # RMSE, R², Pearson and Spearman for each split
  all_metrics <- dplyr::bind_rows(
    data.frame(Model = "XGBoost", Split = "Train", RMSE = rmse(y_tr, preds$train), R2 = r2(y_tr, preds$train), Pearson = pe(y_tr, preds$train), Spearman = sp(y_tr, preds$train)),
    data.frame(Model = "XGBoost", Split = "Val",   RMSE = rmse(y_va, preds$val),   R2 = r2(y_va, preds$val),   Pearson = pe(y_va, preds$val),   Spearman = sp(y_va, preds$val)),
    data.frame(Model = "XGBoost", Split = "Test",  RMSE = rmse(y_te, preds$test),  R2 = r2(y_te, preds$test),  Pearson = pe(y_te, preds$test),  Spearman = sp(y_te, preds$test))
  )
  # Feature, peak and HVG counts
  n_features_used <- ncol(X_tr)
  peak_names <- if (is.null(gene_data$peak_names)) character(0) else gene_data$peak_names
  n_peaks_used <- sum(colnames(X_tr) %in% peak_names)
  # Gene, gene set, feature count and best-iteration columns
  all_metrics$Gene <- gene_name
  all_metrics$GeneSet <- gene_set_name
  all_metrics$N_Features <- n_features_used
  all_metrics$N_Peaks <- n_peaks_used
  all_metrics$N_HVG <- n_features_used - n_peaks_used
  all_metrics$Best_Iteration <- best_iteration

  # ---- Feature importance ----
  # Gain, cover and frequency per feature (NA if it cannot be extracted)
  if (!is.null(xgb_model)) {
    xgb_importance <- tryCatch(
      as.data.frame(xgboost::xgb.importance(feature_names = colnames(X_tr), model = xgb_model)),
      error = function(e) {
        warning(sprintf(
          "Could not extract XGBoost feature importance for %s: %s",
          gene_name, conditionMessage(e)
        ))
        data.frame(
          Feature = colnames(X_tr), Gain = NA_real_, Cover = NA_real_,
          Frequency = NA_real_, stringsAsFactors = FALSE
        )
      }
    )
    # Feature name before scaling for each importance row
    xgb_importance$Original_Feature <- original_features[match(xgb_importance$Feature, colnames(X_tr))]
  } else {
    xgb_importance <- data.frame(Feature = character(0), Gain = numeric(0), Cover = numeric(0), Frequency = numeric(0), Original_Feature = character(0))
  }

  # ---- Save outputs (same file names/layout as Step_050, one model instead of five) ----
  # Per-gene output folder
  gene_output_dir <- file.path(output_base_dir, gene_name)
  dir.create(gene_output_dir, showWarnings = FALSE, recursive = TRUE)

  # Per-gene metrics
  utils::write.csv(all_metrics, file.path(gene_output_dir, "metrics.csv"), row.names = FALSE)
  # Elapsed time and peak memory for this gene
  timing_elapsed <- proc.time() - gene_timing_start
  gene_resource_stats <- scmp_stop_resource_monitor(gene_resource_monitor)
  # One-row table of time and memory use
  resource_usage <- data.frame(
    Sample = SAMPLE_NAME,
    Gene = gene_name,
    GeneSet = gene_set_name,
    Model = "XGBoost",
    Timing_Scope = "train_predict_save",
    Wall_Seconds = unname(timing_elapsed[["elapsed"]]),
    User_CPU_Seconds = unname(timing_elapsed[["user.self"]]),
    System_CPU_Seconds = unname(timing_elapsed[["sys.self"]]),
    Max_RSS_MB = gene_resource_stats$Max_RSS_MB,
    Peak_CUDA_Allocated_MB = NA_real_,
    Feature_Type = "Combined",
    N_Features = n_features_used,
    N_Train = nrow(X_tr),
    N_Validation = nrow(X_va),
    N_Test = nrow(X_te),
    Recorded_At = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  # Save the resource use
  utils::write.csv(resource_usage, file.path(gene_output_dir, "model_resource_usage.csv"), row.names = FALSE)

  # Actual and predicted values per cell for each split
  utils::write.csv(
    data.frame(Cell_ID = cells_tr, Actual = y_tr, XGBoost = preds$train),
    file.path(gene_output_dir, "predictions_train.csv"), row.names = FALSE
  )
  utils::write.csv(
    data.frame(Cell_ID = cells_va, Actual = y_va, XGBoost = preds$val),
    file.path(gene_output_dir, "predictions_val.csv"), row.names = FALSE
  )
  utils::write.csv(
    data.frame(Cell_ID = cells_te, Actual = y_te, XGBoost = preds$test),
    file.path(gene_output_dir, "predictions_test.csv"), row.names = FALSE
  )
  # Save the feature importance
  utils::write.csv(xgb_importance, file.path(gene_output_dir, "xgb_importance.csv"), row.names = FALSE)

  # Save the model and its settings and preprocessing if asked
  if (isTRUE(save_trained_model) && !is.null(xgb_model)) {
    # xgb.Booster objects hold an external pointer that doesn't survive plain
    # saveRDS() reliably across R sessions — xgboost's own save/load format
    # (xgb.save/xgb.load) is the version-safe way to persist the model itself.
    # Preprocessing (needed to reproduce the same feature scaling at inference
    # time) is saved alongside as a plain RDS.
    xgboost::xgb.save(xgb_model, file.path(gene_output_dir, "xgboost_model.ubj"))
    saveRDS(
      list(
        metadata = list(
          sample_name = SAMPLE_NAME, gene_name = gene_name, gene_set = gene_set_name,
          saved_at = Sys.time(), random_seed = RANDOM_SEED,
          best_iteration = best_iteration,
          hyperparameters = list(
            nrounds = XGB_NROUNDS, max_depth = XGB_MAX_DEPTH, eta = XGB_ETA,
            subsample = XGB_SUBSAMPLE, colsample_bytree = XGB_COLSAMPLE_BYTREE,
            min_child_weight = XGB_MIN_CHILD_WEIGHT, gamma = XGB_GAMMA,
            alpha = XGB_ALPHA, lambda = XGB_LAMBDA
          )
        ),
        preprocessing = list(
          feature_names = colnames(X_tr), original_features = original_features,
          mins = mins, ranges = ranges, zero_variance_features = colnames(X_tr)[zerov]
        )
      ),
      file.path(gene_output_dir, "xgboost_model_metadata.rds"),
      compress = "xz"
    )
  }

  # One-row table of gene, data sizes and status
  metadata <- data.frame(
    Gene = gene_name, GeneSet = gene_set_name,
    N_Total_Features = n_features_used, N_Peaks = n_peaks_used,
    N_HVG_Features = n_features_used - n_peaks_used,
    N_Train_Cells = nrow(X_tr), N_Val_Cells = nrow(X_va), N_Test_Cells = nrow(X_te),
    N_Zero_Variance_Features = length(zerov),
    XGBoost_Success = !is.null(xgb_model),
    RandomSeed = RANDOM_SEED, Analysis_Date = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  # Save the metadata
  utils::write.csv(metadata, file.path(gene_output_dir, "analysis_metadata.csv"), row.names = FALSE)

  # Print the output folder and return the status, metrics and metadata
  cat(sprintf("  Saved outputs to: %s\n", gene_output_dir))
  return(list(gene = gene_name, status = "success", metrics = all_metrics, metadata = metadata))
}

# ============================================================================
# BATCHED / PARALLEL EXECUTION ACROSS GENES
# (same PSOCK-batch-with-serial-fallback strategy as Step_050, adapted for
# the single xgboost worker function)
# ============================================================================
# Train all genes in parallel batches; a batch runs serially if its parallel run fails
run_genes_with_fallback <- function(gene_list, gene_set_name, set_output_dir) {
  n_total_genes <- length(gene_list)

  # Run serially with one core
  if (NUM_CORES <= 1) {
    cat("Using serial processing (1 core).\n")
    return(lapply(gene_list, function(gene_info) {
      tryCatch(
        train_xgboost_for_gene(gene_info$data, gene_info$name, gene_set_name, set_output_dir, SAVE_TRAINED_MODELS),
        error = function(e) list(gene = gene_info$name, status = "failed", error = e$message)
      )
    }))
  }

  # Genes per batch, workers and batch count
  genes_per_batch <- min(GENES_PER_BATCH, n_total_genes)
  n_workers <- min(NUM_CORES, genes_per_batch)
  n_batches <- ceiling(n_total_genes / genes_per_batch)

  # Print the batch settings
  cat(sprintf("\nBatch Processing Configuration:\n"))
  cat(sprintf("  Total genes: %d | Genes per batch: %d | Batches: %d | Workers per batch: %d\n",
              n_total_genes, genes_per_batch, n_batches, n_workers))

  # Gene indices of each batch
  batch_indices <- split(1:n_total_genes, ceiling(seq_along(1:n_total_genes) / genes_per_batch))
  # One result slot per gene
  all_results <- vector("list", n_total_genes)
  names(all_results) <- vapply(gene_list, function(gene_info) gene_info$name, character(1))

  # Environment with the functions and settings the workers need
  worker_export_env <- new.env(parent = baseenv())
  worker_export_env$scale_mm <- scale_mm
  worker_export_env$rmse <- rmse
  worker_export_env$r2 <- r2
  worker_export_env$sp <- sp
  worker_export_env$pe <- pe
  worker_export_env$get_best_iteration <- get_best_iteration
  worker_export_env$scmp_current_rss_mb <- scmp_current_rss_mb
  worker_export_env$scmp_start_resource_monitor <- scmp_start_resource_monitor
  worker_export_env$scmp_stop_resource_monitor <- scmp_stop_resource_monitor
  worker_export_env$SAMPLE_NAME <- SAMPLE_NAME
  worker_export_env$RANDOM_SEED <- RANDOM_SEED
  worker_export_env$XGB_NROUNDS <- XGB_NROUNDS
  worker_export_env$XGB_MAX_DEPTH <- XGB_MAX_DEPTH
  worker_export_env$XGB_ETA <- XGB_ETA
  worker_export_env$XGB_SUBSAMPLE <- XGB_SUBSAMPLE
  worker_export_env$XGB_COLSAMPLE_BYTREE <- XGB_COLSAMPLE_BYTREE
  worker_export_env$XGB_MIN_CHILD_WEIGHT <- XGB_MIN_CHILD_WEIGHT
  worker_export_env$XGB_GAMMA <- XGB_GAMMA
  worker_export_env$XGB_ALPHA <- XGB_ALPHA
  worker_export_env$XGB_LAMBDA <- XGB_LAMBDA
  worker_export_env$XGB_EARLY_STOPPING_ROUNDS <- XGB_EARLY_STOPPING_ROUNDS
  worker_export_env$XGB_NUM_THREADS <- XGB_NUM_THREADS
  worker_export_env$train_xgboost_for_gene <- train_xgboost_for_gene
  # Worker function: one thread, load packages, train one gene; record a failure if an error occurs
  worker_export_env$process_wrapper <- function(gene_info, gene_set, output_dir, save_model) {
    Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
    loadNamespace("Matrix"); loadNamespace("xgboost")
    tryCatch(
      train_xgboost_for_gene(gene_info$data, gene_info$name, gene_set, output_dir, save_model),
      error = function(e) list(gene = gene_info$name, status = "failed", error = e$message)
    )
  }
  # Make the exported functions look up names in the worker environment
  for (fn_name in c("scale_mm", "rmse", "r2", "sp", "pe", "get_best_iteration", "scmp_current_rss_mb", "scmp_start_resource_monitor", "scmp_stop_resource_monitor", "train_xgboost_for_gene", "process_wrapper")) {
    environment(worker_export_env[[fn_name]]) <- worker_export_env
  }

  # Run each batch
  for (batch_idx in seq_along(batch_indices)) {
    cat(sprintf("\n--- Batch %d/%d ---\n", batch_idx, n_batches))
    # Genes of this batch and worker count
    batch_genes_idx <- batch_indices[[batch_idx]]
    batch_genes <- gene_list[batch_genes_idx]
    batch_workers <- min(n_workers, length(batch_genes))

    cl <- NULL
    # Run the batch on a PSOCK cluster, logging workers to a file
    batch_results <- tryCatch({
      worker_log_file <- file.path(set_output_dir, sprintf("psock_workers_batch_%03d.log", batch_idx))
      if (file.exists(worker_log_file)) file.remove(worker_log_file)

      cl <- parallel::makeCluster(batch_workers, type = "PSOCK", outfile = worker_log_file, setup_strategy = "sequential")
      results <- parallel::parLapply(
        cl, batch_genes, worker_export_env$process_wrapper,
        gene_set = gene_set_name, output_dir = set_output_dir, save_model = SAVE_TRAINED_MODELS
      )
      try(parallel::stopCluster(cl), silent = TRUE)
      cl <- NULL
      results
    # On error, stop the cluster and run the batch serially
    }, error = function(e) {
      if (!is.null(cl)) { try(parallel::stopCluster(cl), silent = TRUE); cl <- NULL }
      cat(sprintf("WARNING: Parallel execution failed for batch %d (%s). Falling back to serial.\n", batch_idx, conditionMessage(e)))
      lapply(batch_genes, function(gene_info) {
        tryCatch(
          train_xgboost_for_gene(gene_info$data, gene_info$name, gene_set_name, set_output_dir, SAVE_TRAINED_MODELS),
          error = function(e) list(gene = gene_info$name, status = "failed", error = e$message)
        )
      })
    })

    # Store the batch results
    all_results[batch_genes_idx] <- batch_results
    cat(sprintf("Batch %d completed.\n", batch_idx))
  }

  return(all_results)
}

# ============================================================================
# AGGREGATE RESULTS (same shape as Step_050's aggregate_results())
# ============================================================================
aggregate_results <- function(results, output_dir, gene_set_name) {
  cat(sprintf("\n=== Aggregating results for %s ===\n", gene_set_name))
  # Stop if there are no results
  if (length(results) == 0) { cat("No results to aggregate.\n"); return(NULL) }

  # Metrics of the genes that succeeded
  metrics <- dplyr::bind_rows(lapply(results, function(x) if (x$status == "success") x$metrics else NULL))
  # Save metrics and summary when any gene succeeded
  if (nrow(metrics) > 0) {
    utils::write.csv(metrics, file.path(output_dir, "all_genes_combined_metrics.csv"), row.names = FALSE)
    cat(sprintf("  Saved combined metrics for %d genes\n", n_distinct(metrics$Gene)))

    # Median and mean metrics per model and split
    summary <- metrics %>%
      group_by(Model, Split) %>%
      summarise(
        N_Genes = n_distinct(Gene), Median_R2 = median(R2, na.rm = TRUE), Median_RMSE = median(RMSE, na.rm = TRUE),
        Median_Pearson = median(Pearson, na.rm = TRUE), Median_Spearman = median(Spearman, na.rm = TRUE),
        Mean_R2 = mean(R2, na.rm = TRUE), SD_R2 = sd(R2, na.rm = TRUE),
        Mean_RMSE = mean(RMSE, na.rm = TRUE), Mean_Pearson = mean(Pearson, na.rm = TRUE),
        Mean_Spearman = mean(Spearman, na.rm = TRUE), .groups = "drop"
      )
    # Save the summary
    utils::write.csv(summary, file.path(output_dir, "summary_statistics.csv"), row.names = FALSE)

    # Print the test-set summary
    cat("\nPerformance Summary (Test Set, median-based):\n")
    print(summary %>% filter(Split == "Test") %>% select(Model, Split, N_Genes, Median_R2, SD_R2, Median_RMSE, Median_Pearson, Median_Spearman), n = Inf)
  }

  # Status, name and error of each gene
  statuses <- vapply(results, function(x) x$status, character(1))
  genes <- vapply(results, function(x) x$gene, character(1))
  errors <- vapply(results, function(x) {
    if (!is.null(x$error)) as.character(x$error) else NA_character_
  }, character(1))
  # Save the per-gene status
  status_report <- data.frame(
    Gene = genes, Status = statuses, Error = errors, GeneSet = gene_set_name,
    stringsAsFactors = FALSE
  )
  utils::write.csv(status_report, file.path(output_dir, "processing_status.csv"), row.names = FALSE)

  # Print success and failure counts
  n_success <- sum(statuses == "success")
  cat(sprintf("\nProcessing Summary: %d succeeded, %d failed\n", n_success, sum(statuses != "success")))
  return(status_report)
}

# ============================================================================
# MAIN EXECUTION
# ============================================================================
# Feature folder for the arm: the base folder for peaks, else its <feature arm> subfolder if it exists
resolve_feature_input_dir <- function(base_dir, feature_arm = NULL) {
  base_dir <- path.expand(base_dir)
  feature_arm <- if (is.null(feature_arm)) "peak_approach" else trimws(as.character(feature_arm[[1L]]))
  if (!nzchar(feature_arm) || identical(feature_arm, "peak_approach")) return(base_dir)
  if (identical(basename(base_dir), feature_arm)) return(base_dir)
  candidate <- file.path(base_dir, feature_arm)
  if (dir.exists(candidate)) return(candidate)
  base_dir
}

# Feature arm from the config (default peak_approach) and its feature folder
feature_arm <- if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)) as.character(ATAC_FEATURE_APPROACH_LABEL) else "peak_approach"
input_dir <- resolve_feature_input_dir(OUTPUT_FEATURES_DIR, feature_arm)
# Dimensionality reduction folder name
dimred_output_dir <- if (exists("DIMRED_OUTPUT_DIR", inherits = TRUE)) {
  DIMRED_OUTPUT_DIR
} else {
  DIMRED_METHOD_SUFFIX
}

# Own output tree under models/XGBOOST — never collides with Step_050's
# models/LINEAR_AND_TREE_BASED output, same parameter-encoded-path convention
# config_template.R already uses (folder name documents the exact run).
XGB_MODEL_PARAM_DIR <- sprintf(
  "xgb_nrounds%d_depth%d_eta%s_sub%s_col%s_child%s_gamma%s_alpha%s_lambda%s_early%d_seed%d",
  XGB_NROUNDS, XGB_MAX_DEPTH, format(XGB_ETA, trim = TRUE),
  format(XGB_SUBSAMPLE, trim = TRUE), format(XGB_COLSAMPLE_BYTREE, trim = TRUE),
  format(XGB_MIN_CHILD_WEIGHT, trim = TRUE), format(XGB_GAMMA, trim = TRUE),
  format(XGB_ALPHA, trim = TRUE), format(XGB_LAMBDA, trim = TRUE),
  XGB_EARLY_STOPPING_ROUNDS, RANDOM_SEED
)
output_dir <- path.expand(file.path(
  BASE_RESULTS_DIR, "models/XGBOOST", SAMPLE_NAME, dimred_output_dir,
  METACELL_PARAM_DIR, FEATURE_PARAM_DIR, XGB_MODEL_PARAM_DIR, feature_arm
))

cat(sprintf("\nInput directory: %s\n", input_dir))

# Gene sets with a feature file in the input folder
candidate_dirs <- list.dirs(input_dir, recursive = FALSE, full.names = TRUE)
available_gene_sets <- basename(candidate_dirs[
  file.exists(file.path(candidate_dirs, "gene_specific_features.rds"))
])
available_gene_sets <- sort(unique(available_gene_sets))
# Keep all gene sets or only the one set in the config
gene_sets_to_process <- if (identical(GENE_SET, "both")) {
  available_gene_sets
} else {
  intersect(available_gene_sets, GENE_SET)
}

# Stop if no gene set is available
if (length(gene_sets_to_process) == 0) {
  stop("No gene sets found! Please run Step_040 (feature extraction) first.")
}

# With tuning: use the selected configuration for all genes
if (XGB_TUNE) {
  tuning_result <- run_global_xgb_tuning(input_dir, gene_sets_to_process)
  best <- tuning_result$best
  # Hyperparameters of the selected configuration
  XGB_MAX_DEPTH <- as.integer(best$max_depth[[1L]])
  XGB_ETA <- as.numeric(best$eta[[1L]])
  XGB_MIN_CHILD_WEIGHT <- as.numeric(best$min_child_weight[[1L]])
  XGB_SUBSAMPLE <- as.numeric(best$subsample[[1L]])
  XGB_COLSAMPLE_BYTREE <- as.numeric(best$colsample_bytree[[1L]])
  XGB_GAMMA <- as.numeric(best$gamma[[1L]])
  XGB_ALPHA <- as.numeric(best$alpha[[1L]])
  XGB_LAMBDA <- as.numeric(best$lambda[[1L]])
  # Use the tuning rounds and early stopping for the final models
  XGB_NROUNDS <- XGB_TUNE_NROUNDS
  XGB_EARLY_STOPPING_ROUNDS <- XGB_TUNE_EARLY_STOPPING_ROUNDS

  # Output folder named after the selected hyperparameters
  XGB_MODEL_PARAM_DIR <- sprintf(
    "xgb_nrounds%d_depth%d_eta%s_sub%s_col%s_child%s_gamma%s_alpha%s_lambda%s_early%d_seed%d",
    XGB_NROUNDS, XGB_MAX_DEPTH, format(XGB_ETA, trim = TRUE),
    format(XGB_SUBSAMPLE, trim = TRUE), format(XGB_COLSAMPLE_BYTREE, trim = TRUE),
    format(XGB_MIN_CHILD_WEIGHT, trim = TRUE), format(XGB_GAMMA, trim = TRUE),
    format(XGB_ALPHA, trim = TRUE), format(XGB_LAMBDA, trim = TRUE),
    XGB_EARLY_STOPPING_ROUNDS, RANDOM_SEED
  )
  output_dir <- path.expand(file.path(
    BASE_RESULTS_DIR, "models/XGBOOST", SAMPLE_NAME, dimred_output_dir,
    METACELL_PARAM_DIR, FEATURE_PARAM_DIR, XGB_MODEL_PARAM_DIR, feature_arm
  ))
  # Save the tuning candidates, results, summary, genes and selected configuration
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tuning_result$candidates, file.path(output_dir, "tuning_candidates.csv"), row.names = FALSE)
  utils::write.csv(tuning_result$details, file.path(output_dir, "tuning_gene_results.csv"), row.names = FALSE)
  utils::write.csv(tuning_result$summary, file.path(output_dir, "tuning_summary.csv"), row.names = FALSE)
  utils::write.csv(tuning_result$tuning_genes, file.path(output_dir, "tuning_genes.csv"), row.names = FALSE)
  selected <- data.frame(
    tuning_result$best, nrounds = XGB_NROUNDS,
    early_stopping_rounds = XGB_EARLY_STOPPING_ROUNDS, tuning_seed = XGB_TUNE_SEED
  )
  utils::write.csv(selected, file.path(output_dir, "selected_hyperparameters.csv"), row.names = FALSE)
}

# Print the gene sets and output folder
cat(sprintf("\nAvailable gene sets: %s\n", paste(available_gene_sets, collapse = ", ")))
cat(sprintf("Gene sets to process: %s\n", paste(gene_sets_to_process, collapse = ", ")))
cat(sprintf("Output directory: %s\n", output_dir))

# Count of failed genes over all gene sets
total_failed <- 0L
# Run each gene set
for (gene_set_name in gene_sets_to_process) {
  # Print a header for this gene set
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Processing Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")

  # Feature file and output folder for this gene set
  feature_file <- file.path(input_dir, gene_set_name, "gene_specific_features.rds")
  set_output_dir <- file.path(output_dir, gene_set_name)
  if (!dir.exists(set_output_dir)) dir.create(set_output_dir, recursive = TRUE)

  # Load the per-gene features; stop if empty
  cat(sprintf("\nLoading features from: %s\n", feature_file))
  gene_features <- readRDS(feature_file)
  cat(sprintf("Loaded features for %d genes\n", length(gene_features)))
  if (length(gene_features) == 0L) {
    stop(sprintf("Feature file contains no genes: %s", feature_file), call. = FALSE)
  }

  # One list entry per gene with its name and data
  gene_list <- lapply(seq_along(gene_features), function(i) {
    list(name = names(gene_features)[i], data = gene_features[[i]])
  })

  # Train all genes and print the time taken
  cat(sprintf("\nProcessing %d genes using %d cores...\n", length(gene_list), NUM_CORES))
  start_time <- Sys.time()
  results <- run_genes_with_fallback(gene_list, gene_set_name, set_output_dir)
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  cat(sprintf("\nCompleted processing %d genes in %.1f seconds (%.2f genes/sec)\n",
              length(gene_list), elapsed, length(gene_list) / elapsed))

  # Combine and save the gene-set results and count failures
  names(results) <- names(gene_features)
  status_report <- aggregate_results(results, set_output_dir, gene_set_name)
  total_failed <- total_failed + sum(status_report$Status != "success")
  cat(sprintf("\n>>> Completed %s gene set <<<\n", gene_set_name))
}

# Stop with an error if any gene failed
if (total_failed > 0L) {
  stop(sprintf("XGBoost failed for %d gene(s). See processing_status.csv for details.", total_failed), call. = FALSE)
}

# Print the completion message
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 100 COMPLETE — XGBoost training finished\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Output directory:", output_dir, "\n\n")
