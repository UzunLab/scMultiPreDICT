# ============================================================================
# Step 05: Gene Expression Prediction - Linear Models & Random Forest
# ============================================================================
# This script trains multiple ML models to predict gene expression from
# ATAC peaks + HVG features. It reads configuration from config.R.
#
# Models trained:
#   1. OLS (Ordinary Least Squares)
#   2. Ridge Regression (L2 regularization)
#   3. Lasso Regression (L1 regularization)
#   4. Elastic Net (L1 + L2 regularization)
#   5. Random Forest (ensemble of decision trees)
#
# Input: Gene-specific features from Step_040 
# Output: Model predictions, metrics, and feature importance
#
# Usage:
#   1. Ensure config_template.R is properly configured
#   2. Run: Rscript 05_linear_tree_models.R
# ============================================================================

# Get the directory of this script to source config_template.R
# Use commandArgs() which works reliably with Rscript
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  # Fallback for interactive use or source()
  return(".")
}
script_dir <- get_script_dir()

# Source configuration file
# Priority: 1) SCMULTIPREDICT_CONFIG env var  2) config_template.R next to this script
env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) {
    config_path <- "config_template.R"
  }
}

if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Resource monitor helper (peak memory per model), from the first folder that has it
resource_monitor_candidates <- c(
  file.path(script_dir, "..", "shared", "R", "resource_monitor.R"),
  file.path(script_dir, "..", "..", "shared", "R", "resource_monitor.R"),
  file.path(getwd(), "shared", "R", "resource_monitor.R"),
  file.path(getwd(), "..", "shared", "R", "resource_monitor.R")
)
resource_monitor_candidates <- normalizePath(resource_monitor_candidates, mustWork = FALSE)
resource_monitor_path <- resource_monitor_candidates[file.exists(resource_monitor_candidates)][1]
if (!is.na(resource_monitor_path) && file.exists(resource_monitor_path)) {
  source(resource_monitor_path)
} else {
  stop("Resource monitor helper not found. Checked: ", paste(resource_monitor_candidates, collapse = "; "))
}

# ============================================================================
# LOAD REQUIRED LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(glmnet)
  library(ranger)
  library(dplyr)
  library(Matrix)
  library(parallel)
  library(doParallel)
})

# Create output directories
create_output_directories()

# Set parameters from config
# Gene set, seed and number of trees from the config
GENE_SET <- MODEL_GENE_SET
RANDOM_SEED <- SEED_MODEL
N_TREES <- RF_N_TREES
# glmnet penalty used for Ridge/Lasso/ElasticNet predictions and coefficients
GLMNET_LAMBDA <- if (exists("GLMNET_LAMBDA", inherits = TRUE)) as.character(GLMNET_LAMBDA) else "lambda.min"
if (!GLMNET_LAMBDA %in% c("lambda.min", "lambda.1se")) {
  stop("GLMNET_LAMBDA must be 'lambda.min' or 'lambda.1se'.")
}
# Save fitted models unless SAVE_TRAINED_MODELS is FALSE
SAVE_TRAINED_MODELS <- if (exists("SAVE_TRAINED_MODELS", inherits = TRUE)) {
  isTRUE(get("SAVE_TRAINED_MODELS", inherits = TRUE))
} else {
  TRUE
}

# Cores: smallest of SLURM_CPUS_PER_TASK, N_CORES, MAX_CORES_TRAINING and the detected cores
resolve_training_cores <- function() {
  candidate_cores <- c(
    suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA))),
    if (exists("N_CORES", inherits = TRUE)) suppressWarnings(as.integer(N_CORES)) else NA_integer_,
    if (exists("MAX_CORES_TRAINING", inherits = TRUE)) suppressWarnings(as.integer(MAX_CORES_TRAINING)) else NA_integer_,
    suppressWarnings(as.integer(parallel::detectCores()))
  )
  candidate_cores <- candidate_cores[!is.na(candidate_cores) & candidate_cores > 0]
  if (length(candidate_cores) == 0) {
    return(1L)
  }
  max(1L, min(candidate_cores))
}

NUM_CORES <- resolve_training_cores()

# Batch processing configuration
GENES_PER_BATCH <- if (exists("GENES_PER_BATCH", inherits = TRUE)) {
  max(1L, as.integer(GENES_PER_BATCH))
} else {
  20L  # Default: process 20 genes at a time
}

# Threads per Random Forest model
RF_NUM_THREADS <- if (exists("RF_NUM_THREADS", inherits = TRUE)) {
  max(1L, as.integer(RF_NUM_THREADS))
} else {
  1L  # Default: single-threaded RF (safer for gene-level parallelism)
}

set.seed(RANDOM_SEED)

# Step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 050: Model Training (Linear & Tree-Based)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", SAMPLE_NAME))
cat(sprintf("  Gene set to process: %s\n", GENE_SET))
cat(sprintf("  Random seed: %d\n", RANDOM_SEED))
cat(sprintf("  Random Forest trees: %d\n", N_TREES))
cat(sprintf("  glmnet lambda: %s\n", GLMNET_LAMBDA))
cat(sprintf("  Parallel cores: %d\n", NUM_CORES))
cat(sprintf("  Genes per batch: %d\n", GENES_PER_BATCH))
cat(sprintf("  RF threads per gene: %d\n", RF_NUM_THREADS))
cat(sprintf("  Save trained models: %s\n", if (SAVE_TRAINED_MODELS) "yes" else "no"))

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

# Scale matrix columns to [0, 1] range using min-max normalization
scale_mm <- function(M, mn, rg, zv = integer(0)) {
  M <- as.matrix(M)
  M <- sweep(M, 2, mn, "-")
  M <- sweep(M, 2, rg, "/")
  if (length(zv)) M[, zv] <- 0
  return(M)
}

# Root Mean Squared Error
rmse <- function(y, p) {
  sqrt(mean((y - p)^2, na.rm = TRUE))
}

# R-squared
r2 <- function(y, p) {
  ss_res <- sum((y - p)^2, na.rm = TRUE)
  ss_tot <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
  return(1 - ss_res / ss_tot)
}

# Spearman correlation
sp <- function(y, p) {
  suppressWarnings(stats::cor(y, p, method = "spearman", use = "complete.obs"))
}

# Fits all genes: serially on 1 core, otherwise in batches on a PSOCK cluster (serial fallback when a batch fails)
run_genes_with_fallback <- function(gene_list, process_one_gene, export_env,
                                    gene_set_name, set_output_dir) {
  n_total_genes <- length(gene_list)
  
  if (NUM_CORES <= 1) {
    cat("Using serial processing (1 core).
")
    return(lapply(gene_list, process_one_gene))
  }

  # Determine genes per batch and number of workers
  genes_per_batch <- min(GENES_PER_BATCH, n_total_genes)
  n_workers <- min(NUM_CORES, genes_per_batch)
  
  # Calculate number of batches
  n_batches <- ceiling(n_total_genes / genes_per_batch)
  
  cat(sprintf("
Batch Processing Configuration:
"))
  cat(sprintf("  Total genes: %d
", n_total_genes))
  cat(sprintf("  Genes per batch: %d
", genes_per_batch))
  cat(sprintf("  Number of batches: %d
", n_batches))
  cat(sprintf("  Workers per batch: %d
", n_workers))
  
  # Split genes into batches
  batch_indices <- split(1:n_total_genes, ceiling(seq_along(1:n_total_genes) / genes_per_batch))
  
  # Results in gene order
  all_results <- vector("list", n_total_genes)
  names(all_results) <- vapply(gene_list, function(gene_info) gene_info$name, character(1))
  
  # Force PSOCK to avoid SIGPIPE errors with FORK on some systems
  cluster_type <- "PSOCK"
  
  # Environment shipped to the workers: helpers, settings and the training function
  worker_export_env <- new.env(parent = baseenv())
  worker_export_env$scale_mm <- scale_mm
  worker_export_env$rmse <- rmse
  worker_export_env$r2 <- r2
  worker_export_env$sp <- sp
  worker_export_env$pred_df <- pred_df
  worker_export_env$scmp_current_rss_mb <- scmp_current_rss_mb
  worker_export_env$scmp_start_resource_monitor <- scmp_start_resource_monitor
  worker_export_env$scmp_stop_resource_monitor <- scmp_stop_resource_monitor
  worker_export_env$scmp_with_resource_monitor <- scmp_with_resource_monitor
  worker_export_env$SAMPLE_NAME <- SAMPLE_NAME
  worker_export_env$N_TREES <- N_TREES
  worker_export_env$RANDOM_SEED <- RANDOM_SEED
  worker_export_env$GLMNET_LAMBDA <- GLMNET_LAMBDA
  worker_export_env$RF_NUM_THREADS <- RF_NUM_THREADS
  worker_export_env$train_models_for_gene <- train_models_for_gene
  # Worker call: one BLAS thread, fit one gene, failure record on error
  worker_export_env$process_wrapper <- function(gene_info, gene_set, output_dir, save_models) {
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1"
    )
    loadNamespace("Matrix")
    
    gene_name <- gene_info$name
    gene_data <- gene_info$data
    
    tryCatch(
      train_models_for_gene(
        gene_data, gene_name, gene_set, output_dir,
        save_trained_models = save_models
      ),
      error = function(e) list(gene = gene_name, status = "failed", error = e$message)
    )
  }
  
  # Helpers bound to the worker environment
  for (fn_name in c("scale_mm", "rmse", "r2", "sp", "pred_df", "scmp_current_rss_mb", "scmp_start_resource_monitor", "scmp_stop_resource_monitor", "scmp_with_resource_monitor", "train_models_for_gene", "process_wrapper")) {
    environment(worker_export_env[[fn_name]]) <- worker_export_env
  }
  
  for (batch_idx in seq_along(batch_indices)) {
    cat(sprintf("
--- Batch %d/%d ---
", batch_idx, n_batches))
    
    # Genes of this batch
    batch_genes_idx <- batch_indices[[batch_idx]]
    batch_genes <- gene_list[batch_genes_idx]
    n_genes_in_batch <- length(batch_genes)
    batch_workers <- min(n_workers, n_genes_in_batch)
    
    cat(sprintf("Processing genes %d-%d (%d genes)...
", 
                min(batch_genes_idx), max(batch_genes_idx), n_genes_in_batch))
    
    batch_start_time <- Sys.time()
    
    # Cluster for this batch (worker log per batch); results; cluster stopped; serial fallback on error
    cl <- NULL
    batch_results <- tryCatch({
      worker_log_file <- file.path(
        set_output_dir,
        sprintf("psock_workers_batch_%03d.log", batch_idx)
      )
      if (file.exists(worker_log_file)) {
        file.remove(worker_log_file)
      }

      cat(sprintf("Setting up PSOCK cluster with %d workers...
", batch_workers))
      cat(sprintf("Worker log file: %s
", worker_log_file))
      cl <- parallel::makeCluster(
        batch_workers,
        type = cluster_type,
        outfile = worker_log_file,
        setup_strategy = "sequential"
      )
      cat("Cluster created successfully.
")
      
      cat("Setting up workers...
")
      cat("Workers ready.
")
      
      cat("Starting parallel processing...
")
      results <- parallel::parLapply(
        cl,
        batch_genes,
        worker_export_env$process_wrapper,
        gene_set = gene_set_name,
        output_dir = set_output_dir,
        save_models = SAVE_TRAINED_MODELS
      )
      cat("Parallel processing completed.
")
      try(parallel::stopCluster(cl), silent = TRUE)
      cl <- NULL
      results
    }, error = function(e) {
      if (!is.null(cl)) {
        try(parallel::stopCluster(cl), silent = TRUE)
        cl <- NULL
      }
      cat(sprintf("WARNING: Parallel execution failed for batch %d
", batch_idx))
      cat(sprintf("  Error message: %s
", conditionMessage(e)))
      cat(sprintf("  Error class: %s
", paste(class(e), collapse = ", ")))
      cat("Falling back to serial processing for this batch.
")
      lapply(batch_genes, function(gene_info) {
        gene_name <- gene_info$name
        gene_data <- gene_info$data
        
        tryCatch(
          train_models_for_gene(
            gene_data, gene_name, gene_set_name, set_output_dir,
            save_trained_models = SAVE_TRAINED_MODELS
          ),
          error = function(e) list(gene = gene_name, status = "failed", error = e$message)
        )
      })
    })
    
    # Store batch results in the correct positions
    all_results[batch_genes_idx] <- batch_results
    
    # Speed of this batch
    batch_end_time <- Sys.time()
    batch_elapsed <- as.numeric(difftime(batch_end_time, batch_start_time, units = "secs"))
    genes_per_sec <- n_genes_in_batch / batch_elapsed
    
    cat(sprintf("Batch %d completed in %.1f seconds (%.2f genes/sec)
", 
                batch_idx, batch_elapsed, genes_per_sec))
    
    # Estimate remaining time
    if (batch_idx < n_batches) {
      remaining_genes <- n_total_genes - max(batch_genes_idx)
      est_remaining_sec <- remaining_genes / genes_per_sec
      est_remaining_min <- est_remaining_sec / 60
      est_remaining_hr <- est_remaining_min / 60
      
      if (est_remaining_hr >= 1) {
        cat(sprintf("Estimated time remaining: %.1f hours
", est_remaining_hr))
      } else if (est_remaining_min >= 1) {
        cat(sprintf("Estimated time remaining: %.1f minutes
", est_remaining_min))
      } else {
        cat(sprintf("Estimated time remaining: %.1f seconds
", est_remaining_sec))
      }
    }
  }
  
  cat(sprintf("
✓ All %d batches completed!
", n_batches))
  
  return(all_results)
}

# Generate predictions from a fitted model
pred_df <- function(fit, X) {
  if (is.null(fit)) {
    return(rep(NA_real_, nrow(X)))
  } else {
    return(as.numeric(stats::predict(fit, as.data.frame(X))))
  }
}

# ============================================================================
# MAIN TRAINING FUNCTION FOR ONE GENE
# ============================================================================

train_models_for_gene <- function(gene_data, gene_name, gene_set_name, output_base_dir,
                                  save_trained_models = TRUE) {
  
  cat(sprintf("\n=== Processing Gene: %s ===\n", gene_name))
  
  # -------------------------
  # STEP 1: EXTRACT DATA
  # -------------------------
  X_tr <- gene_data$train$X
  y_tr <- gene_data$train$y
  cells_tr <- gene_data$train$cells
  
  X_va <- gene_data$validation$X
  y_va <- gene_data$validation$y
  cells_va <- gene_data$validation$cells
  
  X_te <- gene_data$test$X
  y_te <- gene_data$test$y
  cells_te <- gene_data$test$cells
  
  original_features <- colnames(X_tr)
  
  cat(sprintf("  Features: %d peaks + %d HVG features = %d total\n", 
              gene_data$n_peaks, gene_data$n_hvg_features, gene_data$n_total_features))
  cat(sprintf("  Train: %d cells, Val: %d cells, Test: %d cells\n",
              nrow(X_tr), nrow(X_va), nrow(X_te)))
  
  # -------------------------
  # STEP 1.5: REMOVE TARGET GENE FROM PREDICTORS
  # -------------------------
  # Predictor named exactly like the target, if any, removed
  hvg_feature_names <- colnames(X_tr)
  target_in_features <- grepl(paste0("^", gene_name, "$"), hvg_feature_names)
  
  if (any(target_in_features)) {
    cat(sprintf("  ⚠ Target gene '%s' found in predictors - removing it\n", gene_name))
    
    X_tr <- X_tr[, !target_in_features, drop = FALSE]
    X_va <- X_va[, !target_in_features, drop = FALSE]
    X_te <- X_te[, !target_in_features, drop = FALSE]
    
    original_features <- original_features[!target_in_features]
    
    n_removed <- sum(target_in_features)
    cat(sprintf("    Removed %d feature(s). New total: %d features\n", n_removed, ncol(X_tr)))
  }
  
  # -------------------------
  # STEP 2: SCALE FEATURES
  # -------------------------
  cat("  → Scaling features...\n")
  
  # Min-max scaling with training min and range (zero-range columns set to 0)
  mins   <- apply(as.matrix(X_tr), 2, min, na.rm = TRUE)
  maxs   <- apply(as.matrix(X_tr), 2, max, na.rm = TRUE)
  ranges <- maxs - mins
  
  zerov <- which(!is.finite(ranges) | ranges == 0)
  
  if (length(zerov)) {
    ranges[zerov] <- 1
    cat(sprintf("    Warning: %d zero-variance features detected\n", length(zerov)))
  }
  
  X_tr <- scale_mm(X_tr, mins, ranges, zerov)
  X_va <- scale_mm(X_va, mins, ranges, zerov)
  X_te <- scale_mm(X_te, mins, ranges, zerov)
  
  # Cells as row names
  rownames(X_tr) <- cells_tr
  rownames(X_va) <- cells_va
  rownames(X_te) <- cells_te
  
  # -------------------------
  # STEP 3: TRAIN MODELS
  # -------------------------
  cat("  → Training models...\n")
  # Each model fit timed, with its peak memory
  set.seed(RANDOM_SEED)
  model_timings <- list()
  time_model <- function(model_name, expr) {
    timing_start <- proc.time()
    monitored <- scmp_with_resource_monitor(force(expr))
    value <- monitored$value
    timing_elapsed <- proc.time() - timing_start
    model_timings[[model_name]] <<- data.frame(
      Model = model_name,
      Timing_Scope = "train",
      Wall_Seconds = unname(timing_elapsed[["elapsed"]]),
      User_CPU_Seconds = unname(timing_elapsed[["user.self"]]),
      System_CPU_Seconds = unname(timing_elapsed[["sys.self"]]),
      Max_RSS_MB = monitored$stats$Max_RSS_MB,
      Peak_CUDA_Allocated_MB = NA_real_,
      stringsAsFactors = FALSE
    )
    value
  }
  
  # MODEL 1: OLS
  cat("    - OLS... ")
  # OLS on all features (NULL when the fit fails)
  ols <- time_model("OLS", tryCatch({
    df_tr <- data.frame(y = y_tr, as.data.frame(X_tr), check.names = FALSE)
    stats::lm(y ~ ., data = df_tr, model = FALSE, x = FALSE, y = FALSE, qr = TRUE)
  },
    error = function(e) { cat("FAILED\n"); NULL }
  ))
  if (!is.null(ols)) cat("✓\n")
  
  # MODEL 2: Ridge
  cat("    - Ridge... ")
  # glmnet models: 10-fold CV over lambda, features already scaled
  rid <- time_model("Ridge", tryCatch(glmnet::cv.glmnet(X_tr, y_tr, alpha = 0, family = "gaussian", standardize = FALSE),
                  error = function(e) { cat("FAILED\n"); NULL }))
  if (!is.null(rid)) cat("✓\n")
  
  # MODEL 3: Lasso
  cat("    - Lasso... ")
  las <- time_model("Lasso", tryCatch(glmnet::cv.glmnet(X_tr, y_tr, alpha = 1, family = "gaussian", standardize = FALSE),
                  error = function(e) { cat("FAILED\n"); NULL }))
  if (!is.null(las)) cat("✓\n")
  
  # MODEL 4: Elastic Net
  cat("    - Elastic Net... ")
  ene <- time_model("ElasticNet", tryCatch(glmnet::cv.glmnet(X_tr, y_tr, alpha = 0.5, family = "gaussian", standardize = FALSE),
                  error = function(e) { cat("FAILED\n"); NULL }))
  if (!is.null(ene)) cat("✓\n")
  
  # MODEL 5: Random Forest
  cat("    - Random Forest... ")
  # mtry = features/3, impurity importance
  rf <- time_model("RandomForest", tryCatch(
    ranger::ranger(x = X_tr, y = y_tr, mtry = max(1, floor(ncol(X_tr)/3)),
                   num.trees = N_TREES, seed = RANDOM_SEED, importance = "impurity",
                   num.threads = RF_NUM_THREADS, write.forest = TRUE),
    error = function(e) { cat("FAILED\n"); NULL }))
  if (!is.null(rf)) cat("✓\n")
  
  # -------------------------
  # STEP 4: GENERATE PREDICTIONS
  # -------------------------
  cat("  → Generating predictions...\n")
  
  # Predictions of each split (NA when the model failed); glmnet at the chosen lambda
  make_preds <- function(model_type, model_obj) {
    if (is.null(model_obj)) {
      return(list(train = rep(NA_real_, nrow(X_tr)), val = rep(NA_real_, nrow(X_va)), 
                  test = rep(NA_real_, nrow(X_te))))
    }
    
    if (model_type == "OLS") {
      tr <- pred_df(model_obj, X_tr); va <- pred_df(model_obj, X_va); te <- pred_df(model_obj, X_te)
    } else if (model_type == "RF") {
      tr <- as.numeric(stats::predict(model_obj, data = as.data.frame(X_tr))$predictions)
      va <- as.numeric(stats::predict(model_obj, data = as.data.frame(X_va))$predictions)
      te <- as.numeric(stats::predict(model_obj, data = as.data.frame(X_te))$predictions)
    } else {
      tr <- as.numeric(stats::predict(model_obj, X_tr, s = GLMNET_LAMBDA))
      va <- as.numeric(stats::predict(model_obj, X_va, s = GLMNET_LAMBDA))
      te <- as.numeric(stats::predict(model_obj, X_te, s = GLMNET_LAMBDA))
    }
    return(list(train = tr, val = va, test = te))
  }
  
  # Predictions of each model
  ols_preds <- make_preds("OLS", ols)
  ridge_preds <- make_preds("Ridge", rid)
  lasso_preds <- make_preds("Lasso", las)
  enet_preds <- make_preds("ENet", ene)
  rf_preds <- make_preds("RF", rf)
  
  # -------------------------
  # STEP 5: CALCULATE METRICS
  # -------------------------
  cat("  → Calculating metrics...\n")
  
  # RMSE, R2 and Spearman of each split
  calc_metrics <- function(name, preds) {
    dplyr::bind_rows(
      data.frame(Model = name, Split = "Train", RMSE = rmse(y_tr, preds$train), 
                 R2 = r2(y_tr, preds$train), Spearman = sp(y_tr, preds$train)),
      data.frame(Model = name, Split = "Val", RMSE = rmse(y_va, preds$val), 
                 R2 = r2(y_va, preds$val), Spearman = sp(y_va, preds$val)),
      data.frame(Model = name, Split = "Test", RMSE = rmse(y_te, preds$test), 
                 R2 = r2(y_te, preds$test), Spearman = sp(y_te, preds$test))
    )
  }
  
  # Metrics of all models, with gene, set and feature counts
  all_metrics <- dplyr::bind_rows(
    calc_metrics("OLS", ols_preds),
    calc_metrics("Ridge", ridge_preds),
    calc_metrics("Lasso", lasso_preds),
    calc_metrics("ElasticNet", enet_preds),
    calc_metrics("RandomForest", rf_preds)
  )
  
  all_metrics$Gene <- gene_name
  all_metrics$GeneSet <- gene_set_name
  all_metrics$N_Features <- gene_data$n_total_features
  all_metrics$N_Peaks <- gene_data$n_peaks
  all_metrics$N_HVG <- gene_data$n_hvg_features

  # Models that fitted
  available_models <- Filter(
    function(x) !is.null(x),
    list(
      OLS = ols,
      Ridge = rid,
      Lasso = las,
      ElasticNet = ene,
      RandomForest = rf
    )
  )
  
  # -------------------------
  # STEP 6: EXTRACT COEFFICIENTS
  # -------------------------
  cat("  → Extracting coefficients...\n")
  
  # OLS coefficients
  if (!is.null(ols)) {
    # Coefficients without the intercept (empty table when the model failed)
    ols_coef <- data.frame(Feature = names(stats::coef(ols))[-1], Coefficient = as.numeric(stats::coef(ols)[-1]), Model = "OLS")
    ols_coef$Original_Feature <- original_features[match(ols_coef$Feature, colnames(X_tr))]
  } else {
    ols_coef <- data.frame(Feature = character(0), Coefficient = numeric(0), Model = character(0), Original_Feature = character(0))
  }
  
  # Ridge coefficients
  if (!is.null(rid)) {
    # Coefficients at the chosen lambda
    ridge_coef <- data.frame(Feature = colnames(X_tr), Coefficient = as.numeric(stats::coef(rid, s = GLMNET_LAMBDA)[-1]), Model = "Ridge")
    ridge_coef$Original_Feature <- original_features
  } else {
    ridge_coef <- data.frame(Feature = character(0), Coefficient = numeric(0), Model = character(0), Original_Feature = character(0))
  }
  
  # Lasso coefficients
  if (!is.null(las)) {
    lasso_coef <- data.frame(Feature = colnames(X_tr), Coefficient = as.numeric(stats::coef(las, s = GLMNET_LAMBDA)[-1]), Model = "Lasso")
    lasso_coef$Original_Feature <- original_features
  } else {
    lasso_coef <- data.frame(Feature = character(0), Coefficient = numeric(0), Model = character(0), Original_Feature = character(0))
  }
  
  # ElasticNet coefficients
  if (!is.null(ene)) {
    enet_coef <- data.frame(Feature = colnames(X_tr), Coefficient = as.numeric(stats::coef(ene, s = GLMNET_LAMBDA)[-1]), Model = "ElasticNet")
    enet_coef$Original_Feature <- original_features
  } else {
    enet_coef <- data.frame(Feature = character(0), Coefficient = numeric(0), Model = character(0), Original_Feature = character(0))
  }
  
  # Random Forest importance
  if (!is.null(rf)) {
    rf_importance <- data.frame(Feature = colnames(X_tr), Importance = rf$variable.importance, Model = "RandomForest")
    rf_importance$Original_Feature <- original_features
    rf_importance <- rf_importance[order(rf_importance$Importance, decreasing = TRUE), ]
  } else {
    rf_importance <- data.frame(Feature = character(0), Importance = numeric(0), Model = character(0), Original_Feature = character(0))
  }
  
  # Top 20 features
  # Coefficient tables of the models that fitted
  coefficient_tables <- Filter(
    f = function(df) !is.null(df) && nrow(df) > 0,
    x = list(
      if (nrow(ols_coef) > 0) ols_coef[, c("Original_Feature", "Coefficient", "Model")] else NULL,
      if (nrow(ridge_coef) > 0) ridge_coef[, c("Original_Feature", "Coefficient", "Model")] else NULL,
      if (nrow(lasso_coef) > 0) lasso_coef[, c("Original_Feature", "Coefficient", "Model")] else NULL,
      if (nrow(enet_coef) > 0) enet_coef[, c("Original_Feature", "Coefficient", "Model")] else NULL
    )
  )
  
  if (length(coefficient_tables) > 0) {
    # Top 20 features per model by absolute coefficient
    all_coefs <- do.call(rbind, coefficient_tables)
    all_coefs$Abs_Coefficient <- abs(all_coefs$Coefficient)
    top20_per_model <- do.call(
      rbind,
      lapply(split(all_coefs, all_coefs$Model), function(df) {
        df <- df[order(df$Abs_Coefficient, decreasing = TRUE), , drop = FALSE]
        utils::head(df, n = 20)
      })
    )
    rownames(top20_per_model) <- NULL
  } else {
    top20_per_model <- data.frame(Original_Feature = character(0), Coefficient = numeric(0), 
                                  Model = character(0), Abs_Coefficient = numeric(0))
  }
  
  # -------------------------
  # STEP 7: SAVE OUTPUTS
  # -------------------------
  # Gene output folder
  gene_output_dir <- file.path(output_base_dir, gene_name)
  dir.create(gene_output_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("  → Saving results...\n")
  
  # Metrics saved; fit time and memory per model saved as model_resource_usage.csv
  utils::write.csv(all_metrics, file.path(gene_output_dir, "metrics.csv"), row.names = FALSE)
  if (length(model_timings) > 0) {
    resource_usage <- do.call(rbind, model_timings)
    resource_usage$Sample <- SAMPLE_NAME
    resource_usage$Gene <- gene_name
    resource_usage$GeneSet <- gene_set_name
    resource_usage$Feature_Type <- "Combined"
    resource_usage$N_Features <- ncol(X_tr)
    resource_usage$N_Train <- nrow(X_tr)
    resource_usage$N_Validation <- nrow(X_va)
    resource_usage$N_Test <- nrow(X_te)
    resource_usage$Recorded_At <- as.character(Sys.time())
    utils::write.csv(resource_usage, file.path(gene_output_dir, "model_resource_usage.csv"), row.names = FALSE)
  }
  
  # Predictions
  # Observed and predicted values per cell, one file per split
  pred_train <- data.frame(Cell_ID = cells_tr, Actual = y_tr, OLS = ols_preds$train,
                           Ridge = ridge_preds$train, Lasso = lasso_preds$train,
                           ElasticNet = enet_preds$train, RandomForest = rf_preds$train)
  utils::write.csv(pred_train, file.path(gene_output_dir, "predictions_train.csv"), row.names = FALSE)
  
  pred_val <- data.frame(Cell_ID = cells_va, Actual = y_va, OLS = ols_preds$val,
                         Ridge = ridge_preds$val, Lasso = lasso_preds$val,
                         ElasticNet = enet_preds$val, RandomForest = rf_preds$val)
  utils::write.csv(pred_val, file.path(gene_output_dir, "predictions_val.csv"), row.names = FALSE)
  
  pred_test <- data.frame(Cell_ID = cells_te, Actual = y_te, OLS = ols_preds$test,
                          Ridge = ridge_preds$test, Lasso = lasso_preds$test,
                          ElasticNet = enet_preds$test, RandomForest = rf_preds$test)
  utils::write.csv(pred_test, file.path(gene_output_dir, "predictions_test.csv"), row.names = FALSE)

  # Fitted models saved: best by validation R2, then Spearman, then RMSE
  if (isTRUE(save_trained_models)) {
    validation_metrics <- all_metrics[
      all_metrics$Split == "Val" & all_metrics$Model %in% names(available_models),
      c("Model", "RMSE", "R2", "Spearman"),
      drop = FALSE
    ]

    if (nrow(validation_metrics) > 0) {
      # NA metrics ranked last
      validation_metrics$rank_r2 <- ifelse(is.na(validation_metrics$R2), -Inf, validation_metrics$R2)
      validation_metrics$rank_spearman <- ifelse(is.na(validation_metrics$Spearman), -Inf, validation_metrics$Spearman)
      validation_metrics$rank_rmse <- ifelse(is.na(validation_metrics$RMSE), Inf, validation_metrics$RMSE)
      validation_metrics <- validation_metrics[
        order(
          -validation_metrics$rank_r2,
          -validation_metrics$rank_spearman,
          validation_metrics$rank_rmse,
          validation_metrics$Model
        ),
        ,
        drop = FALSE
      ]

      best_model_name <- validation_metrics$Model[[1]]
      # Bundle: settings, scaling parameters, validation metrics, best model and all models
      best_model_bundle <- list(
        metadata = list(
          sample_name = SAMPLE_NAME,
          gene_name = gene_name,
          gene_set = gene_set_name,
          feature_type = "combined",
          saved_at = Sys.time(),
          random_seed = RANDOM_SEED,
          n_trees = N_TREES,
          glmnet_lambda = GLMNET_LAMBDA,
          n_total_features = gene_data$n_total_features,
          n_peaks = gene_data$n_peaks,
          n_hvg_features = gene_data$n_hvg_features,
          n_train_cells = nrow(X_tr),
          n_validation_cells = nrow(X_va),
          n_test_cells = nrow(X_te),
          selected_model = best_model_name,
          selection_split = "Val",
          selection_rule = "Highest validation R2, then highest validation Spearman, then lowest validation RMSE",
          saved_model_names = names(available_models),
          saved_model_storage = "best_model plus all_models"
        ),
        preprocessing = list(
          feature_names = colnames(X_tr),
          original_features = original_features,
          mins = mins,
          ranges = ranges,
          zero_variance_features = colnames(X_tr)[zerov]
        ),
        selection_metrics = validation_metrics[, c("Model", "RMSE", "R2", "Spearman"), drop = FALSE],
        best_model = list(
          name = best_model_name,
          fit = available_models[[best_model_name]]
        ),
        all_models = available_models
      )

      # Saved as trained_models.rds (xz)
      saveRDS(
        best_model_bundle,
        file.path(gene_output_dir, "trained_models.rds"),
        compress = "xz"
      )
    }
  }
  
  # Coefficients
  # Coefficient files, top 20 per model and RF importance
  utils::write.csv(ols_coef, file.path(gene_output_dir, "coefficients_ols.csv"), row.names = FALSE)
  utils::write.csv(ridge_coef, file.path(gene_output_dir, "coefficients_ridge.csv"), row.names = FALSE)
  utils::write.csv(lasso_coef, file.path(gene_output_dir, "coefficients_lasso.csv"), row.names = FALSE)
  utils::write.csv(enet_coef, file.path(gene_output_dir, "coefficients_enet.csv"), row.names = FALSE)
  utils::write.csv(top20_per_model, file.path(gene_output_dir, "coefficients_top20.csv"), row.names = FALSE)
  utils::write.csv(rf_importance, file.path(gene_output_dir, "rf_importance.csv"), row.names = FALSE)
  
  # Metadata
  # Feature counts, cells and fit status per model, saved as analysis_metadata.csv
  metadata <- data.frame(
    Gene = gene_name, GeneSet = gene_set_name,
    N_Total_Features = gene_data$n_total_features,
    N_Peaks = gene_data$n_peaks, N_HVG_Features = gene_data$n_hvg_features,
    N_Train_Cells = nrow(X_tr), N_Val_Cells = nrow(X_va), N_Test_Cells = nrow(X_te),
    N_Zero_Variance_Features = length(zerov),
    OLS_Success = !is.null(ols), Ridge_Success = !is.null(rid),
    Lasso_Success = !is.null(las), ElasticNet_Success = !is.null(ene),
    RandomForest_Success = !is.null(rf),
    RandomSeed = RANDOM_SEED, Analysis_Date = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  utils::write.csv(metadata, file.path(gene_output_dir, "analysis_metadata.csv"), row.names = FALSE)
  
  cat(sprintf("  ✓ Saved outputs to: %s\n", gene_output_dir))
  
  return(list(gene = gene_name, status = "success", metrics = all_metrics, metadata = metadata))
}

# ============================================================================
# AGGREGATE RESULTS FUNCTION
# ============================================================================

aggregate_results <- function(results, output_dir, gene_set_name) {
  
  cat(sprintf("\n=== Aggregating results for %s ===\n", gene_set_name))
  
  # Nothing to aggregate
  if (length(results) == 0) {
    cat("No results to aggregate.\n")
    return(NULL)
  }
  
  # Metrics of the genes that succeeded, saved as all_genes_combined_metrics.csv
  metrics <- dplyr::bind_rows(lapply(results, function(x) {
    if (x$status == "success") x$metrics else NULL
  }))
  
  if (nrow(metrics) > 0) {
    utils::write.csv(metrics, file.path(output_dir, "all_genes_combined_metrics.csv"), row.names = FALSE)
    cat(sprintf("  ✓ Saved combined metrics for %d genes\n", n_distinct(metrics$Gene)))
    
    # Per model and split: genes, medians and means of the metrics; saved as summary_statistics.csv
    summary <- metrics %>%
      group_by(Model, Split) %>%
      summarise(
        N_Genes = n_distinct(Gene),
        Median_R2 = median(R2, na.rm = TRUE),
        Median_RMSE = median(RMSE, na.rm = TRUE),
        Median_Spearman = median(Spearman, na.rm = TRUE),
        Mean_R2 = mean(R2, na.rm = TRUE),
        SD_R2 = sd(R2, na.rm = TRUE),
        Mean_RMSE = mean(RMSE, na.rm = TRUE),
        Mean_Spearman = mean(Spearman, na.rm = TRUE),
        .groups = "drop"
      )
    
    utils::write.csv(summary, file.path(output_dir, "summary_statistics.csv"), row.names = FALSE)
    cat("  ✓ Saved summary statistics\n")
    
    # Test-set summary printed
    cat("\nPerformance Summary (Test Set, median-based):\n")
    print(
      summary %>%
        filter(Split == "Test") %>%
        select(Model, Split, N_Genes, Median_R2, SD_R2, Median_RMSE, Median_Spearman),
      n = Inf
    )
  }
  
  # Status per gene saved as processing_status.csv; counts printed
  statuses <- sapply(results, function(x) x$status)
  genes <- sapply(results, function(x) x$gene)
  
  status_report <- data.frame(Gene = genes, Status = statuses, GeneSet = gene_set_name)
  utils::write.csv(status_report, file.path(output_dir, "processing_status.csv"), row.names = FALSE)
  cat("  ✓ Saved processing status report\n")
  
  n_success <- sum(statuses == "success")
  n_failed <- sum(statuses != "success")
  cat(sprintf("\nProcessing Summary: %d succeeded, %d failed\n", n_success, n_failed))
  
  return(status_report)
}

# ============================================================================
# MAIN EXECUTION
# ============================================================================

# Feature folder of the ATAC approach (peak_approach: the base folder)
resolve_feature_input_dir <- function(base_dir, feature_arm = NULL) {
  base_dir <- path.expand(base_dir)
  feature_arm <- if (is.null(feature_arm)) "peak_approach" else trimws(as.character(feature_arm[[1L]]))

  if (!nzchar(feature_arm) || identical(feature_arm, "peak_approach")) {
    return(base_dir)
  }
  if (identical(basename(base_dir), feature_arm)) {
    return(base_dir)
  }

  candidate <- file.path(base_dir, feature_arm)
  if (dir.exists(candidate)) {
    return(candidate)
  }

  base_dir
}

# ATAC approach label (default peak_approach)
linear_feature_arm <- if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)) {
  as.character(ATAC_FEATURE_APPROACH_LABEL)
} else {
  "peak_approach"
}

# Input and output directories
# Feature input and model output folders
input_dir <- resolve_feature_input_dir(OUTPUT_FEATURES_DIR, linear_feature_arm)
output_dir <- path.expand(OUTPUT_MODELS_LINEAR_DIR)

cat(sprintf("\nInput directory: %s\n", input_dir))
cat(sprintf("Output directory: %s\n", output_dir))

# Auto-detect gene sets by looking for subdirectories with feature files
# Gene sets with a feature file
available_gene_sets <- list.dirs(input_dir, recursive = FALSE, full.names = FALSE)
available_gene_sets <- available_gene_sets[file.exists(file.path(
  input_dir, available_gene_sets, "gene_specific_features.rds"
))]

# Filter based on config setting
# Accept either "Random" or "Random_genes" as synonyms for the random gene set
# "both" = all of them, otherwise the one requested; error if none
if (GENE_SET == "both") {
  gene_sets_to_process <- available_gene_sets
} else {
  gene_sets_to_process <- intersect(available_gene_sets, GENE_SET)
}

if (length(gene_sets_to_process) == 0) {
  stop("No gene sets found! Please run Step_040 first to extract features.")
}

cat(sprintf("\nAvailable gene sets: %s\n", paste(available_gene_sets, collapse = ", ")))
cat(sprintf("Gene sets to process: %s\n", paste(gene_sets_to_process, collapse = ", ")))

# Process each gene set
for (gene_set_name in gene_sets_to_process) {
  
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Processing Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")
  
  # Feature file and output folder of the set; set skipped if the file is missing
  feature_file <- file.path(input_dir, gene_set_name, "gene_specific_features.rds")
  set_output_dir <- file.path(output_dir, gene_set_name)
  
  if (!file.exists(feature_file)) {
    cat(sprintf("ERROR: Feature file not found: %s\n", feature_file))
    cat("Skipping this gene set.\n")
    next
  }
  
  if (!dir.exists(set_output_dir)) {
    dir.create(set_output_dir, recursive = TRUE)
  }
  
  # Features of every gene in the set
  cat(sprintf("\nLoading features from: %s\n", feature_file))
  gene_features <- readRDS(feature_file)
  cat(sprintf("Loaded features for %d genes\n", length(gene_features)))
  
  n_genes <- length(gene_features)
  cat(sprintf("\nProcessing %d genes using %d cores...\n", n_genes, NUM_CORES))
  
  # One gene fitted; failure record on error
  process_one_gene <- function(gene_info) {
    gene_name <- gene_info$name
    gene_data <- gene_info$data
    
    tryCatch(
      train_models_for_gene(
        gene_data, gene_name, gene_set_name, set_output_dir,
        save_trained_models = SAVE_TRAINED_MODELS
      ),
      error = function(e) list(gene = gene_name, status = "failed", error = e$message)
    )
  }
  
  # Gene name and features of each gene
  gene_list <- lapply(seq_along(gene_features), function(i) {
    list(name = names(gene_features)[i], data = gene_features[[i]])
  })
  
  cat("Processing genes...\n")
  start_time <- Sys.time()

  # All genes fitted (batches on a cluster, or serially), timed
  results <- run_genes_with_fallback(
    gene_list, process_one_gene, environment(),
    gene_set_name, set_output_dir
  )
  
  end_time <- Sys.time()
  elapsed_time <- as.numeric(difftime(end_time, start_time, units = "secs"))
  
  cat(sprintf("\nCompleted processing %d genes in %.1f seconds (%.2f genes/sec)\n", 
              n_genes, elapsed_time, n_genes/elapsed_time))
  
  # Results named by gene; aggregated and saved
  names(results) <- names(gene_features)
  
  cat("\n", paste(rep("-", 70), collapse = ""), "\n")
  status_report <- aggregate_results(results, set_output_dir, gene_set_name)
  
  cat(sprintf("\n>>> Completed %s gene set <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")
}

# ============================================================================
# COMPLETION MESSAGE
# ============================================================================

# Completion banner and outputs
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 070 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Model training completed successfully!\n\n")

cat("Models trained:\n")
cat("  1. OLS (Ordinary Least Squares)\n")
cat("  2. Ridge Regression (L2 regularization)\n")
cat("  3. Lasso Regression (L1 regularization)\n")
cat("  4. Elastic Net (L1 + L2 regularization)\n")
cat("  5. Random Forest (ensemble of decision trees)\n")

cat("\nMetrics calculated:\n")
cat("  - RMSE (Root Mean Squared Error)\n")
cat("  - R² (Coefficient of Determination)\n")
cat("  - Spearman Correlation\n")
if (SAVE_TRAINED_MODELS) {
  cat("\nAdditional per-gene artifact:\n")
  cat("  - trained_models.rds (validation-best model + all fitted models + preprocessing metadata)\n")
}

cat("\nOutput directory:", output_dir, "\n\n")

cat("Next step: Run 06_neural_networks.R for deep learning models\n")
