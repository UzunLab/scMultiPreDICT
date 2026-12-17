
# ============================================================================
# Step 05: Gene Expression Prediction - Linear Models & Random Forest (scRNA-only)
# ============================================================================
# This script trains multiple ML models to predict gene expression from HVG features only (RNA-only, no peak features).
# Models: OLS, Ridge, Lasso, Elastic Net, Random Forest
# Input: Gene-specific features from Step_040
# Output: Model predictions, metrics, and feature importance
# Usage:
#   1. Ensure config.R is properly configured
#   2. Run: Rscript 05_linear_tree_models.R
# ============================================================================


# Get the directory of this script to source config.R
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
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

# Fallback when the config has no print_output_directories()
if (!exists("print_output_directories") || !is.function(print_output_directories)) {
  print_output_directories <- function() {
    cat("[INFO] Output directory summary not available in this config file.\n")
  }
}


# =========================================================================
# LOAD REQUIRED LIBRARIES
# =========================================================================
suppressPackageStartupMessages({
  library(glmnet)
  library(ranger)
  library(dplyr)
  library(Matrix)
  library(parallel)
  library(doParallel)
  library(ggplot2)
  library(tidyr)
})

# Create output directories
create_output_directories()

# Set parameters from config
# Gene set, seed and number of trees from the config
GENE_SET <- MODEL_GENE_SET
RANDOM_SEED <- SEED_MODEL
N_TREES <- RF_N_TREES
# glmnet penalty used for Ridge/Lasso/ElasticNet predictions
GLMNET_LAMBDA <- if (exists("GLMNET_LAMBDA", inherits = TRUE)) as.character(GLMNET_LAMBDA) else "lambda.min"
if (!GLMNET_LAMBDA %in% c("lambda.min", "lambda.1se")) {
  stop("GLMNET_LAMBDA must be 'lambda.min' or 'lambda.1se'.")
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
cat("STEP 050: Model Training (Linear & Tree-Based, RNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", SAMPLE_NAME))
cat(sprintf("  Gene set to process: %s\n", GENE_SET))
cat(sprintf("  Random seed: %d\n", RANDOM_SEED))
cat(sprintf("  glmnet lambda: %s\n", GLMNET_LAMBDA))
cat(sprintf("  Random Forest trees: %d\n", N_TREES))
cat(sprintf("  Parallel cores: %d\n", NUM_CORES))
cat(sprintf("  Genes per batch: %d\n", GENES_PER_BATCH))
cat(sprintf("  RF threads per gene: %d\n", RF_NUM_THREADS))


# ============================================================================
# PUBLICATION-READY PLOTTING SETUP
# ============================================================================

# Colorblind-friendly palette (Wong 2011)
colorblind_palette <- c(
  "#E69F00",  # Orange
  "#56B4E9",  # Sky blue
  "#009E73",  # Bluish green
  "#F0E442",  # Yellow
  "#0072B2",  # Blue
  "#D55E00",  # Vermillion
  "#CC79A7",  # Reddish purple
  "#999999"   # Gray
)

# Model colors
model_colors <- c(
  "OLS" = "#0072B2",           # Blue
  "Ridge" = "#56B4E9",         # Sky blue
  "Lasso" = "#009E73",         # Green
  "ElasticNet" = "#E69F00",    # Orange
  "RandomForest" = "#D55E00"   # Vermillion
)

# Gene set colors
geneset_colors <- c(
  "HVG" = "#0072B2",
  "Random_genes" = "#E69F00"
)

# Publication theme
# Plot theme
theme_pub <- function(base_size = 12, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(size = base_size + 2, face = "bold", hjust = 0.5, 
                                margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size, hjust = 0.5, color = "gray40",
                                   margin = margin(b = 10)),
      plot.caption = element_text(size = base_size - 2, hjust = 1, color = "gray50"),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(size = base_size - 1, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 1),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      legend.position = "right",
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
      strip.text = element_text(size = base_size, face = "bold", color = "black"),
      plot.margin = margin(15, 15, 15, 15)
    )
}

# Plot saved as PNG and (optionally) PDF
save_plot <- function(plot, filename, width = 10, height = 8, dpi = 600, 
                                  create_pdf = TRUE) {
  ggsave(
    filename = paste0(filename, ".png"),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  cat(sprintf("  Saved: %s.png\n", basename(filename)))
  
  if (create_pdf) {
    ggsave(
      filename = paste0(filename, ".pdf"),
      plot = plot,
      width = width,
      height = height,
      device = cairo_pdf,
      bg = "white"
    )
    cat(sprintf("  Saved: %s.pdf\n", basename(filename)))
  }
}

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

# Min-max scaling
# Columns scaled with training min and range; zero-range columns set to 0
scale_mm <- function(M, mn, rg, zv = integer(0)) {
  M <- as.matrix(M)
  M <- sweep(M, 2, mn, "-")
  M <- sweep(M, 2, rg, "/")
  if (length(zv)) M[, zv] <- 0
  return(M)
}

# Evaluation metrics
# Root mean squared error
rmse <- function(y, p) {
  sqrt(mean((y - p)^2, na.rm = TRUE))
}

# Coefficient of determination
r2 <- function(y, p) {
  ss_res <- sum((y - p)^2, na.rm = TRUE)
  ss_tot <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
  return(1 - ss_res / ss_tot)
}

# Spearman and Pearson correlation (complete pairs)
sp <- function(y, p) {
  suppressWarnings(stats::cor(y, p, method = "spearman", use = "complete.obs"))
}

pe <- function(y, p) {
  suppressWarnings(stats::cor(y, p, method = "pearson", use = "complete.obs"))
}

# Fits all genes: serially on 1 core, otherwise in batches on a PSOCK cluster (serial fallback when a batch fails)
run_genes_with_fallback <- function(args_list, export_env) {
  n_total_genes <- length(args_list)
  
  # Serial fit of each gene; an error gives a row with the message
  run_serial <- function(arg_subset = args_list) {
    lapply(arg_subset, function(args) {
      tryCatch({
        train_models_for_gene(
          gene_data = args$gene_data,
          gene_name = args$gene_name,
          gene_set_name = args$gene_set,
          output_base_dir = args$set_output_dir,
          n_trees = args$RF_N_TREES,
          random_seed = args$SEED_MODEL,
          glmnet_lambda = args$GLMNET_LAMBDA,
          save_trained_models = args$SAVE_TRAINED_MODELS
        )
      }, error = function(e) {
        data.frame(
          Gene = args$gene_name,
          Error = as.character(e$message),
          stringsAsFactors = FALSE
        )
      })
    })
  }

  if (NUM_CORES <= 1) {
    cat("Using serial processing (1 core).
")
    return(run_serial())
  }

  # Batch size, workers and number of batches
  genes_per_batch <- min(GENES_PER_BATCH, n_total_genes)
  n_workers <- min(NUM_CORES, genes_per_batch)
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

  # Gene indices of each batch; results in gene order
  batch_indices <- split(1:n_total_genes, ceiling(seq_along(1:n_total_genes) / genes_per_batch))

  all_results <- vector("list", n_total_genes)
  names(all_results) <- vapply(args_list, function(x) x$gene_name, character(1))

  cluster_type <- "PSOCK"

  # Environment shipped to the workers: helpers, settings and the training function
  worker_export_env <- new.env(parent = baseenv())
  worker_export_env$scale_mm <- scale_mm
  worker_export_env$rmse <- rmse
  worker_export_env$r2 <- r2
  worker_export_env$sp <- sp
  worker_export_env$pe <- pe
  worker_export_env$pred_df <- pred_df
  worker_export_env$scmp_current_rss_mb <- scmp_current_rss_mb
  worker_export_env$scmp_start_resource_monitor <- scmp_start_resource_monitor
  worker_export_env$scmp_stop_resource_monitor <- scmp_stop_resource_monitor
  worker_export_env$scmp_with_resource_monitor <- scmp_with_resource_monitor
  worker_export_env$RF_NUM_THREADS <- RF_NUM_THREADS
  worker_export_env$SAMPLE_NAME <- SAMPLE_NAME
  worker_export_env$train_models_for_gene <- train_models_for_gene
  # Worker call: one BLAS thread, fit one gene, error row on failure
  worker_export_env$process_wrapper <- function(args) {
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1"
    )
    loadNamespace("Matrix")

    tryCatch({
      train_models_for_gene(
        gene_data = args$gene_data,
        gene_name = args$gene_name,
        gene_set_name = args$gene_set,
        output_base_dir = args$set_output_dir,
        n_trees = args$RF_N_TREES,
        random_seed = args$SEED_MODEL,
        glmnet_lambda = args$GLMNET_LAMBDA,
        save_trained_models = args$SAVE_TRAINED_MODELS
      )
    }, error = function(e) {
      data.frame(
        Gene = args$gene_name,
        Error = as.character(e$message),
        stringsAsFactors = FALSE
      )
    })
  }

  # Helpers bound to the worker environment
  for (fn_name in c("scale_mm", "rmse", "r2", "sp", "pe", "pred_df", "scmp_current_rss_mb", "scmp_start_resource_monitor", "scmp_stop_resource_monitor", "scmp_with_resource_monitor", "train_models_for_gene", "process_wrapper")) {
    environment(worker_export_env[[fn_name]]) <- worker_export_env
  }

  for (batch_idx in seq_along(batch_indices)) {
    cat(sprintf("
--- Batch %d/%d ---
", batch_idx, n_batches))

    # Genes of this batch
    batch_genes_idx <- batch_indices[[batch_idx]]
    batch_genes <- args_list[batch_genes_idx]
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
        batch_genes[[1]]$set_output_dir,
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

      results <- parallel::parLapply(cl, batch_genes, worker_export_env$process_wrapper)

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
      run_serial(batch_genes)
    })

    # Batch results stored; speed and estimated time remaining
    all_results[batch_genes_idx] <- batch_results

    batch_end_time <- Sys.time()
    batch_elapsed <- as.numeric(difftime(batch_end_time, batch_start_time, units = "secs"))
    genes_per_sec <- n_genes_in_batch / batch_elapsed

    cat(sprintf("Batch %d completed in %.1f seconds (%.2f genes/sec)
",
                batch_idx, batch_elapsed, genes_per_sec))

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

# Generate predictions from a fitted OLS model
pred_df <- function(fit, X) {
  if (is.null(fit)) {
    return(rep(NA_real_, nrow(X)))
  }

  as.numeric(stats::predict(fit, as.data.frame(X)))
}

# ============================================================================
# MAIN TRAINING FUNCTION FOR ONE GENE
# ============================================================================

train_models_for_gene <- function(gene_data, gene_name, gene_set_name, output_base_dir, 
                                  n_trees = 500, random_seed = 123, glmnet_lambda = "lambda.min",
                                  save_trained_models = TRUE) {
  
  # Extract data
  # Train, validation and test features, targets and cells
  X_tr <- gene_data$train$X
  y_tr <- gene_data$train$y
  cells_tr <- gene_data$train$cells
  
  X_va <- gene_data$validation$X
  y_va <- gene_data$validation$y
  cells_va <- gene_data$validation$cells
  
  X_te <- gene_data$test$X
  y_te <- gene_data$test$y
  cells_te <- gene_data$test$cells
  
  # Feature names before scaling
  original_features <- colnames(X_tr)
  
  # Scale features
  # Min-max scaling with training min and range (zero-range columns set to 0)
  mins   <- apply(as.matrix(X_tr), 2, min, na.rm = TRUE)
  maxs   <- apply(as.matrix(X_tr), 2, max, na.rm = TRUE)
  ranges <- maxs - mins
  zerov <- which(!is.finite(ranges) | ranges == 0)
  if (length(zerov)) ranges[zerov] <- 1
  
  X_tr <- scale_mm(X_tr, mins, ranges, zerov)
  X_va <- scale_mm(X_va, mins, ranges, zerov)
  X_te <- scale_mm(X_te, mins, ranges, zerov)
  
  # Cells as row names
  rownames(X_tr) <- cells_tr
  rownames(X_va) <- cells_va
  rownames(X_te) <- cells_te
  
  # Train models
  # Each model fit timed, with its peak memory
  set.seed(random_seed)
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
  
  # OLS
  # OLS on all features (NULL when the fit fails)
  ols <- time_model("OLS", tryCatch({
    df_tr <- data.frame(y = y_tr, as.data.frame(X_tr), check.names = FALSE)
    stats::lm(y ~ ., data = df_tr, model = FALSE, x = FALSE, y = FALSE, qr = TRUE)
  },
    error = function(e) NULL
  ))
  
  # Ridge
  # glmnet models: 10-fold CV over lambda, features already scaled
  rid <- time_model("Ridge", tryCatch(
    glmnet::cv.glmnet(X_tr, y_tr, alpha = 0, family = "gaussian", standardize = FALSE),
    error = function(e) NULL
  ))
  
  # Lasso
  las <- time_model("Lasso", tryCatch(
    glmnet::cv.glmnet(X_tr, y_tr, alpha = 1, family = "gaussian", standardize = FALSE),
    error = function(e) NULL
  ))
  
  # Elastic Net
  ene <- time_model("ElasticNet", tryCatch(
    glmnet::cv.glmnet(X_tr, y_tr, alpha = 0.5, family = "gaussian", standardize = FALSE),
    error = function(e) NULL
  ))
  
  # Random Forest
  # Random forest: mtry = features/3, impurity importance
  rf <- time_model("RandomForest", tryCatch(
    ranger::ranger(
      x = X_tr, y = y_tr,
      mtry = max(1, floor(ncol(X_tr)/3)),
      num.trees = n_trees,
      seed = random_seed,
      importance = "impurity",
      num.threads = RF_NUM_THREADS,
      write.forest = TRUE
    ),
    error = function(e) NULL
  ))
  
  # Generate predictions
  # Predictions of each split (NA when the model failed); glmnet at the chosen lambda
  make_preds <- function(model_type, model_obj) {
    if (is.null(model_obj)) {
      return(list(
        train = rep(NA_real_, nrow(X_tr)),
        val = rep(NA_real_, nrow(X_va)),
        test = rep(NA_real_, nrow(X_te))
      ))
    }
    
    if (model_type == "OLS") {
      tr <- pred_df(model_obj, X_tr)
      va <- pred_df(model_obj, X_va)
      te <- pred_df(model_obj, X_te)
    } else if (model_type == "RF") {
      tr <- as.numeric(stats::predict(model_obj, data = as.data.frame(X_tr))$predictions)
      va <- as.numeric(stats::predict(model_obj, data = as.data.frame(X_va))$predictions)
      te <- as.numeric(stats::predict(model_obj, data = as.data.frame(X_te))$predictions)
    } else {
      tr <- as.numeric(stats::predict(model_obj, X_tr, s = glmnet_lambda))
      va <- as.numeric(stats::predict(model_obj, X_va, s = glmnet_lambda))
      te <- as.numeric(stats::predict(model_obj, X_te, s = glmnet_lambda))
    }
    
    return(list(train = tr, val = va, test = te))
  }
  
  # Predictions of each model
  ols_preds <- make_preds("OLS", ols)
  ridge_preds <- make_preds("Ridge", rid)
  lasso_preds <- make_preds("Lasso", las)
  enet_preds <- make_preds("ENet", ene)
  rf_preds <- make_preds("RF", rf)
  
  # Calculate metrics
  # RMSE, R2, Pearson and Spearman of each split
  calc_metrics <- function(name, preds) {
    dplyr::bind_rows(
      data.frame(Model = name, Split = "Train",
                 RMSE = rmse(y_tr, preds$train),
                 R2 = r2(y_tr, preds$train),
                 Pearson = pe(y_tr, preds$train),
                 Spearman = sp(y_tr, preds$train)),
      data.frame(Model = name, Split = "Val",
                 RMSE = rmse(y_va, preds$val),
                 R2 = r2(y_va, preds$val),
                 Pearson = pe(y_va, preds$val),
                 Spearman = sp(y_va, preds$val)),
      data.frame(Model = name, Split = "Test",
                 RMSE = rmse(y_te, preds$test),
                 R2 = r2(y_te, preds$test),
                 Pearson = pe(y_te, preds$test),
                 Spearman = sp(y_te, preds$test))
    )
  }
  
  # Metrics of all models, with gene, set and feature information
  all_metrics <- dplyr::bind_rows(
    calc_metrics("OLS", ols_preds),
    calc_metrics("Ridge", ridge_preds),
    calc_metrics("Lasso", lasso_preds),
    calc_metrics("ElasticNet", enet_preds),
    calc_metrics("RandomForest", rf_preds)
  )
  
  all_metrics$Gene <- gene_name
  all_metrics$GeneSet <- gene_set_name
  all_metrics$N_Features <- gene_data$n_hvg_features
  all_metrics$Feature_Type <- "RNA_only"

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
  
  # Save results
  # Gene output folder
  gene_output_dir <- file.path(output_base_dir, gene_name)
  dir.create(gene_output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Metrics saved; fit time and memory per model saved as model_resource_usage.csv
  utils::write.csv(all_metrics, file.path(gene_output_dir, "metrics.csv"), row.names = FALSE)
  if (length(model_timings) > 0) {
    resource_usage <- do.call(rbind, model_timings)
    resource_usage$Sample <- SAMPLE_NAME
    resource_usage$Gene <- gene_name
    resource_usage$GeneSet <- gene_set_name
    resource_usage$Feature_Type <- "RNA_only"
    resource_usage$N_Features <- ncol(X_tr)
    resource_usage$N_Train <- nrow(X_tr)
    resource_usage$N_Validation <- nrow(X_va)
    resource_usage$N_Test <- nrow(X_te)
    resource_usage$Recorded_At <- as.character(Sys.time())
    utils::write.csv(resource_usage, file.path(gene_output_dir, "model_resource_usage.csv"), row.names = FALSE)
  }
  
  # Save predictions
  # Observed and predicted values per cell, one file per split
  preds_train <- data.frame(
    cell = cells_tr,
    actual = y_tr,
    OLS = ols_preds$train,
    Ridge = ridge_preds$train,
    Lasso = lasso_preds$train,
    ElasticNet = enet_preds$train,
    RandomForest = rf_preds$train
  )
  utils::write.csv(preds_train, file.path(gene_output_dir, "predictions_train.csv"), row.names = FALSE)
  
  preds_val <- data.frame(
    cell = cells_va,
    actual = y_va,
    OLS = ols_preds$val,
    Ridge = ridge_preds$val,
    Lasso = lasso_preds$val,
    ElasticNet = enet_preds$val,
    RandomForest = rf_preds$val
  )
  utils::write.csv(preds_val, file.path(gene_output_dir, "predictions_val.csv"), row.names = FALSE)
  
  preds_test <- data.frame(
    cell = cells_te,
    actual = y_te,
    OLS = ols_preds$test,
    Ridge = ridge_preds$test,
    Lasso = lasso_preds$test,
    ElasticNet = enet_preds$test,
    RandomForest = rf_preds$test
  )
  utils::write.csv(preds_test, file.path(gene_output_dir, "predictions_test.csv"), row.names = FALSE)

  # Fitted models saved: best by validation R2, then Spearman, then RMSE
  if (isTRUE(save_trained_models)) {
    validation_metrics <- all_metrics[
      all_metrics$Split == "Val" & all_metrics$Model %in% names(available_models),
      c("Model", "RMSE", "R2", "Spearman"),
      drop = FALSE
    ]

    # NA metrics ranked last
    if (nrow(validation_metrics) > 0) {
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
          feature_type = "RNA_only",
          saved_at = Sys.time(),
          random_seed = random_seed,
          n_trees = n_trees,
          glmnet_lambda = glmnet_lambda,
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
  
  # Save RF importance
  if (!is.null(rf)) {
    # Impurity importance per feature, highest first, saved as rf_importance.csv
    rf_importance <- data.frame(
      Feature = colnames(X_tr),
      Importance = rf$variable.importance,
      Original_Feature = original_features
    )
    rf_importance <- rf_importance[order(rf_importance$Importance, decreasing = TRUE), ]
    utils::write.csv(rf_importance, file.path(gene_output_dir, "rf_importance.csv"), row.names = FALSE)
  }
  
  return(all_metrics)
}

# ============================================================================
# PRINT CONFIGURATION
# ============================================================================
# Settings and output folders
print_config()
print_output_directories()

# Create output directories
create_output_directories()

# Save fitted models unless SAVE_TRAINED_MODELS is FALSE
SAVE_TRAINED_MODELS <- if (exists("SAVE_TRAINED_MODELS", inherits = TRUE)) {
  isTRUE(get("SAVE_TRAINED_MODELS", inherits = TRUE))
} else {
  TRUE
}

# Step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 070: Model Training (scRNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat(sprintf("Dimensionality Reduction Method: %s\n", DIM_REDUCTION_METHOD))
cat(sprintf("Output directory: %s\n", OUTPUT_MODELS_LINEAR_DIR))
cat(sprintf("Save trained models: %s\n\n", if (SAVE_TRAINED_MODELS) "yes" else "no"))

# Parallel processing setup
cat(sprintf("Using %d cores for parallel processing\n\n", NUM_CORES))

set.seed(SEED_MODEL)

# ============================================================================
# DETERMINE WHICH GENE SETS TO PROCESS
# ============================================================================
cat("=== Determining gene sets to process ===\n\n")

# Gene sets with a feature file; "both" = all of them, otherwise the one requested
available_gene_sets <- list.dirs(OUTPUT_FEATURES_DIR, recursive = FALSE, full.names = FALSE)
available_gene_sets <- available_gene_sets[file.exists(file.path(
  OUTPUT_FEATURES_DIR, available_gene_sets, "gene_specific_features.rds"
))]
gene_sets_to_process <- if (MODEL_GENE_SET == "both") {
  available_gene_sets
} else {
  intersect(available_gene_sets, MODEL_GENE_SET)
}
if (length(gene_sets_to_process) == 0) {
  stop("Requested gene set not found under OUTPUT_FEATURES_DIR: ", MODEL_GENE_SET)
}
cat(sprintf("\nWill process %d gene set(s): %s\n", 
            length(gene_sets_to_process), paste(gene_sets_to_process, collapse = ", ")))

# ============================================================================
# PROCESS EACH GENE SET
# ============================================================================

all_results <- list()

for (gene_set in gene_sets_to_process) {
  
  cat("\n")
  cat("=", rep("=", 70), "\n", sep = "")
  cat(sprintf("PROCESSING GENE SET: %s\n", gene_set))
  cat("=", rep("=", 70), "\n\n", sep = "")
  
  # Load features
  # Features of every gene in the set
  features_file <- file.path(OUTPUT_FEATURES_DIR, gene_set, "gene_specific_features.rds")
  gene_features <- readRDS(features_file)
  
  cat(sprintf("Loaded %d genes from %s\n", length(gene_features), gene_set))
  
  # Create output directory for this gene set
  # Output folder of the set
  set_output_dir <- file.path(OUTPUT_MODELS_LINEAR_DIR, gene_set)
  if (!dir.exists(set_output_dir)) {
    dir.create(set_output_dir, recursive = TRUE)
  }
  
  # Train models for all genes in parallel
  cat(sprintf("\nTraining models for %d genes...\n", length(gene_features)))
  
  # Train models in parallel
  # Arguments of each gene fit
  gene_names <- names(gene_features)
  
  # Prepare a list of arguments for each gene
  args_list <- lapply(gene_names, function(gene_name) {
    list(
      gene_name = gene_name,
      gene_data = gene_features[[gene_name]],
      gene_set = gene_set,
      set_output_dir = set_output_dir,
      RF_N_TREES = RF_N_TREES,
      SEED_MODEL = SEED_MODEL,
      GLMNET_LAMBDA = GLMNET_LAMBDA,
      SAVE_TRAINED_MODELS = SAVE_TRAINED_MODELS
    )
  })
  
  # All genes fitted (batches on a cluster, or serially)
  results_list <- run_genes_with_fallback(args_list, environment())
  
  # Combine results
  # One table of metrics; genes that failed reported and dropped
  results_df <- dplyr::bind_rows(results_list)
  
  # Filter out error rows
  if ("Error" %in% colnames(results_df)) {
    errors <- results_df[!is.na(results_df$Error), ]
    if (nrow(errors) > 0) {
      cat(sprintf("\nWarning: %d genes failed to train:\n", nrow(errors)))
      print(head(errors))
    }
    results_df <- results_df[is.na(results_df$Error) | !("Error" %in% colnames(results_df)), ]
  }
  
  # Save aggregated results
  # Metrics of all genes saved as aggregated_metrics.csv
  agg_file <- file.path(set_output_dir, "aggregated_metrics.csv")
  utils::write.csv(results_df, agg_file, row.names = FALSE)
  cat(sprintf("\nSaved aggregated metrics: %s\n", agg_file))
  
  if (nrow(results_df) > 0 && "R2" %in% colnames(results_df)) {
    # Per model and split: genes, medians and means of the metrics; saved as summary_statistics.csv
    summary_stats_gene_set <- results_df %>%
      group_by(Model, Split) %>%
      summarise(
        N_Genes = n_distinct(Gene),
        Median_R2 = median(R2, na.rm = TRUE),
        Median_RMSE = median(RMSE, na.rm = TRUE),
        Median_Pearson = median(Pearson, na.rm = TRUE),
        Median_Spearman = median(Spearman, na.rm = TRUE),
        Mean_R2 = mean(R2, na.rm = TRUE),
        SD_R2 = sd(R2, na.rm = TRUE),
        Mean_RMSE = mean(RMSE, na.rm = TRUE),
        Mean_Pearson = mean(Pearson, na.rm = TRUE),
        Mean_Spearman = mean(Spearman, na.rm = TRUE),
        .groups = "drop"
      )

    summary_file_gene_set <- file.path(set_output_dir, "summary_statistics.csv")
    utils::write.csv(summary_stats_gene_set, summary_file_gene_set, row.names = FALSE)
    cat(sprintf("Saved summary statistics: %s\n", summary_file_gene_set))

    # Test-set summary printed
    cat("\nPerformance Summary (Test Set, median-based):\n")
    print(
      summary_stats_gene_set %>%
        filter(Split == "Test") %>%
        select(Model, Split, N_Genes, Median_Pearson, Median_R2, SD_R2, Median_RMSE, Median_Spearman),
      n = Inf
    )
  }
  
  all_results[[gene_set]] <- results_df
  
  cat(sprintf("\n✓ Completed %s gene set: %d genes processed\n", gene_set, length(gene_names)))
}

# ============================================================================
# GENERATE SUMMARY PLOTS
# ============================================================================
cat("\n=== Generating summary plots ===\n\n")

# Plots folder (created if missing)
plots_dir <- file.path(OUTPUT_MODELS_LINEAR_DIR, "plots")
if (!dir.exists(plots_dir)) {
  dir.create(plots_dir, recursive = TRUE)
}

# Combine all results
# Metrics of all gene sets; test set for the plots
combined_results <- dplyr::bind_rows(all_results, .id = "GeneSet_ID")

if (nrow(combined_results) > 0 && "R2" %in% colnames(combined_results)) {
  
  # Filter to test set only for main plots
  test_results <- combined_results %>%
    filter(Split == "Test")
  
  # ----------------------------------------------------------------------------
  # 1. R² DISTRIBUTION BY MODEL (Test Set)
  # ----------------------------------------------------------------------------
  # Test R2 per model
  p_r2_box <- ggplot(test_results, aes(x = Model, y = R2, fill = Model)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    scale_fill_manual(values = model_colors) +
    labs(
      x = "Model",
      y = expression(R^2),
      title = "Model Performance Comparison (Test Set)",
      subtitle = sprintf("%s | %s | n=%d genes", SAMPLE_NAME, DIMRED_METHOD_SUFFIX, 
                         length(unique(test_results$Gene)))
    ) +
    theme_pub() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Saved as PNG and PDF
  save_plot(p_r2_box, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_r2_by_model_boxplot")),
                        width = 10, height = 6)
  
  # ----------------------------------------------------------------------------
  # 2. R² DISTRIBUTION BY MODEL AND GENE SET
  # ----------------------------------------------------------------------------
  if (length(unique(test_results$GeneSet)) > 1) {
    # Test R2 per model, one panel per gene set
    p_r2_facet <- ggplot(test_results, aes(x = Model, y = R2, fill = Model)) +
      geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      scale_fill_manual(values = model_colors) +
      facet_wrap(~ GeneSet) +
      labs(
        x = "Model",
        y = expression(R^2),
        title = "Model Performance by Gene Set (Test Set)",
        subtitle = sprintf("%s | %s", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
      ) +
      theme_pub() +
      theme(legend.position = "none",
            axis.text.x = element_text(angle = 45, hjust = 1))
    
    save_plot(p_r2_facet, 
              file.path(plots_dir, paste0(SAMPLE_NAME, "_r2_by_model_geneset")),
              width = 14, height = 6)
  }
  
  # ----------------------------------------------------------------------------
  # 3. SPEARMAN CORRELATION BY MODEL
  # ----------------------------------------------------------------------------
  # Test Spearman per model
  p_sp_box <- ggplot(test_results, aes(x = Model, y = Spearman, fill = Model)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    scale_fill_manual(values = model_colors) +
    labs(
      x = "Model",
      y = "Spearman Correlation",
      title = "Spearman Correlation by Model (Test Set)",
      subtitle = sprintf("%s | %s", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
    ) +
    theme_pub() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  save_plot(p_sp_box, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_spearman_by_model_boxplot")),
            width = 10, height = 6)
  
  # ----------------------------------------------------------------------------
  # 4. TRAIN VS TEST R² (Overfitting Check)
  # ----------------------------------------------------------------------------
  # Train vs test R2 per gene and model
  train_test_comparison <- combined_results %>%
    filter(Split %in% c("Train", "Test")) %>%
    select(Gene, GeneSet, Model, Split, R2) %>%
    pivot_wider(names_from = Split, values_from = R2, names_prefix = "R2_")
  
  # Train vs test R2 with the diagonal
  p_overfit <- ggplot(train_test_comparison, aes(x = R2_Train, y = R2_Test, color = Model)) +
    geom_point(alpha = 0.4, size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
    scale_color_manual(values = model_colors) +
    labs(
      x = expression(R^2 ~ "(Train)"),
      y = expression(R^2 ~ "(Test)"),
      title = "Train vs Test Performance (Overfitting Check)",
      subtitle = sprintf("%s | Points below diagonal = overfitting", SAMPLE_NAME)
    ) +
    theme_pub() +
    coord_fixed()
  
  save_plot(p_overfit, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_train_vs_test_r2")),
            width = 10, height = 10)
  
  # ----------------------------------------------------------------------------
  # 5. BEST MODEL PER GENE
  # ----------------------------------------------------------------------------
  # Best model per gene by test R2; genes per best model
  best_per_gene <- test_results %>%
    group_by(Gene, GeneSet) %>%
    slice_max(order_by = R2, n = 1) %>%
    ungroup()
  
  best_model_counts <- best_per_gene %>%
    count(Model, GeneSet) %>%
    mutate(Model = factor(Model, levels = names(model_colors)))
  
  # Bars labeled with the gene counts
  p_best_model <- ggplot(best_model_counts, aes(x = Model, y = n, fill = Model)) +
    geom_col(color = "black", alpha = 0.8) +
    geom_text(aes(label = n), vjust = -0.5, size = 4, fontface = "bold") +
    scale_fill_manual(values = model_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(
      x = "Model",
      y = "Number of Genes",
      title = "Best Model per Gene (by Test R²)",
      subtitle = sprintf("%s | %s", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
    ) +
    theme_pub() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  save_plot(p_best_model, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_best_model_per_gene")),
            width = 10, height = 6)
  
  # ----------------------------------------------------------------------------
  # 6. R² HISTOGRAM
  # ----------------------------------------------------------------------------
  # Histogram of test R2, one panel per model
  p_r2_hist <- ggplot(test_results, aes(x = R2, fill = Model)) +
    geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    scale_fill_manual(values = model_colors) +
    facet_wrap(~ Model, ncol = 5) +
    labs(
      x = expression(R^2),
      y = "Number of Genes",
      title = "Distribution of Test R² by Model",
      subtitle = sprintf("%s | %s", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
    ) +
    theme_pub() +
    theme(legend.position = "none")
  
  save_plot(p_r2_hist, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_r2_histogram_by_model")),
            width = 14, height = 5)
  
  # ----------------------------------------------------------------------------
  # 7. SUMMARY STATISTICS TABLE
  # ----------------------------------------------------------------------------
  # Per model: medians, means and number of genes with R2 > 0; saved and printed
  summary_stats <- test_results %>%
    group_by(Model) %>%
    summarise(
      Median_Pearson = median(Pearson, na.rm = TRUE),
      Median_R2 = median(R2, na.rm = TRUE),
      Median_Spearman = median(Spearman, na.rm = TRUE),
      Median_RMSE = median(RMSE, na.rm = TRUE),
      Mean_Pearson = mean(Pearson, na.rm = TRUE),
      Mean_R2 = mean(R2, na.rm = TRUE),
      SD_R2 = sd(R2, na.rm = TRUE),
      Mean_Spearman = mean(Spearman, na.rm = TRUE),
      Mean_RMSE = mean(RMSE, na.rm = TRUE),
      N_Positive_R2 = sum(R2 > 0, na.rm = TRUE),
      .groups = "drop"
    )
  
  summary_file <- file.path(plots_dir, paste0(SAMPLE_NAME, "_model_summary_stats.csv"))
  utils::write.csv(summary_stats, summary_file, row.names = FALSE)
  cat(sprintf("Saved summary statistics: %s\n", summary_file))
  
  # Print summary
  cat("\n=== MODEL PERFORMANCE SUMMARY (Test Set, median-based) ===\n\n")
  print(summary_stats %>% select(
    Model, Median_Pearson, Median_R2, SD_R2, Median_Spearman, Median_RMSE, N_Positive_R2
  ))
}

# ============================================================================
# FINAL SUMMARY
# ============================================================================
cat("\n")
# Completion banner and outputs
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 050 COMPLETE (scRNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Model training completed for all gene sets\n\n")

cat("Models trained:\n")
cat("  - OLS (Ordinary Least Squares)\n")
cat("  - Ridge Regression (L2)\n")
cat("  - Lasso Regression (L1)\n")
cat("  - Elastic Net (L1 + L2)\n")
cat("  - Random Forest\n")

cat("\nOutput files per gene:\n")
cat("  - metrics.csv (train/val/test performance)\n")
cat("  - predictions_train.csv\n")
cat("  - predictions_val.csv\n")
cat("  - predictions_test.csv\n")
cat("  - rf_importance.csv (Random Forest feature importance)\n")
if (SAVE_TRAINED_MODELS) {
  cat("  - trained_models.rds (validation-best model + all fitted models + preprocessing metadata)\n")
}

cat("\nAggregated results:\n")
for (gene_set in gene_sets_to_process) {
  cat(sprintf("  - %s/aggregated_metrics.csv\n", gene_set))
}

cat("\nplots saved in plots/ directory\n")

cat("\nNext: Run 06_neural_network.R\n")
