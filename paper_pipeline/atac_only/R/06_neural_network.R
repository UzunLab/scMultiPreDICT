# ============================================================================
# Step 06: Gene Expression Prediction - Deep Neural Network (ATAC-only)
# ============================================================================
# This script trains deep neural networks to predict gene expression from
# ATAC-derived features and mirrors the original `Step_071` structure so
# outputs, plots and metadata are directly comparable.
#
# Requirements:
#  - `config.R` defines: INPUT_FEATURES_DIR (or OUTPUT_FEATURES_DIR),
#    OUTPUT_MODELS_NN_DIR, MODEL_GENE_SET, SEED_MODEL, NN_* parameters,
#    CONDA_ENV_PYTHON, and optional SAMPLE_NAME, DIMRED_METHOD_SUFFIX.
#  - Conda env with TensorFlow/Keras installed and accessible to reticulate.
#
# Usage:
#   Rscript 06_neural_network.R
# ============================================================================

# Record start time
start_time <- Sys.time()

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
# PYTHON / TENSORFLOW ENVIRONMENT
# ============================================================================
suppressMessages(library(reticulate))

# Use configured conda environment
use_condaenv(CONDA_ENV_R, required = TRUE)
cat("Python configuration:\n")
print(py_config())

# Import TensorFlow and Keras
tf <- reticulate::import("tensorflow", delay_load = TRUE)
keras <- tf$keras

# CPU-friendly thread settings for cluster computing
Sys.setenv(TF_NUM_INTRAOP_THREADS = "1", TF_NUM_INTEROP_THREADS = "1")

# ============================================================================
# LOAD REMAINING LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(matrixStats)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(Cairo)
  library(viridis)
})

# ============================================================================
# PLOTTING SETUP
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
  "RandomForest" = "#D55E00",  # Vermillion
  "DeepNN" = "#CC79A7"         # Reddish purple
)

# Split colors
split_colors <- c(
  "Train" = "#0072B2",
  "Val" = "#E69F00",
  "Test" = "#D55E00"
)

# Publication theme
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

# Min-max scaling for features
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
  suppressWarnings(cor(y, p, method = "spearman", use = "complete.obs"))
}

# Build Keras model with configurable hidden layers
build_keras_model <- function(input_dim, n_units = 256, n_hidden_layers = 3,
                              dropout_rate = 0.1, learning_rate = 1e-3) {
  
  # Empty sequential Keras model
  model <- tf$keras$models$Sequential()
  
  # First hidden layer (with input shape)
  model$add(
    tf$keras$layers$Dense(
      units = as.integer(n_units),
      activation = "relu",
      input_shape = list(as.integer(input_dim))
    )
  )
  if (dropout_rate > 0) {
    model$add(tf$keras$layers$Dropout(rate = dropout_rate))
  }
  
  # Second hidden layer (if n_hidden_layers >= 2)
  if (n_hidden_layers >= 2) {
    model$add(
      tf$keras$layers$Dense(
        units = as.integer(n_units / 2),
        activation = "relu"
      )
    )
    if (dropout_rate > 0) {
      model$add(tf$keras$layers$Dropout(rate = dropout_rate))
    }
  }
  
  # Third hidden layer (if n_hidden_layers >= 3)
  if (n_hidden_layers >= 3) {
    model$add(
      tf$keras$layers$Dense(
        units = as.integer(n_units / 4),
        activation = "relu"
      )
    )
    if (dropout_rate > 0) {
      model$add(tf$keras$layers$Dropout(rate = dropout_rate))
    }
  }
  
  # Output layer
  model$add(
    tf$keras$layers$Dense(
      units = as.integer(1),
      activation = "linear"
    )
  )
  
  # Compile with Adam + MSE
  model$compile(
    optimizer = tf$keras$optimizers$Adam(learning_rate = learning_rate),
    loss = "mse",
    metrics = list("mse")
  )
  
  return(model)
}

# Make the output folders defined in the config
# Create output directories
create_output_directories()

# Set parameters from config
GENE_SET <- MODEL_GENE_SET
RANDOM_SEED <- SEED_MODEL

set.seed(RANDOM_SEED)

# ============================================================================
# PRINT CONFIGURATION
# ============================================================================
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 071: Deep Neural Network Training (ATAC-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", SAMPLE_NAME))
cat(sprintf("  Dimensionality Reduction: %s\n", DIM_REDUCTION_METHOD))
cat(sprintf("  Gene set to process: %s\n", GENE_SET))
cat(sprintf("  Random seed: %d\n", RANDOM_SEED))
cat(sprintf("  Hidden layers: %d\n", NN_N_HIDDEN_LAYERS))
cat(sprintf("  Hidden units: %d\n", NN_HIDDEN_UNITS))
cat(sprintf("  Dropout rate: %.2f\n", NN_DROPOUT_RATE))
cat(sprintf("  Learning rate: %.4f\n", NN_LEARNING_RATE))
cat(sprintf("  Use grid search: %s\n", NN_USE_GRID_SEARCH))
cat(sprintf("  Feature type: HVG features derived from ATAC (ATAC-only)\n"))

# ============================================================================
# MAIN TRAINING FUNCTION FOR ONE GENE
# ============================================================================

train_dl_for_gene <- function(gene_data, gene_name, gene_set_name, output_base_dir) {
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
  
  # -------------------------
  # STEP 1: EXTRACT DATA
  # -------------------------
  # Training features, target and cell IDs
  X_tr <- gene_data$train$X
  y_tr <- gene_data$train$y
  cells_tr <- gene_data$train$cells
  
  # Validation features, target and cell IDs
  X_va <- gene_data$validation$X
  y_va <- gene_data$validation$y
  cells_va <- gene_data$validation$cells
  
  # Test features, target and cell IDs
  X_te <- gene_data$test$X
  y_te <- gene_data$test$y
  cells_te <- gene_data$test$cells
  
  # Feature names of the training matrix
  original_features <- colnames(X_tr)
  
  # Total feature count and HVG feature count
  n_total_features <- ncol(X_tr)
  n_hvg_features <- ifelse(!is.null(gene_data$n_hvg_features), gene_data$n_hvg_features, n_total_features)
  
  cat(sprintf("  Features: %d HVG features\n", n_total_features))
  cat(sprintf("  Train: %d cells, Val: %d cells, Test: %d cells\n",
              nrow(X_tr), nrow(X_va), nrow(X_te)))
  
  # Skip if no features
  if (ncol(X_tr) == 0) {
    cat("  ✗ No predictors left. Skipping gene.\n")
    return(list(gene = gene_name, status = "failed", error = "No predictors"))
  }
  
  # -------------------------
  # STEP 2: SCALE FEATURES
  # -------------------------
  cat("  → Scaling features...\n")
  
  # Per-feature min, max and range on the training cells
  mins <- apply(as.matrix(X_tr), 2, min, na.rm = TRUE)
  maxs <- apply(as.matrix(X_tr), 2, max, na.rm = TRUE)
  ranges <- maxs - mins
  
  # Features with a zero or non-finite range
  zerov <- which(!is.finite(ranges) | ranges == 0)
  
  # Set zero ranges to 1 to avoid dividing by zero
  if (length(zerov)) {
    ranges[zerov] <- 1
    cat(sprintf("    Warning: %d zero-variance features detected\n", length(zerov)))
  }
  
  # Min-max scale all splits with the training min and range
  X_tr <- scale_mm(X_tr, mins, ranges, zerov)
  X_va <- scale_mm(X_va, mins, ranges, zerov)
  X_te <- scale_mm(X_te, mins, ranges, zerov)
  
  # Restore the cell IDs as row names
  rownames(X_tr) <- cells_tr
  rownames(X_va) <- cells_va
  rownames(X_te) <- cells_te
  
  # -------------------------
  # STEP 3: PREPARE TENSORS
  # -------------------------
  # Plain matrices for TensorFlow
  x_tr <- as.matrix(X_tr)
  x_va <- as.matrix(X_va)
  x_te <- as.matrix(X_te)
  
  # Targets as numeric vectors
  y_tr_vec <- as.numeric(y_tr)
  y_va_vec <- as.numeric(y_va)
  y_te_vec <- as.numeric(y_te)
  
  # Check for zero variance in labels
  if (sd(y_tr_vec, na.rm = TRUE) == 0) {
    cat("  ✗ Zero variance in training labels. Skipping gene.\n")
    return(list(gene = gene_name, status = "failed", error = "Zero variance in training labels"))
  }
  
  # Standardize target variable for training stability
  # Training mean and SD of the target (SD set to 1 if 0 or non-finite)
  y_mu <- mean(y_tr_vec, na.rm = TRUE)
  y_sd <- sd(y_tr_vec, na.rm = TRUE)
  if (!is.finite(y_sd) || y_sd == 0) y_sd <- 1
  
  # Standardized targets for training and validation
  y_tr_s <- (y_tr_vec - y_mu) / y_sd
  y_va_s <- (y_va_vec - y_mu) / y_sd
  
  # Convert to TensorFlow tensors
  x_tr_tf <- tf$convert_to_tensor(x_tr, dtype = tf$float32)
  y_tr_tf <- tf$convert_to_tensor(matrix(y_tr_s, ncol = 1), dtype = tf$float32)
  
  x_va_tf <- tf$convert_to_tensor(x_va, dtype = tf$float32)
  y_va_tf <- tf$convert_to_tensor(matrix(y_va_s, ncol = 1), dtype = tf$float32)
  
  x_te_tf <- tf$convert_to_tensor(x_te, dtype = tf$float32)
  
  # -------------------------
  # STEP 4: TRAIN MODEL
  # -------------------------
  # Stays empty if training fails
  training_history <- list()
  
  if (NN_USE_GRID_SEARCH) {
    cat("  → Tuning deep learning model (grid search)...\n")
    
    # All combinations of units, dropout, learning rate and batch size
    grid <- expand.grid(
      n_units = NN_GRID_UNITS,
      dropout_rate = NN_GRID_DROPOUT,
      learning_rate = c(NN_LEARNING_RATE),
      batch_size = NN_GRID_BATCH,
      stringsAsFactors = FALSE
    )
    
    # Grid results and best model so far
    results_grid <- list()
    best_val_RMSE <- Inf
    best_model <- NULL
    best_params <- NULL
    best_history <- NULL
    
    # Train one model per grid combination
    for (i in seq_len(nrow(grid))) {
      params <- grid[i, ]
      
      cat(sprintf("    - Combo %d/%d: units=%d, dropout=%.2f, batch=%d\n",
                  i, nrow(grid), params$n_units, params$dropout_rate, params$batch_size))
      
      # Build the model for this combination
      model <- build_keras_model(
        input_dim = ncol(x_tr),
        n_units = params$n_units,
        n_hidden_layers = NN_N_HIDDEN_LAYERS,
        dropout_rate = params$dropout_rate,
        learning_rate = params$learning_rate
      )
      
      # Fit with early stopping on validation loss; NULL if fitting fails
      history <- tryCatch({
        model$fit(
          x = x_tr_tf,
          y = y_tr_tf,
          validation_data = reticulate::tuple(x_va_tf, y_va_tf),
          batch_size = as.integer(params$batch_size),
          epochs = as.integer(NN_MAX_EPOCHS),
          verbose = 0L,
          callbacks = list(
            tf$keras$callbacks$EarlyStopping(
              monitor = "val_loss",
              patience = as.integer(NN_EARLY_STOP_PATIENCE),
              restore_best_weights = TRUE
            )
          )
        )
      }, error = function(e) {
        cat("      ✗ Training failed: ", e$message, "\n")
        return(NULL)
      })
      
      # Record NA metrics and move on if fitting failed
      if (is.null(history)) {
        results_grid[[i]] <- cbind(params, val_RMSE = NA_real_, val_R2 = NA_real_)
        next
      }
      
      # Validation predictions
      va_pred_s <- as.numeric(model$predict(x_va_tf, batch_size = as.integer(1024)))
      va_pred <- va_pred_s * y_sd + y_mu
      
      # Validation RMSE and R² on the original scale
      val_RMSE <- rmse(y_va_vec, va_pred)
      val_R2 <- r2(y_va_vec, va_pred)
      
      # Store this combination's validation scores
      results_grid[[i]] <- cbind(params, val_RMSE = val_RMSE, val_R2 = val_R2)
      
      # Keep the model with the lowest validation RMSE
      if (!is.na(val_RMSE) && val_RMSE < best_val_RMSE) {
        best_val_RMSE <- val_RMSE
        best_model <- model
        best_params <- params
        best_history <- history
      }
    }
    
    # Use last model if none succeeded
    if (is.null(best_model)) {
      best_model <- model
      best_params <- params
      best_val_RMSE <- ifelse(is.na(val_RMSE), Inf, val_RMSE)
      best_history <- history
    }
    
    # History of the selected model
    training_history <- best_history
    
  } else {
    # Fixed parameters (no grid search)
    cat("  → Training deep learning model (fixed parameters)...\n")
    
    # Fixed hyperparameters from the config
    best_params <- data.frame(
      n_units = NN_HIDDEN_UNITS,
      dropout_rate = NN_DROPOUT_RATE,
      learning_rate = NN_LEARNING_RATE,
      batch_size = NN_BATCH_SIZE
    )
    
    # Build the model with the fixed hyperparameters
    best_model <- build_keras_model(
      input_dim = ncol(x_tr),
      n_units = NN_HIDDEN_UNITS,
      n_hidden_layers = NN_N_HIDDEN_LAYERS,
      dropout_rate = NN_DROPOUT_RATE,
      learning_rate = NN_LEARNING_RATE
    )
    
    # Fit with early stopping on validation loss; NULL if fitting fails
    history <- tryCatch({
      best_model$fit(
        x = x_tr_tf,
        y = y_tr_tf,
        validation_data = reticulate::tuple(x_va_tf, y_va_tf),
        batch_size = as.integer(NN_BATCH_SIZE),
        epochs = as.integer(NN_MAX_EPOCHS),
        verbose = 0L,
        callbacks = list(
          tf$keras$callbacks$EarlyStopping(
            monitor = "val_loss",
            patience = as.integer(NN_EARLY_STOP_PATIENCE),
            restore_best_weights = TRUE
          )
        )
      )
    }, error = function(e) {
      cat("  ✗ Training failed: ", e$message, "\n")
      return(NULL)
    })
    
    # Stop for this gene if fitting failed
    if (is.null(history)) {
      return(list(gene = gene_name, status = "failed", error = "Training failed"))
    }
    
    training_history <- history
    
    # Validation RMSE on the original scale
    va_pred_s <- as.numeric(best_model$predict(x_va_tf, batch_size = as.integer(1024)))
    va_pred <- va_pred_s * y_sd + y_mu
    best_val_RMSE <- rmse(y_va_vec, va_pred)
    # No grid results without grid search
    results_grid <- list()
  }
  
  cat("  → Best DL params:\n")
  print(best_params)
  
  # -------------------------
  # STEP 5: PREDICTIONS & METRICS
  # -------------------------
  cat("  → Generating predictions and metrics...\n")
  
  # Standardized predictions for each split
  pred_tr_s <- as.numeric(best_model$predict(x_tr_tf, batch_size = as.integer(1024)))
  pred_va_s <- as.numeric(best_model$predict(x_va_tf, batch_size = as.integer(1024)))
  pred_te_s <- as.numeric(best_model$predict(x_te_tf, batch_size = as.integer(1024)))
  
  # Rescale to original scale
  pred_tr <- pred_tr_s * y_sd + y_mu
  pred_va <- pred_va_s * y_sd + y_mu
  pred_te <- pred_te_s * y_sd + y_mu
  
  # RMSE, R² and Spearman for each split
  all_metrics <- dplyr::bind_rows(
    data.frame(Model = "DeepNN", Split = "Train", 
               RMSE = rmse(y_tr_vec, pred_tr), R2 = r2(y_tr_vec, pred_tr), 
               Spearman = sp(y_tr_vec, pred_tr)),
    data.frame(Model = "DeepNN", Split = "Val", 
               RMSE = rmse(y_va_vec, pred_va), R2 = r2(y_va_vec, pred_va), 
               Spearman = sp(y_va_vec, pred_va)),
    data.frame(Model = "DeepNN", Split = "Test", 
               RMSE = rmse(y_te_vec, pred_te), R2 = r2(y_te_vec, pred_te), 
               Spearman = sp(y_te_vec, pred_te))
  )
  
  # Gene, gene set, feature count and feature type columns
  all_metrics$Gene <- gene_name
  all_metrics$GeneSet <- gene_set_name
  all_metrics$N_Features <- ncol(x_tr)
  all_metrics$Feature_Type <- "ATAC_only"
  
  # -------------------------
  # STEP 6: SAVE OUTPUTS
  # -------------------------
  # Per-gene output folder
  gene_output_dir <- file.path(output_base_dir, gene_name)
  dir.create(gene_output_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("  → Saving results...\n")
  
  # Save best model
  model_path <- normalizePath(file.path(gene_output_dir, "best_model.keras"), mustWork = FALSE)
  tryCatch({
    best_model$save(model_path)
  }, error = function(e) {
    cat(sprintf("    Warning: Could not save model: %s\n", e$message))
  })
  
  # Save scaled feature matrices
  saveRDS(list(X_train = X_tr, X_val = X_va, X_test = X_te), 
          file.path(gene_output_dir, "scaled_features.rds"))
  
  # Metrics
  # Per-gene metrics
  write_csv(all_metrics, file.path(gene_output_dir, "metrics.csv"))
  # Elapsed time and peak memory for this gene
  timing_elapsed <- proc.time() - gene_timing_start
  gene_resource_stats <- scmp_stop_resource_monitor(gene_resource_monitor)
  # One-row table of time and memory use
  resource_usage <- data.frame(
    Sample = SAMPLE_NAME,
    Gene = gene_name,
    GeneSet = gene_set_name,
    Model = "NeuralNet",
    Timing_Scope = "train_predict_save",
    Wall_Seconds = unname(timing_elapsed[["elapsed"]]),
    User_CPU_Seconds = unname(timing_elapsed[["user.self"]]),
    System_CPU_Seconds = unname(timing_elapsed[["sys.self"]]),
    Max_RSS_MB = gene_resource_stats$Max_RSS_MB,
    Peak_CUDA_Allocated_MB = NA_real_,
    Feature_Type = "ATAC_only",
    N_Features = ncol(x_tr),
    N_Train = nrow(x_tr),
    N_Validation = nrow(x_va),
    N_Test = nrow(x_te),
    Recorded_At = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  # Save the resource use
  write_csv(resource_usage, file.path(gene_output_dir, "model_resource_usage.csv"))
  
  # Predictions
  # Actual and predicted values per cell for each split
  write_csv(data.frame(Cell_ID = cells_tr, Actual = y_tr_vec, DeepNN = pred_tr),
            file.path(gene_output_dir, "predictions_train.csv"))
  write_csv(data.frame(Cell_ID = cells_va, Actual = y_va_vec, DeepNN = pred_va),
            file.path(gene_output_dir, "predictions_val.csv"))
  write_csv(data.frame(Cell_ID = cells_te, Actual = y_te_vec, DeepNN = pred_te),
            file.path(gene_output_dir, "predictions_test.csv"))
  
  # Grid search results
  if (NN_USE_GRID_SEARCH && length(results_grid) > 0) {
    grid_df <- do.call(rbind, results_grid)
    write_csv(grid_df, file.path(gene_output_dir, "grid_search_results.csv"))
  }
  
  # Training history (if available)
  if (!is.null(training_history)) {
    tryCatch({
      # Training and validation loss per epoch
      hist_df <- data.frame(
        epoch = seq_along(training_history$history$loss),
        loss = unlist(training_history$history$loss),
        val_loss = unlist(training_history$history$val_loss)
      )
      write_csv(hist_df, file.path(gene_output_dir, "training_history.csv"))
    }, error = function(e) {
      cat(sprintf("    Warning: Could not save training history: %s\n", e$message))
    })
  }
  
  # Metadata
  # One-row table of gene, data sizes and chosen hyperparameters
  metadata <- data.frame(
    Gene = gene_name,
    GeneSet = gene_set_name,
    N_Total_Features = n_total_features,
    N_HVG_Features = n_hvg_features,
    N_Train_Cells = nrow(x_tr),
    N_Val_Cells = nrow(x_va),
    N_Test_Cells = nrow(x_te),
    N_Zero_Variance_Features = length(zerov),
    N_Hidden_Layers = NN_N_HIDDEN_LAYERS,
    Best_n_units = best_params$n_units,
    Best_dropout_rate = best_params$dropout_rate,
    Best_batch_size = best_params$batch_size,
    Best_val_RMSE = best_val_RMSE,
    RandomSeed = RANDOM_SEED,
    Feature_Type = "ATAC_only",
    Analysis_Date = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  # Save the metadata
  write_csv(metadata, file.path(gene_output_dir, "analysis_metadata.csv"))
  
  cat("  ✓ Saved DL outputs for gene:", gene_name, "\n")
  
  # Return the status, metrics and metadata
  return(list(gene = gene_name, status = "success", metrics = all_metrics, metadata = metadata))
}

# ============================================================================
# AGGREGATE RESULTS FUNCTION
# ============================================================================

aggregate_results <- function(results, output_dir, gene_set_name) {
  
  cat(sprintf("\n=== Aggregating results for %s ===\n", gene_set_name))
  
  # Stop if there are no results
  if (length(results) == 0) {
    cat("No results to aggregate.\n")
    return(NULL)
  }
  
  # Metrics of the genes that succeeded
  metrics <- dplyr::bind_rows(lapply(results, function(x) {
    if (x$status == "success") x$metrics else NULL
  }))
  
  # Save metrics and summary when any gene succeeded
  if (nrow(metrics) > 0) {
    write_csv(metrics, file.path(output_dir, "all_genes_combined_metrics.csv"))
    cat(sprintf("  ✓ Saved combined metrics for %d genes\n", dplyr::n_distinct(metrics$Gene)))
    
    # Median and mean metrics per model and split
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
    
    # Save the summary
    write_csv(summary, file.path(output_dir, "summary_statistics.csv"))
    cat("  ✓ Saved summary statistics\n")
    
    # Print the test-set summary
    cat("\nPerformance Summary (Test Set, median-based):\n")
    print(
      summary %>%
        filter(Split == "Test") %>%
        select(Model, Split, N_Genes, Median_R2, SD_R2, Median_RMSE, Median_Spearman),
      n = Inf
    )
  }
  
  # Status and name of each gene
  statuses <- sapply(results, function(x) x$status)
  genes <- sapply(results, function(x) x$gene)
  
  # Save the per-gene status
  status_report <- data.frame(Gene = genes, Status = statuses, GeneSet = gene_set_name)
  write_csv(status_report, file.path(output_dir, "processing_status.csv"))
  cat("  ✓ Saved processing status report\n")
  
  # Count successes and failures
  n_success <- sum(statuses == "success")
  n_failed <- sum(statuses != "success")
  cat(sprintf("\nProcessing Summary: %d succeeded, %d failed\n", n_success, n_failed))
  
  return(list(metrics = metrics, summary = summary, status_report = status_report))
}

# ============================================================================
# SUMMARY PLOTS
# ============================================================================

generate_summary_plots <- function(all_results, output_dir) {
  
  cat("\n=== Generating summary plots ===\n\n")
  
  # Folder for the plots
  plots_dir <- file.path(output_dir, "plots")
  if (!dir.exists(plots_dir)) {
    dir.create(plots_dir, recursive = TRUE)
  }
  
  # Combine all metrics
  # Combine metrics across gene sets
  all_metrics <- dplyr::bind_rows(lapply(all_results, function(x) {
    if (!is.null(x$metrics)) x$metrics else NULL
  }))
  
  # Stop if there is nothing to plot
  if (nrow(all_metrics) == 0) {
    cat("No metrics to plot.\n")
    return(NULL)
  }
  
  # Test-split rows only
  test_results <- all_metrics %>% filter(Split == "Test")
  
  # ----------------------------------------------------------------------------
  # 1. R² DISTRIBUTION (Test Set)
  # ----------------------------------------------------------------------------
  # Histogram of test R² with the median as a red line
  p_r2_hist <- ggplot(test_results, aes(x = R2)) +
    geom_histogram(bins = 30, fill = model_colors["DeepNN"], color = "black", alpha = 0.7) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = median(test_results$R2, na.rm = TRUE), 
               linetype = "solid", color = "red", linewidth = 1) +
    labs(
      x = expression(R^2),
      y = "Number of Genes",
      title = "Deep Neural Network: Test R² Distribution",
      subtitle = sprintf("%s | %s | Median R² = %.3f", SAMPLE_NAME, DIMRED_METHOD_SUFFIX,
                         median(test_results$R2, na.rm = TRUE)),
      caption = "Red line = median"
    ) +
    theme_pub()
  
  # Save the histogram
  save_plot(p_r2_hist, 
                         file.path(plots_dir, paste0(SAMPLE_NAME, "_nn_r2_histogram")),
                         width = 10, height = 6)
  
  # ----------------------------------------------------------------------------
  # 2. R² BY SPLIT (Train vs Val vs Test)
  # ----------------------------------------------------------------------------
  # Box plot of R² per split
  p_r2_split <- ggplot(all_metrics, aes(x = Split, y = R2, fill = Split)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    scale_fill_manual(values = split_colors) +
    labs(
      x = "Data Split",
      y = expression(R^2),
      title = "Deep Neural Network: Performance by Split",
      subtitle = sprintf("%s | %s", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
    ) +
    theme_pub() +
    theme(legend.position = "none")
  
  # Save the box plot
  save_plot(p_r2_split, 
                         file.path(plots_dir, paste0(SAMPLE_NAME, "_nn_r2_by_split")),
                         width = 8, height = 6)
  
  # ----------------------------------------------------------------------------
  # 3. TRAIN VS TEST R² (Overfitting Check)
  # ----------------------------------------------------------------------------
  # One row per gene with train and test R²
  train_test <- all_metrics %>%
    filter(Split %in% c("Train", "Test")) %>%
    select(Gene, GeneSet, Split, R2) %>%
    pivot_wider(names_from = Split, values_from = R2, names_prefix = "R2_")
  
  # Train vs test R² with the identity line
  p_overfit <- ggplot(train_test, aes(x = R2_Train, y = R2_Test)) +
    geom_point(alpha = 0.5, size = 2, color = model_colors["DeepNN"]) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
    geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.5) +
    labs(
      x = expression(R^2 ~ "(Train)"),
      y = expression(R^2 ~ "(Test)"),
      title = "Train vs Test Performance (Overfitting Check)",
      subtitle = sprintf("%s | Points below diagonal = overfitting", SAMPLE_NAME)
    ) +
    theme_pub() +
    coord_fixed()
  
  # Save the scatter plot
  save_plot(p_overfit, 
                         file.path(plots_dir, paste0(SAMPLE_NAME, "_nn_train_vs_test_r2")),
                         width = 8, height = 8)
  
  # ----------------------------------------------------------------------------
  # 4. SPEARMAN CORRELATION DISTRIBUTION
  # ----------------------------------------------------------------------------
  # Histogram of test Spearman with the median as a red line
  p_sp_hist <- ggplot(test_results, aes(x = Spearman)) +
    geom_histogram(bins = 30, fill = model_colors["DeepNN"], color = "black", alpha = 0.7) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = median(test_results$Spearman, na.rm = TRUE), 
               linetype = "solid", color = "red", linewidth = 1) +
    labs(
      x = "Spearman Correlation",
      y = "Number of Genes",
      title = "Deep Neural Network: Test Spearman Distribution",
      subtitle = sprintf("%s | Median = %.3f", SAMPLE_NAME, 
                         median(test_results$Spearman, na.rm = TRUE)),
      caption = "Red line = median"
    ) +
    theme_pub()
  
  # Save the histogram
  save_plot(p_sp_hist, 
                         file.path(plots_dir, paste0(SAMPLE_NAME, "_nn_spearman_histogram")),
                         width = 10, height = 6)
  
  # ----------------------------------------------------------------------------
  # 5. R² VS SPEARMAN SCATTER
  # ----------------------------------------------------------------------------
  # Test R² vs Spearman with a linear fit
  p_r2_sp <- ggplot(test_results, aes(x = R2, y = Spearman)) +
    geom_point(alpha = 0.5, size = 2, color = model_colors["DeepNN"]) +
    geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.5) +
    labs(
      x = expression(R^2),
      y = "Spearman Correlation",
      title = "R² vs Spearman Correlation (Test Set)",
      subtitle = sprintf("%s | Deep Neural Network", SAMPLE_NAME)
    ) +
    theme_pub()
  
  # Save the scatter plot
  save_plot(p_r2_sp, 
                         file.path(plots_dir, paste0(SAMPLE_NAME, "_nn_r2_vs_spearman")),
                         width = 8, height = 8)
  
  # ----------------------------------------------------------------------------
  # 6. SUMMARY STATS TABLE
  # ----------------------------------------------------------------------------
  # Summary statistics of test metrics
  summary_stats <- test_results %>%
    summarise(
      N_Genes = n(),
      Median_R2 = median(R2, na.rm = TRUE),
      Median_RMSE = median(RMSE, na.rm = TRUE),
      Median_Spearman = median(Spearman, na.rm = TRUE),
      Mean_R2 = mean(R2, na.rm = TRUE),
      SD_R2 = sd(R2, na.rm = TRUE),
      Min_R2 = min(R2, na.rm = TRUE),
      Max_R2 = max(R2, na.rm = TRUE),
      N_Positive_R2 = sum(R2 > 0, na.rm = TRUE),
      Pct_Positive_R2 = mean(R2 > 0, na.rm = TRUE) * 100,
      Mean_Spearman = mean(Spearman, na.rm = TRUE),
      Mean_RMSE = mean(RMSE, na.rm = TRUE)
    )
  
  # Save the summary statistics
  summary_file <- file.path(plots_dir, paste0(SAMPLE_NAME, "_nn_summary_stats.csv"))
  write.csv(summary_stats, summary_file, row.names = FALSE)
  cat(sprintf("Saved summary statistics: %s\n", summary_file))
  
  # Print the main summary columns
  cat("\n=== DEEP NEURAL NETWORK SUMMARY (Test Set, median-based) ===\n\n")
  print(summary_stats %>% select(
    N_Genes, Median_R2, SD_R2, Min_R2, Max_R2,
    N_Positive_R2, Pct_Positive_R2, Median_Spearman, Median_RMSE
  ))
  
  return(list(test_results = test_results, summary_stats = summary_stats))
}

# ============================================================================
# MAIN EXECUTION
# ============================================================================

# Helper function to convert number to word for folder naming
number_to_word <- function(n) {
  words <- c("One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten")
  if (n >= 1 && n <= 10) {
    return(words[n])
  } else {
    return(as.character(n))
  }
}

# Create architecture folder name based on hidden layers
arch_folder <- paste0(number_to_word(NN_N_HIDDEN_LAYERS), "_hidden_layer")
cat(sprintf("\nArchitecture: %s (%d hidden layers)\n", arch_folder, NN_N_HIDDEN_LAYERS))

# Output folder <model dir>/<architecture>/<feature arm>, without repeating a level already in the path
resolve_nn_output_dir <- function(model_dir, arch_label, feature_arm) {
  model_dir <- path.expand(model_dir)
  # Last folder of the model path
  leaf <- basename(model_dir)
  # TRUE if the path already ends in a feature-arm folder (peak_approach or bins_*)
  is_feature_arm <- identical(leaf, "peak_approach") || grepl("^bins_[0-9]+bp_", leaf)

  # Path ends in a feature arm: build from its parent folder
  if (is_feature_arm) {
    parent_dir <- dirname(model_dir)
    if (identical(basename(parent_dir), arch_label)) {
      return(file.path(parent_dir, feature_arm))
    }
    return(file.path(parent_dir, arch_label, feature_arm))
  }

  # Path ends in the architecture folder: add only the feature arm
  if (identical(leaf, arch_label)) {
    return(file.path(model_dir, feature_arm))
  }

  # Otherwise add both the architecture and the feature arm
  file.path(model_dir, arch_label, feature_arm)
}

# Feature-arm label from the config, else peak_approach
nn_feature_arm <- if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)) {
  as.character(ATAC_FEATURE_APPROACH_LABEL)
} else {
  "peak_approach"
}

# Input and output directories
input_dir <- path.expand(OUTPUT_FEATURES_DIR)
output_dir <- resolve_nn_output_dir(OUTPUT_MODELS_NN_DIR, arch_folder, nn_feature_arm)

cat(sprintf("\nInput directory: %s\n", input_dir))
cat(sprintf("Output directory: %s\n", output_dir))

# Auto-detect gene sets by looking for subdirectories with feature files
# Subfolders of the input folder
available_gene_sets <- list.dirs(input_dir, recursive = FALSE, full.names = FALSE)
# Keep those that contain a feature file
available_gene_sets <- available_gene_sets[file.exists(file.path(
  input_dir, available_gene_sets, "gene_specific_features.rds"
))]

# Keep all gene sets or only the one set in the config
# Filter based on config setting
if (GENE_SET == "both") {
  gene_sets_to_process <- available_gene_sets
} else {
  gene_sets_to_process <- intersect(available_gene_sets, GENE_SET)
}

# Stop if no gene set is available
if (length(gene_sets_to_process) == 0) {
  stop("No gene sets found! Please run Step_060 first to extract features.")
}

cat(sprintf("\nAvailable gene sets: %s\n", paste(available_gene_sets, collapse = ", ")))
cat(sprintf("Gene sets to process: %s\n", paste(gene_sets_to_process, collapse = ", ")))

# Store all results for summary plots
all_gene_set_results <- list()

# Process each gene set
for (gene_set_name in gene_sets_to_process) {
  
  # Print a header for this gene set
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Processing Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")
  
  # Feature file and output folder for this gene set
  feature_file <- file.path(input_dir, gene_set_name, "gene_specific_features.rds")
  set_output_dir <- file.path(output_dir, gene_set_name)
  
  # Skip the gene set if its feature file is missing
  if (!file.exists(feature_file)) {
    cat(sprintf("ERROR: Feature file not found: %s\n", feature_file))
    cat("Skipping this gene set.\n")
    next
  }
  
  # Make the output folder
  if (!dir.exists(set_output_dir)) {
    dir.create(set_output_dir, recursive = TRUE)
  }
  
  # Load the per-gene features
  cat(sprintf("\nLoading features from: %s\n", feature_file))
  gene_features <- readRDS(feature_file)
  cat(sprintf("Loaded features for %d genes\n", length(gene_features)))
  
  # Per-gene results and gene count
  results <- list()
  n_genes <- length(gene_features)
  
  cat(sprintf("\nProcessing %d genes...\n", n_genes))
  
  # Train one model per gene
  idx <- 0
  for (gene_name in names(gene_features)) {
    idx <- idx + 1
    gene_data <- gene_features[[gene_name]]
    
    cat(sprintf("\n[%d/%d] Gene: %s\n", idx, n_genes, gene_name))
    
    # Train this gene; record a failure if an error occurs
    result <- tryCatch({
      train_dl_for_gene(gene_data, gene_name, gene_set_name, set_output_dir)
    }, error = function(e) {
      cat(sprintf("  ✗ ERROR: %s\n", e$message))
      return(list(gene = gene_name, status = "failed", error = e$message))
    })
    
    # Store this gene's result
    results[[gene_name]] <- result
  }
  
  # Combine and save the gene set results
  cat("\n", paste(rep("-", 70), collapse = ""), "\n")
  agg_results <- aggregate_results(results, set_output_dir, gene_set_name)
  
  # Keep the combined results for the summary plots
  all_gene_set_results[[gene_set_name]] <- agg_results
  
  cat(sprintf("\n>>> Completed %s gene set <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")
}

# Generate summary plots across all gene sets
generate_summary_plots(all_gene_set_results, output_dir)

# ============================================================================
# COMPLETION MESSAGE
# ============================================================================

# Total runtime in minutes
end_time <- Sys.time()
runtime <- difftime(end_time, start_time, units = "mins")

# Print the completion summary
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 060 COMPLETE (ATAC-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat(sprintf("Total runtime: %.2f minutes\n\n", as.numeric(runtime)))

cat("Model trained:\n")
cat(sprintf("  - DeepNN (%d hidden layers, ReLU activation)\n", NN_N_HIDDEN_LAYERS))
cat(sprintf("  - Architecture: %d → %d → %d → 1\n", 
            NN_HIDDEN_UNITS, NN_HIDDEN_UNITS/2, NN_HIDDEN_UNITS/4))
cat(sprintf("  - Dropout: %.1f%%\n", NN_DROPOUT_RATE * 100))
cat(sprintf("  - Feature type: HVG features derived from ATAC (ATAC-only)\n"))

cat("\nMetrics calculated:\n")
cat("  - RMSE (Root Mean Squared Error)\n")
cat("  - R² (Coefficient of Determination)\n")
cat("  - Spearman Correlation\n")

cat("\nOutput directory:", output_dir, "\n\n")

cat("Output structure per gene:\n")
cat("  ├── best_model.keras (trained Keras model)\n")
cat("  ├── metrics.csv\n")
cat("  ├── predictions_train.csv\n")
cat("  ├── predictions_val.csv\n")
cat("  ├── predictions_test.csv\n")
cat("  ├── training_history.csv\n")
cat("  ├── grid_search_results.csv (if grid search enabled)\n")
cat("  ├── scaled_features.rds\n")
cat("  └── analysis_metadata.csv\n")

cat("\nPublication-ready plots saved in plots/ directory\n")

cat("\nNext: Compare all models (linear + neural network) or proceed to analysis\n")
