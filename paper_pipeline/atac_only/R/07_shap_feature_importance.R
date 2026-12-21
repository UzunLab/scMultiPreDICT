#!/usr/bin/env Rscript
# ============================================================================
# Step 07: SHAP Feature Importance for Saved Models
# ============================================================================
# Computes SHAP feature importance for one gene using either:
#   - TreeSHAP for RandomForest from Step 05 trained_models.rds, when present
#   - KernelExplainer for DeepNN from Step 06 best_model.keras
#
# RandomForest behavior is artifact-first. If trained_models.rds does not
# contain a fitted RandomForest, set --rf-retrain-if-missing TRUE to retrain
# only that gene's RandomForest from gene_specific_features.rds.
#
# Usage:
#   Rscript 07_shap_feature_importance.R --config /path/config.R \
#     --gene Sox2 --gene-set HVG --backend deepnn
#
#   Rscript 07_shap_feature_importance.R --config /path/config.R \
#     --gene Sox2 --gene-set HVG --backend random_forest \
#     --rf-retrain-if-missing TRUE
# ============================================================================

# Record start time
start_time <- Sys.time()

# Folder of this script, taken from the --file= argument ("." if not run with Rscript)
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  "."
}

# Print the command-line help text
print_usage <- function() {
  cat("
SHAP Feature Importance

Usage:
  Rscript 07_shap_feature_importance.R --gene GENE [options]

Options:
  --config PATH                  Dataset config.R. Defaults to SCMULTIPREDICT_CONFIG.
  --gene GENE                    Target gene to explain. Required.
  --gene-set SET                 Target-set label. Defaults from MODEL_GENE_SET.
  --backend BACKEND              deepnn, random_forest, rf, nn. Defaults from SHAP_MODEL_BACKEND.
  --feature-arm LABEL            ATAC feature arm, e.g. peak_approach or bins_500bp_genomewide.
  --rf-retrain-if-missing BOOL   Retrain only this gene's RF if trained_models.rds lacks RF.
  --background N                 Number of SHAP kmeans background clusters.
  --max-test-cells N             Maximum test cells to explain.
  --nsamples VALUE               KernelExplainer nsamples for DeepNN, e.g. auto or 200.
  --top-n N                      Number of features in the summary bar plot.
  --list-genes                   Print available genes for the selected gene set and exit.
  --help                         Show this help.

Backward-compatible positional form:
  Rscript 07_shap_feature_importance.R GENE [GENE_SET] [BACKEND]
")
}

# TRUE for 1/true/t/yes/y (any case)
parse_bool <- function(x) {
  tolower(trimws(as.character(x))) %in% c("1", "true", "t", "yes", "y")
}

# Parse the command-line options into a list
parse_cli <- function(args) {
  # Defaults for every option
  opts <- list(
    config = NULL,
    gene = NULL,
    gene_set = NULL,
    backend = NULL,
    feature_arm = NULL,
    rf_retrain_if_missing = NULL,
    background = NULL,
    max_test_cells = NULL,
    nsamples = NULL,
    top_n = NULL,
    list_genes = FALSE,
    help = FALSE
  )
  # Arguments without a flag
  positional <- character(0)
  i <- 1L
  # Read each flag and its value
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("--help", "-h")) {
      opts$help <- TRUE
      i <- i + 1L
    } else if (arg %in% c("--config", "-c")) {
      opts$config <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--gene", "-g")) {
      opts$gene <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--gene-set", "--geneset", "-s")) {
      opts$gene_set <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--backend", "--model", "-b")) {
      opts$backend <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--feature-arm", "--feature-approach", "--atac-feature-arm")) {
      opts$feature_arm <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg == "--rf-retrain-if-missing") {
      opts$rf_retrain_if_missing <- parse_bool(args[[i + 1L]])
      i <- i + 2L
    } else if (arg == "--background") {
      opts$background <- as.integer(args[[i + 1L]])
      i <- i + 2L
    } else if (arg == "--max-test-cells") {
      opts$max_test_cells <- as.integer(args[[i + 1L]])
      i <- i + 2L
    } else if (arg == "--nsamples") {
      opts$nsamples <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg == "--top-n") {
      opts$top_n <- as.integer(args[[i + 1L]])
      i <- i + 2L
    } else if (arg == "--list-genes") {
      opts$list_genes <- TRUE
      i <- i + 1L
    } else {
      positional <- c(positional, arg)
      i <- i + 1L
    }
  }

  # Fill gene, gene set and backend from positional arguments if not given as flags
  if (is.null(opts$gene) && length(positional) >= 1L) opts$gene <- positional[[1L]]
  if (is.null(opts$gene_set) && length(positional) >= 2L) opts$gene_set <- positional[[2L]]
  if (is.null(opts$backend) && length(positional) >= 3L) opts$backend <- positional[[3L]]
  opts
}

# Map backend aliases to deepnn or random_forest
normalize_backend <- function(backend) {
  backend <- tolower(trimws(as.character(backend[[1L]])))
  if (backend %in% c("rf", "randomforest", "random_forest", "random-forest")) {
    return("random_forest")
  }
  if (backend %in% c("nn", "deepnn", "deep_nn", "neural_network", "neural-network", "keras")) {
    return("deepnn")
  }
  stop("Unknown SHAP backend: ", backend, ". Use deepnn or random_forest.")
}

# Folder label for a backend
backend_label <- function(backend) {
  switch(
    backend,
    random_forest = "RandomForest",
    deepnn = "DeepNN",
    backend
  )
}

# Value of a config variable, or the default if it is not defined
config_value <- function(name, default = NULL) {
  if (exists(name, inherits = TRUE)) {
    return(get(name, inherits = TRUE))
  }
  default
}

# Number to word for the architecture folder name (One, Two, ...)
number_to_word <- function(n) {
  words <- c("One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten")
  if (!is.na(n) && n >= 1 && n <= length(words)) {
    words[[n]]
  } else {
    as.character(n)
  }
}

# Config path from --config, else SCMULTIPREDICT_CONFIG, else a config next to this script
resolve_config_path <- function(config_arg, script_dir) {
  if (!is.null(config_arg) && nzchar(config_arg)) {
    return(normalizePath(path.expand(config_arg), mustWork = TRUE))
  }

  # Use the config given in SCMULTIPREDICT_CONFIG
  env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
  if (nzchar(env_config)) {
    return(normalizePath(path.expand(env_config), mustWork = TRUE))
  }

  # Fall back to a config in the script folder or the working folder
  candidates <- c(
    file.path(script_dir, "config_template.R"),
    file.path(script_dir, "config.R"),
    "config_template.R",
    "config.R"
  )
  for (candidate in candidates) {
    if (file.exists(candidate)) {
      return(normalizePath(candidate, mustWork = TRUE))
    }
  }

  stop("No config found. Pass --config /path/to/config.R or set SCMULTIPREDICT_CONFIG.")
}

# Feature folder for the arm: the base folder for peaks, else its <feature arm> subfolder if it exists
resolve_feature_input_dir <- function(base_dir, feature_arm = NULL) {
  base_dir <- path.expand(base_dir)
  # First feature-arm label, trimmed (peak_approach if none)
  feature_arm <- if (is.null(feature_arm)) "peak_approach" else trimws(as.character(feature_arm[[1L]]))

  # Peaks or empty label: use the base folder
  if (!nzchar(feature_arm) || identical(feature_arm, "peak_approach")) {
    return(base_dir)
  }
  # Base folder is already the arm folder
  if (identical(basename(base_dir), feature_arm)) {
    return(base_dir)
  }

  # Use the arm subfolder if it exists, else the base folder
  candidate <- file.path(base_dir, feature_arm)
  if (dir.exists(candidate)) {
    return(candidate)
  }

  base_dir
}


# Trimmed feature-arm label, or NULL if empty
normalize_feature_arm <- function(feature_arm) {
  if (is.null(feature_arm)) return(NULL)
  feature_arm <- trimws(as.character(feature_arm[[1L]]))
  if (!nzchar(feature_arm)) return(NULL)
  feature_arm
}

# Feature arm from the command line, else SHAP_FEATURE_ARM, else the config
feature_arm_from_cli_env_or_config <- function(cli_feature_arm = NULL) {
  cli_feature_arm <- normalize_feature_arm(cli_feature_arm)
  if (!is.null(cli_feature_arm)) return(cli_feature_arm)

  env_feature_arm <- normalize_feature_arm(Sys.getenv("SHAP_FEATURE_ARM", unset = ""))
  if (!is.null(env_feature_arm)) return(env_feature_arm)

  if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)) {
    return(normalize_feature_arm(get("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)))
  }
  NULL
}

# TRUE for the default peak arm (NULL, empty or peak_approach)
is_default_peak_arm <- function(feature_arm) {
  is.null(feature_arm) || !nzchar(feature_arm) || identical(feature_arm, "peak_approach")
}

# Set the feature arm and rebuild the model, SHAP and figure folders for it
apply_feature_arm_override <- function(feature_arm) {
  feature_arm <- normalize_feature_arm(feature_arm)
  if (is.null(feature_arm)) return(NULL)

  # Set the arm globally
  ATAC_FEATURE_APPROACH_LABEL <<- feature_arm

  # Rebuild the folders only if all path parts are defined in the config
  required <- c(
    "BASE_RESULTS_DIR", "SAMPLE_NAME", "DIMRED_METHOD_SUFFIX",
    "METACELL_PARAM_DIR", "FEATURE_PARAM_DIR"
  )
  if (all(vapply(required, exists, logical(1), inherits = TRUE))) {
    # Linear/tree model folder for this arm
    if (exists("LINEAR_MODEL_PARAM_DIR", inherits = TRUE)) {
      OUTPUT_MODELS_LINEAR_DIR <<- file.path(
        path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
        "models/LINEAR_AND_TREE_BASED",
        get("SAMPLE_NAME", inherits = TRUE),
        get("DIMRED_METHOD_SUFFIX", inherits = TRUE),
        get("METACELL_PARAM_DIR", inherits = TRUE),
        get("FEATURE_PARAM_DIR", inherits = TRUE),
        get("LINEAR_MODEL_PARAM_DIR", inherits = TRUE),
        feature_arm
      )
    }
    # Neural network model folder for this arm
    if (exists("NN_ARCH_LABEL", inherits = TRUE)) {
      OUTPUT_MODELS_NN_DIR <<- file.path(
        path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
        "models/NEURAL_NETWORKS",
        get("SAMPLE_NAME", inherits = TRUE),
        get("DIMRED_METHOD_SUFFIX", inherits = TRUE),
        get("METACELL_PARAM_DIR", inherits = TRUE),
        get("FEATURE_PARAM_DIR", inherits = TRUE),
        get("NN_ARCH_LABEL", inherits = TRUE),
        feature_arm
      )
    }
    # SHAP and figure folders (the arm is added later)
    OUTPUT_SHAP_DIR <<- file.path(
      path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
      "shap_analysis",
      get("SAMPLE_NAME", inherits = TRUE),
      get("DIMRED_METHOD_SUFFIX", inherits = TRUE),
      get("METACELL_PARAM_DIR", inherits = TRUE),
      get("FEATURE_PARAM_DIR", inherits = TRUE)
    )
    OUTPUT_FIGURES_DIR <<- file.path(
      path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
      "figures",
      get("SAMPLE_NAME", inherits = TRUE),
      get("DIMRED_METHOD_SUFFIX", inherits = TRUE),
      get("METACELL_PARAM_DIR", inherits = TRUE),
      get("FEATURE_PARAM_DIR", inherits = TRUE)
    )
  }

  feature_arm
}

# Add the arm subfolder unless it is the default peak arm or already in the path
feature_arm_output_root <- function(base_dir, feature_arm) {
  base_dir <- path.expand(base_dir)
  if (is_default_peak_arm(feature_arm)) return(base_dir)
  if (identical(basename(base_dir), feature_arm)) return(base_dir)
  file.path(base_dir, feature_arm)
}

# Neural network folder <model dir>/<architecture>/<feature arm>, without repeating a level already in the path
resolve_nn_output_dir <- function(model_dir, arch_label, feature_arm = NULL) {
  model_dir <- path.expand(model_dir)
  feature_arm <- if (is.null(feature_arm)) "" else trimws(as.character(feature_arm[[1L]]))
  leaf <- basename(model_dir)

  # No arm: add only the architecture folder
  if (!nzchar(feature_arm)) {
    if (identical(leaf, arch_label)) return(model_dir)
    return(file.path(model_dir, arch_label))
  }

  # TRUE if the path already ends in a feature-arm folder
  is_feature_arm <- identical(leaf, feature_arm) ||
    identical(leaf, "peak_approach") ||
    grepl("^bins_[0-9]+bp_", leaf)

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

# Min-max scaling with given mins and ranges; zero-variance columns set to 0
scale_mm <- function(M, mn, rg, zv = integer(0)) {
  M <- as.matrix(M)
  M <- sweep(M, 2, mn, "-")
  M <- sweep(M, 2, rg, "/")
  if (length(zv)) M[, zv] <- 0
  M
}

# Scaled train/validation/test matrices for one gene, using saved preprocessing if given
prepare_features_from_gene_data <- function(gene_data, gene_name, preprocessing = NULL) {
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

  # Use row names as cell IDs if none are stored
  if (is.null(cells_tr)) cells_tr <- rownames(X_tr)
  if (is.null(cells_va)) cells_va <- rownames(X_va)
  if (is.null(cells_te)) cells_te <- rownames(X_te)

  # With saved preprocessing: use its feature list, mins and ranges
  if (!is.null(preprocessing) && !is.null(preprocessing$feature_names)) {
    feature_names <- as.character(preprocessing$feature_names)
    # Stop if a saved feature is missing from the feature file
    missing_features <- setdiff(feature_names, colnames(X_tr))
    if (length(missing_features) > 0) {
      stop(
        "Saved model preprocessing expects features not present in gene_specific_features.rds: ",
        paste(utils::head(missing_features, 10), collapse = ", ")
      )
    }

    # Keep the saved features in the saved order
    X_tr <- X_tr[, feature_names, drop = FALSE]
    X_va <- X_va[, feature_names, drop = FALSE]
    X_te <- X_te[, feature_names, drop = FALSE]

    # Saved mins and ranges in feature order
    mins <- preprocessing$mins
    ranges <- preprocessing$ranges
    if (!is.null(names(mins))) mins <- mins[feature_names]
    if (!is.null(names(ranges))) ranges <- ranges[feature_names]
    mins <- as.numeric(mins)
    ranges <- as.numeric(ranges)
    # Stop if they could not be matched to the features
    if (any(!is.finite(mins)) || any(!is.finite(ranges))) {
      stop("Saved preprocessing min/range values could not be aligned to feature names.")
    }

    # Positions of the saved zero-variance features
    zero_var_names <- as.character(preprocessing$zero_variance_features %||% character(0))
    zerov <- which(feature_names %in% zero_var_names)
  } else {
    # Without saved preprocessing: drop the target gene and compute mins and ranges on training cells
    feature_names <- colnames(X_tr)
    target_in_features <- feature_names == gene_name
    if (any(target_in_features)) {
      X_tr <- X_tr[, !target_in_features, drop = FALSE]
      X_va <- X_va[, !target_in_features, drop = FALSE]
      X_te <- X_te[, !target_in_features, drop = FALSE]
      feature_names <- colnames(X_tr)
    }

    # Training min, max and range; zero ranges set to 1
    mins <- apply(as.matrix(X_tr), 2, min, na.rm = TRUE)
    maxs <- apply(as.matrix(X_tr), 2, max, na.rm = TRUE)
    ranges <- maxs - mins
    zerov <- which(!is.finite(ranges) | ranges == 0)
    if (length(zerov)) ranges[zerov] <- 1
  }

  # Min-max scale all splits
  X_tr_s <- scale_mm(X_tr, mins, ranges, zerov)
  X_va_s <- scale_mm(X_va, mins, ranges, zerov)
  X_te_s <- scale_mm(X_te, mins, ranges, zerov)

  # Restore feature names and cell IDs
  colnames(X_tr_s) <- feature_names
  colnames(X_va_s) <- feature_names
  colnames(X_te_s) <- feature_names
  rownames(X_tr_s) <- cells_tr
  rownames(X_va_s) <- cells_va
  rownames(X_te_s) <- cells_te

  # Return scaled matrices, targets, cell IDs, feature names and preprocessing
  list(
    X_train = X_tr_s,
    X_val = X_va_s,
    X_test = X_te_s,
    y_train = as.numeric(y_tr),
    y_val = as.numeric(y_va),
    y_test = as.numeric(y_te),
    cells_train = cells_tr,
    cells_val = cells_va,
    cells_test = cells_te,
    feature_names = feature_names,
    preprocessing = list(mins = mins, ranges = ranges, zero_variance_indices = zerov)
  )
}

# x if not NULL, else y
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Fitted random forest from a saved model bundle (NULL if none)
extract_rf_model_from_bundle <- function(bundle) {
  candidates <- list()

  # Look in every place a random forest may be stored
  if (!is.null(bundle$best_model) &&
      !is.null(bundle$best_model$name) &&
      identical(as.character(bundle$best_model$name), "RandomForest")) {
    candidates$best_model <- bundle$best_model$fit
  }
  if (!is.null(bundle$all_models$RandomForest)) {
    candidates$all_models <- bundle$all_models$RandomForest
  }
  if (!is.null(bundle$models$RandomForest)) {
    candidates$models <- bundle$models$RandomForest
  }
  if (!is.null(bundle$fitted_models$RandomForest)) {
    candidates$fitted_models <- bundle$fitted_models$RandomForest
  }
  if (!is.null(bundle$random_forest)) {
    candidates$random_forest <- bundle$random_forest
  }

  # Keep the first one found
  candidates <- Filter(function(x) !is.null(x), candidates)
  if (length(candidates) == 0) {
    return(NULL)
  }
  candidates[[1L]]
}

# Random subset of test cells: a fraction of the test cells, capped at max_cells
select_test_subset <- function(X_test, cells_test, fraction, max_cells, seed) {
  n_test <- nrow(X_test)
  if (n_test == 0) {
    stop("No test cells are available for SHAP.")
  }

  # Number of cells to keep
  n_by_fraction <- max(1L, floor(n_test * fraction))
  if (is.na(max_cells) || max_cells <= 0L) {
    n_keep <- n_by_fraction
  } else {
    n_keep <- min(n_by_fraction, max_cells)
  }
  n_keep <- min(n_test, max(1L, n_keep))

  # Sample cells with a fixed seed
  set.seed(seed)
  idx <- sort(sample(seq_len(n_test), size = n_keep))
  list(X = X_test[idx, , drop = FALSE], cells = cells_test[idx], index = idx)
}

# Activate the conda env and import numpy, shap and (if needed) TensorFlow
load_python_shap <- function(require_tensorflow = FALSE) {
  suppressMessages(library(reticulate))

  # Activate the configured conda env if set
  conda_env <- config_value("CONDA_ENV_NAME", "")
  if (nzchar(conda_env)) {
    reticulate::use_condaenv(conda_env, required = TRUE)
  }

  # One TensorFlow thread
  Sys.setenv(TF_NUM_INTRAOP_THREADS = "1", TF_NUM_INTEROP_THREADS = "1")
  cat("Python configuration:\n")
  print(reticulate::py_config())

  # Import numpy and shap
  modules <- list(
    np = reticulate::import("numpy", convert = FALSE),
    shap = reticulate::import("shap", convert = FALSE)
  )

  if (isTRUE(require_tensorflow)) {
    modules$tf <- reticulate::import("tensorflow", convert = FALSE)
  }

  modules
}

# KernelExplainer SHAP values for the test cells, with a kmeans background of the training cells
run_kernel_shap <- function(py, predict_fun, X_train, X_test, feature_names,
                            n_background, nsamples) {
  # Double matrices for Python
  X_train <- as.matrix(X_train)
  X_test <- as.matrix(X_test)
  storage.mode(X_train) <- "double"
  storage.mode(X_test) <- "double"

  # Background: kmeans centers of training cells, or all training cells if few
  n_background <- min(nrow(X_train), max(1L, as.integer(n_background)))
  if (nrow(X_train) > n_background) {
    bg_kmeans <- py$shap$kmeans(py$np$array(X_train), as.integer(n_background))
    X_bg_np <- bg_kmeans$data
  } else {
    X_bg_np <- py$np$array(X_train)
  }
  X_test_np <- py$np$array(X_test)

  cat(sprintf("Background samples: %d\n", n_background))
  cat(sprintf("Cells explained: %d\n", nrow(X_test)))
  cat(sprintf("Features explained: %d\n", length(feature_names)))

  # Build the explainer
  explainer <- py$shap$KernelExplainer(predict_fun, X_bg_np)

  # Compute SHAP values with default or given nsamples
  if (is.null(nsamples) || !nzchar(as.character(nsamples))) {
    shap_values <- explainer$shap_values(X_test_np)
  } else {
    nsamples_value <- trimws(as.character(nsamples))
    nsamples_numeric <- suppressWarnings(as.integer(nsamples_value))
    if (!is.na(nsamples_numeric)) {
      shap_values <- explainer$shap_values(X_test_np, nsamples = nsamples_numeric)
    } else {
      shap_values <- explainer$shap_values(X_test_np, nsamples = nsamples_value)
    }
  }

  # Use the first output if a list is returned
  if (inherits(shap_values, "python.builtin.list")) {
    shap_values <- shap_values[[1L]]
  }

  # Drop a trailing dimension of size 1
  shape <- reticulate::py_to_r(shap_values$shape)
  if (length(shape) == 3L && shape[[3L]] == 1L) {
    shap_values <- shap_values$reshape(as.integer(c(shape[[1L]], shape[[2L]])))
  }

  # SHAP values as an R matrix
  shap_vals_r <- reticulate::py_to_r(shap_values)
  shap_vals_r <- as.matrix(shap_vals_r)

  # Transpose if features are in rows
  if (ncol(shap_vals_r) != length(feature_names) &&
      nrow(shap_vals_r) == length(feature_names)) {
    shap_vals_r <- t(shap_vals_r)
  }

  # Stop if the column count does not match the features
  if (ncol(shap_vals_r) != length(feature_names)) {
    stop(
      "SHAP result has ", ncol(shap_vals_r), " columns but expected ",
      length(feature_names), " features."
    )
  }

  colnames(shap_vals_r) <- feature_names
  shap_vals_r
}

# TreeSHAP values of a ranger random forest for the test cells
run_tree_shap_ranger <- function(rf_model, X_train, X_test, feature_names,
                                  n_background, seed) {
  # Stop if treeshap is missing or the model is not a ranger fit
  if (!requireNamespace("treeshap", quietly = TRUE)) {
    stop("Package 'treeshap' is required for RandomForest TreeSHAP.")
  }
  if (!inherits(rf_model, "ranger")) {
    stop("TreeSHAP currently expects a fitted ranger model for RandomForest backend.")
  }

  # Double matrices with feature names
  X_train <- as.matrix(X_train)
  X_test <- as.matrix(X_test)
  storage.mode(X_train) <- "double"
  storage.mode(X_test) <- "double"
  colnames(X_train) <- feature_names
  colnames(X_test) <- feature_names

  # Reference: a random sample of training cells, or all if few
  n_background <- min(nrow(X_train), max(1L, as.integer(n_background)))
  if (nrow(X_train) > n_background) {
    set.seed(seed)
    bg_idx <- sort(sample(seq_len(nrow(X_train)), size = n_background))
    X_ref <- X_train[bg_idx, , drop = FALSE]
  } else {
    X_ref <- X_train
  }

  cat(sprintf("TreeSHAP reference samples: %d\n", nrow(X_ref)))
  cat(sprintf("Cells explained: %d\n", nrow(X_test)))
  cat(sprintf("Features explained: %d\n", length(feature_names)))

  # Data frames for treeshap
  X_ref_df <- data.frame(X_ref, check.names = FALSE)
  X_test_df <- data.frame(X_test, check.names = FALSE)

  # Convert the ranger model and compute SHAP values
  unified_model <- treeshap::ranger.unify(rf_model, X_ref_df)
  shap_result <- treeshap::treeshap(unified_model, X_test_df, interactions = FALSE, verbose = FALSE)
  shap_vals_r <- as.matrix(shap_result$shaps)

  # Transpose if features are in rows
  if (ncol(shap_vals_r) != length(feature_names) &&
      nrow(shap_vals_r) == length(feature_names)) {
    shap_vals_r <- t(shap_vals_r)
  }

  # Stop if the column count does not match the features
  if (ncol(shap_vals_r) != length(feature_names)) {
    stop(
      "TreeSHAP result has ", ncol(shap_vals_r), " columns but expected ",
      length(feature_names), " features."
    )
  }

  colnames(shap_vals_r) <- feature_names
  shap_vals_r
}

# Python or R predictions as a one-column matrix
as_prediction_matrix <- function(preds) {
  if (inherits(preds, "python.builtin.object")) {
    preds <- reticulate::py_to_r(preds)
  }
  preds <- as.numeric(preds)
  if (!length(preds)) {
    stop("Prediction function returned no values.")
  }
  matrix(preds, ncol = 1)
}

# Parse the command-line options
opts <- parse_cli(commandArgs(trailingOnly = TRUE))
# Print help and exit if asked
if (isTRUE(opts$help)) {
  print_usage()
  quit(status = 0)
}
# Stop if no gene is given (except with --list-genes)
if (!isTRUE(opts$list_genes) && (is.null(opts$gene) || !nzchar(opts$gene))) {
  print_usage()
  stop("--gene is required.")
}

# Find and load the config (quietly with --list-genes)
script_dir <- get_script_dir()
config_path <- resolve_config_path(opts$config, script_dir)
if (isTRUE(opts$list_genes)) {
  invisible(utils::capture.output(source(config_path)))
} else {
  cat("Loading configuration from:", config_path, "\n")
  source(config_path)
}

# Target gene and gene set (from the options, else the config, else HVG)
gene_name <- if (!is.null(opts$gene)) trimws(opts$gene) else NULL
gene_set_name <- if (!is.null(opts$gene_set) && nzchar(opts$gene_set)) {
  trimws(opts$gene_set)
} else if (exists("MODEL_GENE_SET", inherits = TRUE) &&
           !identical(MODEL_GENE_SET, "both")) {
  as.character(MODEL_GENE_SET)
} else {
  "HVG"
}

# Backend and its folder label
backend <- normalize_backend(opts$backend %||% config_value("SHAP_MODEL_BACKEND", "deepnn"))
backend_dir <- backend_label(backend)

# SHAP settings from the options, else the config
SHAP_N_BACKGROUND <- opts$background %||% as.integer(config_value("SHAP_N_BACKGROUND", 20L))
SHAP_MAX_TEST_CELLS <- opts$max_test_cells %||% as.integer(config_value("SHAP_MAX_TEST_CELLS", 50L))
SHAP_TEST_FRACTION <- as.numeric(config_value("SHAP_TEST_FRACTION", 0.5))
SHAP_TOP_N_FEATURES <- opts$top_n %||% as.integer(config_value("SHAP_TOP_N_FEATURES", 30L))
SHAP_NSAMPLES <- opts$nsamples %||% as.character(config_value("SHAP_NSAMPLES", "auto"))
SHAP_RANDOM_SEED <- as.integer(config_value("SHAP_RANDOM_SEED", config_value("SEED_MODEL", 123L)))
SHAP_RF_RETRAIN_IF_MISSING <- opts$rf_retrain_if_missing %||%
  parse_bool(config_value("SHAP_RF_RETRAIN_IF_MISSING", FALSE))
SHAP_RF_SAVE_RETRAINED_MODEL <- parse_bool(config_value("SHAP_RF_SAVE_RETRAINED_MODEL", TRUE))

# Default SHAP folder if not defined in the config
if (!exists("OUTPUT_SHAP_DIR", inherits = TRUE)) {
  OUTPUT_SHAP_DIR <- file.path(
    path.expand(config_value("BASE_RESULTS_DIR", ".")),
    "shap_analysis",
    config_value("SAMPLE_NAME", "sample"),
    config_value("DIMRED_METHOD_SUFFIX", "method")
  )
}
# Default figure folder if not defined in the config
if (!exists("OUTPUT_FIGURES_DIR", inherits = TRUE)) {
  OUTPUT_FIGURES_DIR <- file.path(path.expand(OUTPUT_SHAP_DIR), "figures")
}

# SHAP and figure folders from the config path parts
if (all(vapply(c("BASE_RESULTS_DIR", "SAMPLE_NAME", "DIMRED_METHOD_SUFFIX"), exists, logical(1), inherits = TRUE))) {
  path_parts <- c(
    path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
    "shap_analysis",
    get("SAMPLE_NAME", inherits = TRUE),
    get("DIMRED_METHOD_SUFFIX", inherits = TRUE)
  )
  figure_parts <- c(
    path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
    "figures",
    get("SAMPLE_NAME", inherits = TRUE),
    get("DIMRED_METHOD_SUFFIX", inherits = TRUE)
  )
  if (exists("METACELL_PARAM_DIR", inherits = TRUE)) {
    path_parts <- c(path_parts, get("METACELL_PARAM_DIR", inherits = TRUE))
    figure_parts <- c(figure_parts, get("METACELL_PARAM_DIR", inherits = TRUE))
  }
  if (exists("FEATURE_PARAM_DIR", inherits = TRUE)) {
    path_parts <- c(path_parts, get("FEATURE_PARAM_DIR", inherits = TRUE))
    figure_parts <- c(figure_parts, get("FEATURE_PARAM_DIR", inherits = TRUE))
  }
  OUTPUT_SHAP_DIR <- do.call(file.path, as.list(path_parts))
  OUTPUT_FIGURES_DIR <- do.call(file.path, as.list(figure_parts))
}

# Feature arm and the SHAP and figure folders for it
feature_arm <- apply_feature_arm_override(feature_arm_from_cli_env_or_config(opts$feature_arm))
shap_root_dir <- feature_arm_output_root(OUTPUT_SHAP_DIR, feature_arm)
figures_root_dir <- feature_arm_output_root(OUTPUT_FIGURES_DIR, feature_arm)

# Feature file for this arm and gene set
input_dir <- resolve_feature_input_dir(OUTPUT_FEATURES_DIR, feature_arm)
features_rds <- file.path(input_dir, gene_set_name, "gene_specific_features.rds")
# Stop if the feature file is missing
if (!file.exists(features_rds)) {
  stop("Feature file not found: ", features_rds)
}

# Print the available genes and exit if asked
if (isTRUE(opts$list_genes)) {
  gene_features <- readRDS(features_rds)
  cat(paste(names(gene_features), collapse = "\n"))
  cat("\n")
  quit(status = 0)
}

# Load libraries
suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# Print the run settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 070: SHAP Feature Importance\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", config_value("SAMPLE_NAME", "unknown")))
cat(sprintf("  Gene: %s\n", gene_name))
cat(sprintf("  Gene set: %s\n", gene_set_name))
cat(sprintf("  Backend: %s\n", backend_dir))
cat(sprintf("  Feature arm: %s\n", feature_arm %||% "default"))
cat(sprintf("  Feature file: %s\n", features_rds))
cat(sprintf("  SHAP background clusters: %d\n", SHAP_N_BACKGROUND))
cat(sprintf("  Max test cells: %d\n", SHAP_MAX_TEST_CELLS))
cat(sprintf("  Explainer: %s\n", ifelse(identical(backend, "random_forest"), "TreeSHAP", "KernelExplainer")))
cat(sprintf("  SHAP nsamples: %s\n", ifelse(identical(backend, "random_forest"), "not used for TreeSHAP", SHAP_NSAMPLES)))
cat(sprintf("  RF retrain if missing: %s\n", SHAP_RF_RETRAIN_IF_MISSING))
cat("\n")

# Load the per-gene features
gene_features <- readRDS(features_rds)
# Stop if the gene is not in the feature file
if (!gene_name %in% names(gene_features)) {
  stop(
    "Gene '", gene_name, "' not found in gene_specific_features.rds. Available examples: ",
    paste(utils::head(names(gene_features), 10), collapse = ", ")
  )
}
# Data of the target gene
gene_data <- gene_features[[gene_name]]

# Output folders for SHAP values and figures
shap_out_dir <- file.path(path.expand(shap_root_dir), backend_dir, gene_set_name, gene_name)
fig_dir <- file.path(path.expand(figures_root_dir), "SHAP", backend_dir, gene_set_name, gene_name)
dir.create(shap_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Filled by the backend blocks below
model_source <- NULL
model_dir <- NULL
prepared <- NULL
predict_fun <- NULL
shap_explainer <- NULL

# DeepNN backend
if (identical(backend, "deepnn")) {
  # Load Python, shap and TensorFlow
  py <- load_python_shap(require_tensorflow = TRUE)

  # Possible model folders for this architecture and arm
  arch_label <- config_value("NN_ARCH_LABEL", paste0(number_to_word(as.integer(NN_N_HIDDEN_LAYERS)), "_hidden_layer"))
  nn_root_candidates <- unique(c(
    path.expand(OUTPUT_MODELS_NN_DIR),
    resolve_nn_output_dir(OUTPUT_MODELS_NN_DIR, arch_label, feature_arm)
  ))
  # First folder that holds best_model.keras
  nn_gene_dirs <- file.path(nn_root_candidates, gene_set_name, gene_name)
  model_paths <- file.path(nn_gene_dirs, "best_model.keras")
  model_idx <- which(file.exists(model_paths))[1L]
  # Stop if no saved model was found
  if (is.na(model_idx)) {
    stop(
      "DeepNN model not found. Checked:\n  ",
      paste(model_paths, collapse = "\n  ")
    )
  }

  # Model folder
  model_path <- normalizePath(model_paths[[model_idx]], mustWork = TRUE)
  model_dir <- dirname(model_path)
  # Use the saved scaled features if present
  scaled_features_path <- file.path(model_dir, "scaled_features.rds")
  if (file.exists(scaled_features_path)) {
    scaled_features <- readRDS(scaled_features_path)
    prepared <- list(
      X_train = as.matrix(scaled_features$X_train),
      X_val = as.matrix(scaled_features$X_val),
      X_test = as.matrix(scaled_features$X_test),
      cells_train = rownames(scaled_features$X_train),
      cells_val = rownames(scaled_features$X_val),
      cells_test = rownames(scaled_features$X_test),
      feature_names = colnames(scaled_features$X_test)
    )
  } else {
    # Else rebuild the scaled features from the feature file
    cat("scaled_features.rds not found; reconstructing scaled features from gene_specific_features.rds.\n")
    prepared <- prepare_features_from_gene_data(gene_data, gene_name)
  }

  # Load the saved Keras model
  cat("Loading DeepNN model from:", model_path, "\n")
  model <- py$tf$keras$models$load_model(model_path)
  # Prediction function passed to the explainer
  predict_fun <- function(x) {
    as_prediction_matrix(model$predict(x, batch_size = as.integer(1024), verbose = 0L))
  }
  model_source <- "saved_best_model.keras"
  shap_explainer <- "KernelExplainer"
}

# RandomForest backend
if (identical(backend, "random_forest")) {
  # Stop if ranger or treeshap is missing
  if (!requireNamespace("ranger", quietly = TRUE)) {
    stop("Package 'ranger' is required for RandomForest TreeSHAP.")
  }
  if (!requireNamespace("treeshap", quietly = TRUE)) {
    stop("Package 'treeshap' is required for RandomForest TreeSHAP.")
  }

  # Saved model bundle of this gene
  rf_gene_dir <- file.path(path.expand(OUTPUT_MODELS_LINEAR_DIR), gene_set_name, gene_name)
  trained_models_path <- file.path(rf_gene_dir, "trained_models.rds")
  bundle <- NULL
  rf_model <- NULL

  # Read the bundle; if it cannot be read, continue only when retraining is allowed
  if (file.exists(trained_models_path)) {
    bundle <- tryCatch(
      readRDS(trained_models_path),
      error = function(e) {
        if (isTRUE(SHAP_RF_RETRAIN_IF_MISSING)) {
          cat("Could not read trained_models.rds; retraining this gene's RandomForest for SHAP fallback.\n")
          cat(sprintf("  Path: %s\n", trained_models_path))
          cat(sprintf("  Error: %s\n", conditionMessage(e)))
          return(NULL)
        }
        stop(e)
      }
    )
    # Random forest from the bundle, if saved
    if (!is.null(bundle)) {
      rf_model <- extract_rf_model_from_bundle(bundle)
    }
  }

  # Saved RF found: scale features with the saved preprocessing
  if (!is.null(rf_model)) {
    model_source <- "trained_models.rds"
    model_dir <- rf_gene_dir
    prepared <- prepare_features_from_gene_data(gene_data, gene_name, bundle$preprocessing)
  # No saved RF: name of the saved best model, for the error message
  } else {
    selected_model <- if (!is.null(bundle$best_model$name)) {
      as.character(bundle$best_model$name)
    } else {
      "not available"
    }

    # Stop unless retraining is allowed
    if (!isTRUE(SHAP_RF_RETRAIN_IF_MISSING)) {
      stop(
        "RandomForest fit is not available in trained_models.rds for gene '", gene_name, "'.\n",
        "Path checked: ", trained_models_path, "\n",
        "Selected saved model: ", selected_model, "\n",
        "To avoid rerunning the full dataset, rerun this SHAP script with ",
        "--rf-retrain-if-missing TRUE. That retrains only this gene's RandomForest using the same feature file and config parameters."
      )
    }

    # Retrain only this gene's RF on the scaled features
    cat("RandomForest was not saved in trained_models.rds; retraining only this gene's RF.\n")
    prepared <- prepare_features_from_gene_data(
      gene_data,
      gene_name,
      if (!is.null(bundle)) bundle$preprocessing else NULL
    )

    # Random forest with the config settings and mtry = features / 3
    set.seed(as.integer(config_value("SEED_MODEL", 123L)))
    rf_model <- ranger::ranger(
      x = prepared$X_train,
      y = prepared$y_train,
      mtry = max(1L, floor(ncol(prepared$X_train) / 3)),
      num.trees = as.integer(config_value("RF_N_TREES", 500L)),
      seed = as.integer(config_value("SEED_MODEL", 123L)),
      importance = "impurity",
      num.threads = as.integer(config_value("RF_NUM_THREADS", 1L)),
      write.forest = TRUE
    )
    model_source <- "gene_level_retrained_random_forest"
    model_dir <- rf_gene_dir
  }

  # Save a retrained RF next to the SHAP results if asked
  shap_explainer <- "TreeSHAP_ranger"

  if (identical(model_source, "gene_level_retrained_random_forest") &&
      isTRUE(SHAP_RF_SAVE_RETRAINED_MODEL)) {
    saveRDS(
      list(
        model = rf_model,
        source = model_source,
        gene = gene_name,
        gene_set = gene_set_name,
        saved_at = Sys.time(),
        note = "Retrained only for SHAP fallback; full Step 05 was not rerun."
      ),
      file.path(shap_out_dir, "retrained_random_forest_for_shap.rds"),
      compress = "xz"
    )
  }
}

# Test cells to explain
subset <- select_test_subset(
  prepared$X_test,
  prepared$cells_test %||% rownames(prepared$X_test),
  SHAP_TEST_FRACTION,
  SHAP_MAX_TEST_CELLS,
  SHAP_RANDOM_SEED
)

# TreeSHAP for RF, KernelExplainer for DeepNN
if (identical(backend, "random_forest")) {
  shap_vals <- run_tree_shap_ranger(
    rf_model = rf_model,
    X_train = prepared$X_train,
    X_test = subset$X,
    feature_names = prepared$feature_names,
    n_background = SHAP_N_BACKGROUND,
    seed = SHAP_RANDOM_SEED
  )
} else {
  shap_vals <- run_kernel_shap(
    py = py,
    predict_fun = predict_fun,
    X_train = prepared$X_train,
    X_test = subset$X,
    feature_names = prepared$feature_names,
    n_background = SHAP_N_BACKGROUND,
    nsamples = SHAP_NSAMPLES
  )
}

# Feature type: every feature is ATAC in the ATAC-only arm
infer_feature_source <- function(feature) {
  rep("ATAC", length(feature))
}

# Cut labels longer than width and add "..."
shorten_labels <- function(x, width = 42L) {
  x <- as.character(x)
  too_long <- nchar(x) > width
  x[too_long] <- paste0(substr(x[too_long], 1L, width - 3L), "...")
  x
}

# Short labels, numbered if any are duplicated
make_display_labels <- function(features, width = 42L) {
  labels <- shorten_labels(features, width = width)
  if (anyDuplicated(labels)) {
    labels <- paste0(labels, " [", seq_along(labels), "]")
  }
  labels
}

# ggplot theme for the SHAP plots
shap_plot_theme <- function(base_size = 11) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(family = "sans", color = "#000000"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "#333333", linewidth = 0.55),
      axis.line = element_line(color = "#333333", linewidth = 0.45),
      axis.ticks = element_line(color = "#333333", linewidth = 0.4),
      axis.text = element_text(color = "#000000"),
      axis.title = element_text(color = "#000000", size = base_size + 1),
      plot.title = element_text(color = "#000000", size = base_size + 5, hjust = 0, face = "bold"),
      plot.subtitle = element_text(color = "#4D4D4D", size = base_size + 0.5, hjust = 0, margin = margin(b = 8)),
      legend.title = element_text(color = "#000000"),
      legend.text = element_text(color = "#000000"),
      legend.position = "bottom",
      plot.margin = margin(10, 14, 10, 10)
    )
}
# Save a plot as PNG and PDF
save_plot_pair <- function(path_png, plot, width, height, dpi = 450, bg = "white") {
  # HPC-safe plot saving for ATAC SHAP plots.
  # Some compute nodes fail while drawing ggplot/grid text with:
  #   invalid font type
  # Plot files are useful, but plot-saving errors should not kill SHAP jobs.
  path_pdf <- sub("\\.png$", ".pdf", path_png)

  plot <- plot + ggplot2::theme(text = ggplot2::element_text(family = "sans"))

  png_device <- if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png
  } else if (isTRUE(capabilities("cairo"))) {
    function(filename, width, height, units, res, bg, ...) {
      grDevices::png(
        filename = filename, width = width, height = height,
        units = units, res = res, bg = bg, type = "cairo", ...
      )
    }
  } else {
    "png"
  }

  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"

  png_ok <- tryCatch({
    ggplot2::ggsave(
      filename = path_png, plot = plot, width = width, height = height,
      dpi = dpi, bg = bg, device = png_device, limitsize = FALSE
    )
    TRUE
  }, error = function(e) {
    warning("PNG plot save failed for ", path_png, ": ", conditionMessage(e))
    FALSE
  })

  pdf_ok <- tryCatch({
    ggplot2::ggsave(
      filename = path_pdf, plot = plot, width = width, height = height,
      bg = bg, device = pdf_device, limitsize = FALSE
    )
    TRUE
  }, error = function(e) {
    warning("PDF plot save failed for ", path_pdf, ": ", conditionMessage(e))
    FALSE
  })

  if (!png_ok && !pdf_ok) {
    warning("Both PNG and PDF plot saves failed. Continuing without this plot.")
  }

  invisible(c(
    png = if (png_ok) path_png else NA_character_,
    pdf = if (pdf_ok) path_pdf else NA_character_
  ))
}

# Colors for feature type and SHAP direction
source_palette <- c("RNA" = "#4C78A8", "ATAC" = "#59A14F")
direction_palette <- c("Net positive" = "#C44E5C", "Net negative" = "#4C78A8")

# Per-feature mean |SHAP|, mean signed SHAP and fraction of positive and negative values
mean_abs_shap <- colMeans(abs(shap_vals), na.rm = TRUE)
mean_signed_shap <- colMeans(shap_vals, na.rm = TRUE)
positive_fraction <- colMeans(shap_vals > 0, na.rm = TRUE)
negative_fraction <- colMeans(shap_vals < 0, na.rm = TRUE)

# Per-feature importance table
imp_df <- data.frame(
  Gene = gene_name,
  GeneSet = gene_set_name,
  ModelBackend = backend_dir,
  ModelSource = model_source,
  SHAPExplainer = shap_explainer,
  Feature = prepared$feature_names,
  Source = infer_feature_source(prepared$feature_names),
  MeanAbsSHAP = mean_abs_shap,
  MeanSignedSHAP = mean_signed_shap,
  PositiveFraction = positive_fraction,
  NegativeFraction = negative_fraction,
  # Retained for compatibility with existing aggregation scripts.
  MeanSHAP = mean_signed_shap,
  N_Cells_Explained = nrow(subset$X),
  stringsAsFactors = FALSE
)
# Sort by mean |SHAP|, highest first
imp_df <- imp_df[order(imp_df$MeanAbsSHAP, decreasing = TRUE), , drop = FALSE]

# Save the importance table
imp_csv <- file.path(shap_out_dir, "shap_feature_importance.csv")
readr::write_csv(imp_df, imp_csv)

# Save raw SHAP values, feature values and cell IDs
raw_file <- file.path(shap_out_dir, "shap_values_raw.rds")
saveRDS(
  list(
    gene = gene_name,
    gene_set = gene_set_name,
    backend = backend_dir,
    model_source = model_source,
    shap_explainer = shap_explainer,
    model_dir = model_dir,
    shap_values = shap_vals,
    feature_values = as.matrix(subset$X),
    feature_names = prepared$feature_names,
    cell_ids = subset$cells,
    test_row_index = subset$index,
    mean_abs_shap = mean_abs_shap
  ),
  raw_file,
  compress = "xz"
)

# One-row table of the run settings
metadata <- data.frame(
  Gene = gene_name,
  GeneSet = gene_set_name,
  ModelBackend = backend_dir,
  ModelSource = model_source,
  SHAPExplainer = shap_explainer,
  ModelDir = model_dir %||% "",
  FeatureFile = features_rds,
  N_Background = SHAP_N_BACKGROUND,
  N_Test_Cells = nrow(subset$X),
  N_Features = length(prepared$feature_names),
  NSamples = SHAP_NSAMPLES,
  Analysis_Date = as.character(Sys.time()),
  stringsAsFactors = FALSE
)
# Save the metadata
readr::write_csv(metadata, file.path(shap_out_dir, "shap_metadata.csv"))

# Print the top 10 features
cat("\nTop 10 features by mean absolute SHAP:\n")
print(utils::head(imp_df[, c("Feature", "MeanAbsSHAP")], 10))

# Top features for the plots
top_n <- min(SHAP_TOP_N_FEATURES, nrow(imp_df))
plot_df <- imp_df[seq_len(top_n), , drop = FALSE]
plot_df$FeatureLabel <- make_display_labels(plot_df$Feature, width = 44L)
plot_df$FeatureLabel <- factor(plot_df$FeatureLabel, levels = rev(plot_df$FeatureLabel))
# Plot height grows with the number of features
plot_height <- max(5.8, top_n * 0.22)

# Bar plot of mean |SHAP| colored by feature type
plot_path <- file.path(
  fig_dir,
  paste0("shap_summary_", backend_dir, "_", gene_name, ".png")
)
p <- ggplot(plot_df, aes(x = MeanAbsSHAP, y = FeatureLabel, fill = Source)) +
  geom_col(width = 0.72, alpha = 0.95) +
  scale_fill_manual(values = source_palette, na.value = "#8C8C8C") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06)), labels = scales::label_number(accuracy = 0.001)) +
  labs(
    title = gene_name,
    subtitle = sprintf("%s %s feature importance | top %d features", backend_dir, shap_explainer, top_n),
    x = "Mean absolute SHAP value",
    y = NULL,
    fill = "Feature type"
  ) +
  shap_plot_theme(base_size = 11) +
  theme(axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)))
# Save the bar plot
save_plot_pair(plot_path, p, width = 9.5, height = plot_height)

# Lollipop plot of mean signed SHAP for the top features
signed_plot_path <- file.path(
  fig_dir,
  paste0("shap_signed_summary_", backend_dir, "_", gene_name, ".png")
)
signed_df <- plot_df
signed_df$Direction <- ifelse(signed_df$MeanSignedSHAP >= 0, "Net positive", "Net negative")
p_signed <- ggplot(signed_df, aes(y = FeatureLabel)) +
  geom_vline(xintercept = 0, color = "#2F3437", linewidth = 0.35) +
  geom_segment(
    aes(x = 0, xend = MeanSignedSHAP, yend = FeatureLabel, color = Direction),
    linewidth = 0.75, alpha = 0.80
  ) +
  geom_point(
    aes(x = MeanSignedSHAP, color = Direction, size = MeanAbsSHAP),
    alpha = 0.95
  ) +
  scale_color_manual(values = direction_palette) +
  scale_size_continuous(range = c(2.2, 6.2), name = "Mean |SHAP|") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.08)), labels = scales::label_number(accuracy = 0.001)) +
  labs(
    title = paste0(gene_name, " - net SHAP direction"),
    subtitle = sprintf("Top %d features ranked by mean |SHAP|; point size shows importance", top_n),
    x = "Mean signed SHAP value",
    y = NULL,
    color = "Net direction"
  ) +
  shap_plot_theme(base_size = 10.5) +
  theme(
    axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)),
    panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.30),
    legend.box = "horizontal"
  )
# Save the signed plot
save_plot_pair(signed_plot_path, p_signed, width = 10.5, height = plot_height)

# Beeswarm plot of per-cell SHAP values colored by feature value rank
beeswarm_plot_path <- NA_character_
if (top_n > 0L && nrow(subset$X) > 0L) {
  # Top features and their display labels
  beeswarm_features <- plot_df$Feature
  label_lookup <- stats::setNames(as.character(plot_df$FeatureLabel), plot_df$Feature)
  # Per-cell SHAP and feature value rank (0-1) for each top feature
  beeswarm_df <- do.call(rbind, lapply(beeswarm_features, function(feature_name) {
    feature_value <- as.numeric(subset$X[, feature_name])
    relative_value <- rep(NA_real_, length(feature_value))
    finite <- is.finite(feature_value)
    if (any(finite)) {
      relative_value[finite] <- rank(feature_value[finite], ties.method = "average") / sum(finite)
    }
    data.frame(
      Feature = feature_name,
      FeatureLabel = unname(label_lookup[[feature_name]]),
      SHAP = as.numeric(shap_vals[, feature_name]),
      RelativeFeatureValue = relative_value,
      stringsAsFactors = FALSE
    )
  }))
  # Order the labels as in the bar plot
  beeswarm_df$FeatureLabel <- factor(beeswarm_df$FeatureLabel, levels = levels(plot_df$FeatureLabel))
  beeswarm_plot_path <- file.path(
    fig_dir, paste0("shap_beeswarm_", backend_dir, "_", gene_name, ".png")
  )
  # Points jittered vertically, blue for low and red for high feature values
  p_beeswarm <- ggplot(
    beeswarm_df,
    aes(x = SHAP, y = FeatureLabel, color = RelativeFeatureValue)
  ) +
    geom_vline(xintercept = 0, color = "#2F3437", linewidth = 0.35) +
    geom_point(
      position = position_jitter(width = 0, height = 0.17, seed = 123L),
      alpha = 0.72, size = 1.15
    ) +
    scale_color_gradient2(
      low = "#2166AC", mid = "#D9D9D9", high = "#B2182B",
      midpoint = 0.5, limits = c(0, 1),
      breaks = c(0, 1), labels = c("Low", "High"),
      name = "Feature value",
      guide = guide_colorbar(
        direction = "vertical", title.position = "top", title.hjust = 0.5,
        barheight = grid::unit(4.5, "cm"), barwidth = grid::unit(0.35, "cm")
      )
    ) +
    labs(
      title = paste0(gene_name, " - SHAP effects"),
      subtitle = sprintf("%s | top %d features ranked by mean |SHAP|", backend_dir, top_n),
      x = "Signed SHAP value", y = NULL
    ) +
    shap_plot_theme(base_size = 10.5) +
    theme(
      axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)),
      panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.30),
      legend.position = "right",
      legend.title = element_text(size = 9.5),
      legend.text = element_text(size = 8.5)
    )
  # Save the beeswarm plot
  save_plot_pair(beeswarm_plot_path, p_beeswarm, width = 10.5, height = plot_height)
}

# Dependence plots for up to 10 top features
dependence_n <- min(10L, top_n, nrow(imp_df))
dependence_plot_path <- NA_character_
if (dependence_n > 0L && nrow(subset$X) > 0L) {
  # Feature values and SHAP values of these features with cell IDs
  dependence_features <- imp_df$Feature[seq_len(dependence_n)]
  X_dependence <- as.data.frame(as.matrix(subset$X[, dependence_features, drop = FALSE]))
  shap_dependence <- as.data.frame(shap_vals[, dependence_features, drop = FALSE])
  X_dependence$CellID <- subset$cells
  shap_dependence$CellID <- subset$cells

  # Long tables of feature values and SHAP values
  value_long <- tidyr::pivot_longer(
    X_dependence,
    cols = -CellID,
    names_to = "Feature",
    values_to = "FeatureValue"
  )
  shap_long <- tidyr::pivot_longer(
    shap_dependence,
    cols = -CellID,
    names_to = "Feature",
    values_to = "SHAP"
  )
  # Join by cell and feature and add display labels
  dependence_df <- dplyr::left_join(shap_long, value_long, by = c("CellID", "Feature"))
  dependence_labels <- make_display_labels(dependence_features, width = 34L)
  names(dependence_labels) <- dependence_features
  dependence_df$FeatureLabel <- factor(
    dependence_labels[as.character(dependence_df$Feature)],
    levels = dependence_labels
  )

  # SHAP vs feature value, one panel per feature
  dependence_plot_path <- file.path(
    fig_dir,
    paste0("shap_dependence_top_features_", backend_dir, "_", gene_name, ".png")
  )
  p_dependence <- ggplot(dependence_df, aes(x = FeatureValue, y = SHAP, color = FeatureValue)) +
    geom_point(alpha = 0.78, size = 1.45) +
    facet_wrap(~ FeatureLabel, scales = "free_x", ncol = 2) +
    scale_color_viridis_c(option = "viridis", name = "Feature value") +
    labs(
      title = gene_name,
      subtitle = sprintf("%s SHAP dependence | top %d features", backend_dir, dependence_n),
      x = "Scaled feature value",
      y = "SHAP value"
    ) +
    theme_classic(base_size = 10.5, base_family = "sans") +
    theme(
      text = element_text(family = "sans", color = "#000000"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "#333333", linewidth = 0.5),
      axis.line = element_line(color = "#333333", linewidth = 0.4),
      axis.ticks = element_line(color = "#333333", linewidth = 0.35),
      strip.background = element_rect(fill = "#D9D9D9", color = "#666666", linewidth = 0.35),
      strip.text = element_text(size = 10, color = "#000000", family = "sans"),
      plot.title = element_text(color = "#000000", size = 17, hjust = 0, face = "plain"),
      plot.subtitle = element_text(color = "#4D4D4D", size = 12.5, hjust = 0, margin = margin(b = 8)),
      axis.text = element_text(color = "#000000", size = 8.5),
      axis.title = element_text(color = "#000000", size = 11),
      legend.position = "bottom",
      legend.key.width = grid::unit(1.1, "cm"),
      plot.margin = margin(10, 14, 10, 10)
    )
  # Save the dependence plots
  save_plot_pair(dependence_plot_path, p_dependence, width = 10.5, height = max(6.2, ceiling(dependence_n / 2) * 1.85))
}

# Total runtime in minutes
end_time <- Sys.time()
runtime <- difftime(end_time, start_time, units = "mins")

# Print the completion summary and output paths
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 070 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Runtime: %.2f minutes\n", as.numeric(runtime)))
cat("Outputs:\n")
cat(sprintf("  Feature importance: %s\n", imp_csv))
cat(sprintf("  Raw SHAP values:    %s\n", raw_file))
cat(sprintf("  Summary plot:       %s\n", plot_path))
cat(sprintf("  Signed plot:        %s\n", signed_plot_path))
if (!is.na(beeswarm_plot_path)) {
  cat(sprintf("  Beeswarm plot:      %s\n", beeswarm_plot_path))
}
if (!is.na(dependence_plot_path)) {
  cat(sprintf("  Dependence plot:    %s\n", dependence_plot_path))
}
