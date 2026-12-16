#!/usr/bin/env Rscript
# ============================================================================
# Step_06a: Cross-Dataset Neural Network Generalization
# ============================================================================
# Run cross-dataset neural-network generalization in one of two modes:
# (1) refit on the source dataset after aligning the shared predictor space
# with the external dataset, or (2) reuse the saved source neural network and
# apply it directly to the external dataset when feature identities are
# compatible.
#
# Example:
#   Rscript combined/R/06a_cross_dataset_neural_network.R \
#     --train-config /path/to/configs/combined/E7.5_rep1/config.R \
#     --test-config /path/to/configs/combined/E7.5_rep2/config.R \
#     --gene-set HVG \
#     --feature-arm bins_500bp_genomewide \
#     --model-mode pretrained
# ============================================================================

start_time <- Sys.time()

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]),
                                 mustWork = FALSE)))
  }
  "."
}

script_dir <- get_script_dir()
source(file.path(script_dir, "utils", "cross_dataset_utils.R"))

print_help <- function() {
  cat("
Cross-Dataset Neural Network Generalization

Usage:
  Rscript combined/R/06a_cross_dataset_neural_network.R [options]

Required:
  --train-config PATH       Config for the dataset used to train models
  --test-config PATH        Config for the external dataset used for evaluation

Common options:
  --gene-set SET            HVG, Random_genes, or both (default: train config)
  --feature-arm LABEL       peak_approach, peak_consensus, bins_500bp_tss, bins_500bp_genomewide
                            (default: ATAC_FEATURE_APPROACH_LABEL from config)
  --external-splits LIST    External splits to evaluate: test, train,validation,test,
                            or all (default: test)
  --min-common-features N   Skip genes with fewer shared predictors (default: 1)
  --max-genes N             Process only first N shared genes, useful for tests
  --model-mode MODE         refit or pretrained (default: refit)
  --run-label LABEL         Add a path-safe label under the feature arm to avoid
                            overwriting a previous cross-dataset run

Path overrides:
  --train-feature-dir PATH  Use an explicit source feature directory
  --test-feature-dir PATH   Use an explicit external feature directory
  --train-model-dir PATH    Use an explicit source model directory in
                            pretrained mode
  --output-dir PATH         Use an explicit output directory

Neural network options:
  --conda-env NAME          Conda env for TensorFlow (default: CONDA_ENV_NAME)
  --seed N                  Random seed (default: SEED_MODEL)
  --grid-search X           true/false (default: NN_USE_GRID_SEARCH)
  --hidden-units N          Units in first hidden layer
  --hidden-layers N         Number of hidden layers
  --dropout X               Fixed dropout rate
  --learning-rate X         Adam learning rate
  --batch-size N            Fixed batch size
  --max-epochs N            Maximum epochs
  --patience N              Early stopping patience
  --grid-units LIST         Comma-separated units for grid search
  --grid-dropout LIST       Comma-separated dropout values for grid search
  --grid-batch LIST         Comma-separated batch sizes for grid search
  --allow-species-mismatch  Do not stop if configs have different SPECIES
  --save-predictions X      true/false — write per_gene_predictions_combined.csv
                            with Gene/Metacell/Actual/Predicted/Residual per model
                            (default: false)

Outputs:
  all_genes_cross_dataset_metrics.csv
  summary_statistics.csv
  processing_status.csv
  one subdirectory per gene with best_model.keras, metrics, predictions,
  feature_alignment.csv, and metadata
")
}

opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
if (isTRUE(opts$help) || isTRUE(opts$h)) {
  print_help()
  quit(status = 0)
}

if (is.null(opts$train_config) || is.null(opts$test_config)) {
  print_help()
  stop("--train-config and --test-config are required")
}

suppressPackageStartupMessages({
  library(reticulate)
  library(dplyr)
  library(Matrix)
})

train_cfg <- load_pipeline_config(opts$train_config)
test_cfg <- load_pipeline_config(opts$test_config)

train_dataset <- as.character(cfg_get(train_cfg, "SAMPLE_NAME", "train_dataset"))
test_dataset <- as.character(cfg_get(test_cfg, "SAMPLE_NAME", "test_dataset"))
pair_label <- paste0(path_safe_label(train_dataset), "_to_", path_safe_label(test_dataset))

allow_species_mismatch <- parse_bool(opts$allow_species_mismatch, default = FALSE)
train_species <- as.character(cfg_get(train_cfg, "SPECIES", "unknown"))
test_species <- as.character(cfg_get(test_cfg, "SPECIES", "unknown"))
if (!allow_species_mismatch && !identical(train_species, test_species)) {
  stop(sprintf(
    "Train/test species differ (%s vs %s). Use --allow-species-mismatch only if features are already ortholog/homology aligned.",
    train_species, test_species
  ))
}

feature_arm <- resolve_feature_arm_label(train_cfg, opts$feature_arm)
train_feature_dir <- resolve_feature_dir(train_cfg, feature_arm, opts$train_feature_dir)
test_feature_dir <- resolve_feature_dir(test_cfg, feature_arm, opts$test_feature_dir)
MODEL_MODE <- parse_model_mode(opts$model_mode, default = "refit")
run_label <- normalize_run_label(opts$run_label)
output_dir <- resolve_cross_output_dir(
  train_cfg, "NEURAL_NETWORKS", pair_label, feature_arm,
  opts$output_dir, run_label
)
if (!identical(MODEL_MODE, "refit")) {
  output_dir <- append_mode_dir(output_dir, MODEL_MODE)
}
TRAIN_MODEL_DIR <- if (identical(MODEL_MODE, "pretrained")) {
  resolve_source_model_dir(
    train_cfg, "NEURAL_NETWORKS", opts$train_model_dir
  )
} else {
  ""
}

gene_set_arg <- opts$gene_set %||% cfg_get(train_cfg, "MODEL_GENE_SET", "both")
gene_sets_to_process <- resolve_gene_sets_to_process(
  train_feature_dir,
  test_feature_dir,
  gene_set_arg = gene_set_arg,
  config_gene_set = cfg_get(train_cfg, "MODEL_GENE_SET", "both")
)

if (length(gene_sets_to_process) == 0) {
  stop(sprintf(
    paste(
      "No shared gene-set feature files were found.",
      "Train feature dir: %s",
      "Test feature dir:  %s",
      sep = "\n"
    ),
    train_feature_dir, test_feature_dir
  ))
}

parse_numeric_vector <- function(value, default) {
  if (is.null(value) || length(value) == 0) {
    return(default)
  }
  parsed <- suppressWarnings(as.numeric(trimws(unlist(strsplit(
    as.character(value[[1L]]), ","
  )))))
  parsed <- parsed[is.finite(parsed)]
  if (length(parsed) == 0) default else parsed
}

parse_integer_vector <- function(value, default) {
  as.integer(parse_numeric_vector(value, default))
}

RANDOM_SEED <- parse_int(opts$seed, cfg_get(train_cfg, "SEED_MODEL", 123L))
NN_HIDDEN_UNITS <- parse_int(
  opts$hidden_units, cfg_get(train_cfg, "NN_HIDDEN_UNITS", 256L)
)
NN_N_HIDDEN_LAYERS <- parse_int(
  opts$hidden_layers, cfg_get(train_cfg, "NN_N_HIDDEN_LAYERS", 3L)
)
if (!is.finite(NN_N_HIDDEN_LAYERS) || NN_N_HIDDEN_LAYERS < 1L) {
  stop("NN_N_HIDDEN_LAYERS must be a positive integer")
}
if (NN_N_HIDDEN_LAYERS > 3L) {
  stop("06a supports max 3 hidden layers; set NN_N_HIDDEN_LAYERS <= 3")
}
NN_DROPOUT_RATE <- as.numeric(opts$dropout %||% cfg_get(train_cfg, "NN_DROPOUT_RATE", 0.1))
NN_LEARNING_RATE <- as.numeric(opts$learning_rate %||% cfg_get(train_cfg, "NN_LEARNING_RATE", 0.001))
NN_BATCH_SIZE <- parse_int(opts$batch_size, cfg_get(train_cfg, "NN_BATCH_SIZE", 256L))
NN_MAX_EPOCHS <- parse_int(opts$max_epochs, cfg_get(train_cfg, "NN_MAX_EPOCHS", 100L))
NN_EARLY_STOP_PATIENCE <- parse_int(
  opts$patience, cfg_get(train_cfg, "NN_EARLY_STOP_PATIENCE", 10L)
)
NN_USE_GRID_SEARCH <- parse_bool(
  opts$grid_search,
  default = isTRUE(cfg_get(train_cfg, "NN_USE_GRID_SEARCH", TRUE))
)
NN_GRID_UNITS <- parse_integer_vector(
  opts$grid_units, cfg_get(train_cfg, "NN_GRID_UNITS", c(256L))
)
NN_GRID_DROPOUT <- parse_numeric_vector(
  opts$grid_dropout, cfg_get(train_cfg, "NN_GRID_DROPOUT", c(0, 0.1))
)
NN_GRID_BATCH <- parse_integer_vector(
  opts$grid_batch, cfg_get(train_cfg, "NN_GRID_BATCH", c(256L, 512L))
)

external_splits <- parse_split_list(opts$external_splits, default = "test")
min_common_features <- parse_int(opts$min_common_features, default = 1L)
max_genes <- parse_int(opts$max_genes, default = NA_integer_)

conda_env <- as.character(opts$conda_env %||% cfg_get(train_cfg, "CONDA_ENV_NAME", ""))
if (!nzchar(conda_env)) {
  stop("No TensorFlow conda environment configured. Set CONDA_ENV_NAME or pass --conda-env.")
}

use_condaenv(conda_env, required = TRUE)
Sys.setenv(TF_NUM_INTRAOP_THREADS = "1", TF_NUM_INTEROP_THREADS = "1")
tf <- reticulate::import("tensorflow", delay_load = FALSE)

set.seed(RANDOM_SEED)
try(tf$random$set_seed(as.integer(RANDOM_SEED)), silent = TRUE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 06a: Cross-Dataset Neural Network\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Train dataset:        %s\n", train_dataset))
cat(sprintf("External dataset:     %s\n", test_dataset))
cat(sprintf("Feature arm:          %s\n", feature_arm))
cat(sprintf("Model mode:           %s\n", MODEL_MODE))
if (nzchar(run_label)) {
  cat(sprintf("Run label:            %s\n", run_label))
}
cat(sprintf("Train feature dir:    %s\n", train_feature_dir))
cat(sprintf("External feature dir: %s\n", test_feature_dir))
if (identical(MODEL_MODE, "pretrained")) {
  cat(sprintf("Source model dir:     %s\n", TRAIN_MODEL_DIR))
}
cat(sprintf("Output dir:           %s\n", output_dir))
cat(sprintf("Gene sets:            %s\n", paste(gene_sets_to_process, collapse = ", ")))
cat(sprintf("External splits:      %s\n", paste(external_splits, collapse = ", ")))
cat(sprintf("Minimum predictors:   %d\n", min_common_features))
cat(sprintf("Conda environment:    %s\n", conda_env))
cat(sprintf("Random seed:          %d\n", RANDOM_SEED))
cat(sprintf("Hidden layers:        %d\n", NN_N_HIDDEN_LAYERS))
cat(sprintf("Hidden units:         %d\n", NN_HIDDEN_UNITS))
SAVE_PREDICTIONS <- parse_bool(opts$save_predictions, default = FALSE)
cat(sprintf("Grid search:          %s\n", if (NN_USE_GRID_SEARCH) "yes" else "no"))
cat(sprintf("Save predictions:     %s\n\n", if (SAVE_PREDICTIONS) "yes" else "no"))

if (identical(MODEL_MODE, "pretrained") && identical(feature_arm, "rna_only")) {
  cat("NOTE: RNA-only pretrained transfer requires the external dataset to contain\n")
  cat("      the exact saved source predictor gene list. If each dataset used its\n")
  cat("      own HVG predictor list during step 04, pretrained transfer can fail\n")
  cat("      even when the target genes overlap. Use refit mode or a shared-HVG\n")
  cat("      feature extraction setup when exact predictor identity is required.\n\n")
}

build_keras_model <- function(input_dim, n_units = 256, n_hidden_layers = 3,
                              dropout_rate = 0.1, learning_rate = 1e-3) {
  model <- tf$keras$models$Sequential()

  model$add(tf$keras$layers$Dense(
    units = as.integer(n_units),
    activation = "relu",
    input_shape = list(as.integer(input_dim))
  ))
  if (dropout_rate > 0) {
    model$add(tf$keras$layers$Dropout(rate = dropout_rate))
  }

  if (n_hidden_layers >= 2) {
    model$add(tf$keras$layers$Dense(
      units = as.integer(max(1, n_units / 2)),
      activation = "relu"
    ))
    if (dropout_rate > 0) {
      model$add(tf$keras$layers$Dropout(rate = dropout_rate))
    }
  }

  if (n_hidden_layers >= 3) {
    model$add(tf$keras$layers$Dense(
      units = as.integer(max(1, n_units / 4)),
      activation = "relu"
    ))
    if (dropout_rate > 0) {
      model$add(tf$keras$layers$Dropout(rate = dropout_rate))
    }
  }

  model$add(tf$keras$layers$Dense(units = as.integer(1), activation = "linear"))
  model$compile(
    optimizer = tf$keras$optimizers$Adam(learning_rate = learning_rate),
    loss = "mse",
    metrics = list("mse")
  )
  model
}

predict_nn <- function(model, eval_set, y_mu, y_sd) {
  x_tf <- tf$convert_to_tensor(as.matrix(eval_set$X), dtype = tf$float32)
  pred_s <- as.numeric(model$predict(x_tf, batch_size = as.integer(1024), verbose = 0L))
  pred_s * y_sd + y_mu
}

extract_model_input_dim <- function(model) {
  shape <- tryCatch(model$input_shape, error = function(e) NULL)
  if (is.null(shape)) {
    return(NA_integer_)
  }

  extract_dim <- function(x) {
    if (is.null(x)) {
      return(NA_integer_)
    }
    if (is.list(x) && length(x) >= 1L && is.list(x[[1L]])) {
      return(extract_dim(x[[1L]]))
    }
    if (length(x) >= 2L) {
      value <- suppressWarnings(as.integer(x[[2L]]))
      if (!is.na(value)) {
        return(value)
      }
    }
    NA_integer_
  }

  extract_dim(shape)
}

train_cross_nn_for_gene <- function(gene_name, gene_set_name, train_gene, test_gene,
                                    set_output_dir) {
  gene_output_dir <- file.path(set_output_dir, gene_name)
  dir.create(gene_output_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("\n[%s] Cross-dataset neural network\n", gene_name))
  try(tf$keras$backend$clear_session(), silent = TRUE)

  source_model_path <- ""
  analysis_meta <- NULL
  best_model <- NULL
  best_params <- data.frame(
    n_units = NA_real_,
    dropout_rate = NA_real_,
    learning_rate = NA_real_,
    batch_size = NA_real_,
    stringsAsFactors = FALSE
  )
  best_val_rmse <- NA_real_
  results_grid <- list()

  if (identical(MODEL_MODE, "pretrained")) {
    source_model_path <- find_gene_artifact(
      TRAIN_MODEL_DIR, gene_set_name, gene_name, "best_model.keras"
    )
    if (!nzchar(source_model_path)) {
      return(list(
        gene = gene_name,
        status = "failed",
        error = "Saved source neural network not found"
      ))
    }

    metadata_path <- find_gene_artifact(
      TRAIN_MODEL_DIR, gene_set_name, gene_name, "analysis_metadata.csv"
    )
    if (nzchar(metadata_path)) {
      analysis_meta <- tryCatch(
        utils::read.csv(metadata_path, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
    }

    trained_metadata <- NULL
    trained_metadata_path <- find_gene_artifact(
      TRAIN_MODEL_DIR, gene_set_name, gene_name, "trained_model_metadata.rds"
    )
    if (nzchar(trained_metadata_path)) {
      trained_metadata <- tryCatch(
        readRDS(trained_metadata_path),
        error = function(e) {
          cat(sprintf("    Loading trained model metadata failed: %s\n", e$message))
          NULL
        }
      )
    }

    saved_feature_names <- character(0)
    saved_scaler <- NULL
    if (!is.null(trained_metadata)) {
      saved_feature_names <- trained_metadata$preprocessing$feature_names %||% character(0)
      saved_feature_names <- as.character(saved_feature_names)
      saved_feature_names <- unique(setdiff(saved_feature_names[nzchar(saved_feature_names)], gene_name))
      saved_scaler <- trained_metadata$preprocessing$scaler %||% NULL
    }
    if (length(saved_feature_names) == 0) {
      saved_feature_names <- setdiff(colnames(train_gene$train$X), gene_name)
      warning(sprintf(
        "Saved feature names were not found in trained_model_metadata.rds for gene %s; falling back to source training columns.",
        gene_name
      ))
    }

    prepared <- prepare_pretrained_gene_data(
      train_gene = train_gene,
      test_gene = test_gene,
      gene_name = gene_name,
      feature_names = saved_feature_names,
      train_dataset = train_dataset,
      test_dataset = test_dataset,
      external_splits = external_splits,
      scaler = saved_scaler,
      min_common_features = min_common_features
    )

    if (!identical(prepared$status, "success")) {
      return(list(gene = gene_name, status = "failed", error = prepared$error))
    }

    eval_sets <- prepared$eval_sets
    X_tr <- as.matrix(eval_sets$SourceTrain$X)
    y_tr <- as.numeric(eval_sets$SourceTrain$y)
    X_va <- as.matrix(eval_sets$SourceVal$X)
    y_va <- as.numeric(eval_sets$SourceVal$y)

    if (ncol(X_tr) == 0) {
      return(list(gene = gene_name, status = "failed", error = "No shared predictors"))
    }
    if (stats::sd(y_tr, na.rm = TRUE) == 0) {
      return(list(gene = gene_name, status = "failed", error = "Zero variance in source training labels"))
    }

    cat(sprintf("  Shared predictors: %d (%d ATAC, %d RNA HVG)\n",
                prepared$n_common_features,
                prepared$n_common_atac_features,
                prepared$n_common_hvg_features))
    cat(sprintf("  - Reusing saved source model: %s\n", source_model_path))

    y_mu <- mean(y_tr, na.rm = TRUE)
    y_sd <- stats::sd(y_tr, na.rm = TRUE)
    if (!is.finite(y_sd) || y_sd == 0) {
      warning(sprintf(
        "Gene %s: source training target has zero variance - metrics will be unreliable",
        gene_name
      ))
      y_sd <- 1
    }

    best_model <- tryCatch(
      tf$keras$models$load_model(source_model_path),
      error = function(e) {
        cat(sprintf("    Loading saved model failed: %s\n", e$message))
        NULL
      }
    )
    if (is.null(best_model)) {
      return(list(gene = gene_name, status = "failed", error = "Could not load saved neural network"))
    }

    expected_input_dim <- extract_model_input_dim(best_model)
    if (!is.na(expected_input_dim) && expected_input_dim != ncol(X_tr)) {
      return(list(
        gene = gene_name,
        status = "failed",
        error = sprintf(
          "Saved neural network expects %d input features but aligned cross-dataset data has %d",
          expected_input_dim, ncol(X_tr)
        )
      ))
    }

    if (!is.null(analysis_meta) && nrow(analysis_meta) > 0) {
      best_params <- data.frame(
        n_units = if ("Best_n_units" %in% names(analysis_meta)) as.numeric(analysis_meta$Best_n_units[[1L]]) else NA_real_,
        dropout_rate = if ("Best_dropout_rate" %in% names(analysis_meta)) as.numeric(analysis_meta$Best_dropout_rate[[1L]]) else NA_real_,
        learning_rate = NA_real_,
        batch_size = if ("Best_batch_size" %in% names(analysis_meta)) as.numeric(analysis_meta$Best_batch_size[[1L]]) else NA_real_,
        stringsAsFactors = FALSE
      )
      if ("Best_val_RMSE" %in% names(analysis_meta)) {
        best_val_rmse <- as.numeric(analysis_meta$Best_val_RMSE[[1L]])
      }
    }
  } else {
    prepared <- prepare_cross_gene_data(
      train_gene = train_gene,
      test_gene = test_gene,
      gene_name = gene_name,
      train_dataset = train_dataset,
      test_dataset = test_dataset,
      external_splits = external_splits,
      min_common_features = min_common_features
    )

    if (!identical(prepared$status, "success")) {
      return(list(gene = gene_name, status = "failed", error = prepared$error))
    }

    eval_sets <- prepared$eval_sets
    X_tr <- as.matrix(eval_sets$SourceTrain$X)
    y_tr <- as.numeric(eval_sets$SourceTrain$y)
    X_va <- as.matrix(eval_sets$SourceVal$X)
    y_va <- as.numeric(eval_sets$SourceVal$y)

    if (ncol(X_tr) == 0) {
      return(list(gene = gene_name, status = "failed", error = "No shared predictors"))
    }
    if (stats::sd(y_tr, na.rm = TRUE) == 0) {
      return(list(gene = gene_name, status = "failed", error = "Zero variance in source training labels"))
    }

    cat(sprintf("  Shared predictors: %d (%d ATAC, %d RNA HVG)\n",
                prepared$n_common_features,
                prepared$n_common_atac_features,
                prepared$n_common_hvg_features))

    y_mu <- mean(y_tr, na.rm = TRUE)
    y_sd <- stats::sd(y_tr, na.rm = TRUE)
    if (!is.finite(y_sd) || y_sd == 0) {
      warning(sprintf(
        "Gene %s: source training target has zero variance - metrics will be unreliable",
        gene_name
      ))
      y_sd <- 1
    }
    y_tr_s <- (y_tr - y_mu) / y_sd
    y_va_s <- (y_va - y_mu) / y_sd

    x_tr_tf <- tf$convert_to_tensor(X_tr, dtype = tf$float32)
    y_tr_tf <- tf$convert_to_tensor(matrix(y_tr_s, ncol = 1), dtype = tf$float32)
    x_va_tf <- tf$convert_to_tensor(X_va, dtype = tf$float32)
    y_va_tf <- tf$convert_to_tensor(matrix(y_va_s, ncol = 1), dtype = tf$float32)

    best_model <- NULL
    best_params <- NULL
    best_val_rmse <- Inf

    fit_one <- function(params) {
      model <- build_keras_model(
        input_dim = ncol(X_tr),
        n_units = params$n_units,
        n_hidden_layers = NN_N_HIDDEN_LAYERS,
        dropout_rate = params$dropout_rate,
        learning_rate = params$learning_rate
      )

      history <- tryCatch(
        model$fit(
          x = x_tr_tf,
          y = y_tr_tf,
          validation_data = reticulate::tuple(x_va_tf, y_va_tf),
          batch_size = as.integer(params$batch_size),
          epochs = as.integer(NN_MAX_EPOCHS),
          verbose = 0L,
          callbacks = list(tf$keras$callbacks$EarlyStopping(
            monitor = "val_loss",
            patience = as.integer(NN_EARLY_STOP_PATIENCE),
            restore_best_weights = TRUE
          ))
        ),
        error = function(e) {
          cat(sprintf("    Training failed: %s\n", e$message))
          NULL
        }
      )

      if (is.null(history)) {
        return(list(model = NULL, val_rmse = NA_real_, val_r2 = NA_real_))
      }

      val_pred <- predict_nn(model, eval_sets$SourceVal, y_mu, y_sd)
      list(
        model = model,
        val_rmse = rmse_metric(y_va, val_pred),
        val_r2 = r2_metric(y_va, val_pred)
      )
    }

    if (NN_USE_GRID_SEARCH) {
      grid <- expand.grid(
        n_units = NN_GRID_UNITS,
        dropout_rate = NN_GRID_DROPOUT,
        learning_rate = c(NN_LEARNING_RATE),
        batch_size = NN_GRID_BATCH,
        stringsAsFactors = FALSE
      )

      cat(sprintf("  Grid search combinations: %d\n", nrow(grid)))
      for (i in seq_len(nrow(grid))) {
        params <- grid[i, , drop = FALSE]
        cat(sprintf(
          "    Combo %d/%d: units=%d dropout=%.3f batch=%d\n",
          i, nrow(grid), params$n_units, params$dropout_rate, params$batch_size
        ))

        fit_result <- fit_one(params)
        results_grid[[i]] <- cbind(
          params,
          val_RMSE = fit_result$val_rmse,
          val_R2 = fit_result$val_r2
        )

        if (!is.na(fit_result$val_rmse) && fit_result$val_rmse < best_val_rmse) {
          best_val_rmse <- fit_result$val_rmse
          best_model <- fit_result$model
          best_params <- params
        }
      }
    } else {
      best_params <- data.frame(
        n_units = NN_HIDDEN_UNITS,
        dropout_rate = NN_DROPOUT_RATE,
        learning_rate = NN_LEARNING_RATE,
        batch_size = NN_BATCH_SIZE,
        stringsAsFactors = FALSE
      )
      fit_result <- fit_one(best_params)
      best_model <- fit_result$model
      best_val_rmse <- fit_result$val_rmse
      results_grid[[1L]] <- cbind(
        best_params,
        val_RMSE = fit_result$val_rmse,
        val_R2 = fit_result$val_r2
      )
    }

    if (is.null(best_model)) {
      return(list(gene = gene_name, status = "failed", error = "No neural network fit succeeded"))
    }
  }

  predictions <- lapply(eval_sets, function(eval_set) {
    predict_nn(best_model, eval_set, y_mu, y_sd)
  })

  all_metrics <- dplyr::bind_rows(Map(function(eval_set, pred) {
    make_metric_row("DeepNN", eval_set, pred)
  }, eval_sets, predictions))

  all_metrics$Gene <- gene_name
  all_metrics$GeneSet <- gene_set_name
  all_metrics$TrainDataset <- train_dataset
  all_metrics$TestDataset <- test_dataset
  all_metrics$FeatureArm <- feature_arm
  all_metrics$ModelMode <- MODEL_MODE
  all_metrics$RunLabel <- run_label
  all_metrics$SourceModelPath <- source_model_path
  all_metrics$N_Common_Features <- prepared$n_common_features
  all_metrics$N_Common_ATAC <- prepared$n_common_atac_features
  all_metrics$N_Common_HVG <- prepared$n_common_hvg_features
  all_metrics$N_Source_Features <- prepared$n_source_features
  all_metrics$N_External_Features <- prepared$n_external_features

  utils::write.csv(all_metrics, file.path(gene_output_dir, "metrics.csv"),
                   row.names = FALSE)

  for (eval_name in names(eval_sets)) {
    pred_cols <- data.frame(DeepNN = predictions[[eval_name]],
                            check.names = FALSE)
    utils::write.csv(
      prediction_frame(eval_sets[[eval_name]], pred_cols),
      file.path(gene_output_dir, paste0("predictions_", tolower(eval_name), ".csv")),
      row.names = FALSE
    )
  }

  utils::write.csv(
    prepared$feature_alignment,
    file.path(gene_output_dir, "feature_alignment.csv"),
    row.names = FALSE
  )

  if (length(results_grid) > 0) {
    grid_df <- do.call(rbind, results_grid)
    utils::write.csv(grid_df, file.path(gene_output_dir, "grid_search_results.csv"),
                     row.names = FALSE)
  }

  if (identical(MODEL_MODE, "refit")) {
    model_path <- normalizePath(file.path(gene_output_dir, "best_model.keras"),
                                mustWork = FALSE)
    best_model$save(model_path)

    saveRDS(
      list(
        metadata = list(
          train_dataset = train_dataset,
          test_dataset = test_dataset,
          gene_name = gene_name,
          gene_set = gene_set_name,
          feature_arm = feature_arm,
          saved_at = Sys.time(),
          random_seed = RANDOM_SEED,
          selection_split = "SourceVal",
          selection_metric = "RMSE"
        ),
        preprocessing = list(
          feature_names = prepared$feature_names,
          scaler = prepared$scaler,
          target_mean = y_mu,
          target_sd = y_sd,
          feature_alignment = prepared$feature_alignment
        ),
        best_params = best_params
      ),
      file.path(gene_output_dir, "trained_model_metadata.rds"),
      compress = "xz"
    )
  }

  best_n_units <- if (!is.null(best_params) && nrow(best_params) > 0) as.numeric(best_params$n_units[[1L]]) else NA_real_
  best_dropout_rate <- if (!is.null(best_params) && nrow(best_params) > 0) as.numeric(best_params$dropout_rate[[1L]]) else NA_real_
  best_batch_size <- if (!is.null(best_params) && nrow(best_params) > 0) as.numeric(best_params$batch_size[[1L]]) else NA_real_
  hidden_layers_value <- if (identical(MODEL_MODE, "refit")) {
    NN_N_HIDDEN_LAYERS
  } else if (!is.null(analysis_meta) && nrow(analysis_meta) > 0 && "N_Hidden_Layers" %in% names(analysis_meta)) {
    as.integer(analysis_meta$N_Hidden_Layers[[1L]])
  } else {
    NA_integer_
  }

  metadata <- data.frame(
    Gene = gene_name,
    GeneSet = gene_set_name,
    TrainDataset = train_dataset,
    TestDataset = test_dataset,
    FeatureArm = feature_arm,
    ModelMode = MODEL_MODE,
    RunLabel = run_label,
    SourceModelPath = source_model_path,
    N_Common_Features = prepared$n_common_features,
    N_Common_ATAC = prepared$n_common_atac_features,
    N_Common_HVG = prepared$n_common_hvg_features,
    N_Source_Features = prepared$n_source_features,
    N_External_Features = prepared$n_external_features,
    N_Source_Train_Cells = nrow(eval_sets$SourceTrain$X),
    N_Source_Val_Cells = nrow(eval_sets$SourceVal$X),
    N_Source_Test_Cells = nrow(eval_sets$SourceTest$X),
    N_Hidden_Layers = hidden_layers_value,
    Best_n_units = best_n_units,
    Best_dropout_rate = best_dropout_rate,
    Best_batch_size = best_batch_size,
    Best_val_RMSE = best_val_rmse,
    RandomSeed = RANDOM_SEED,
    AnalysisDate = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  utils::write.csv(metadata, file.path(gene_output_dir, "analysis_metadata.csv"),
                   row.names = FALSE)

  try(tf$keras$backend$clear_session(), silent = TRUE)

  list(gene = gene_name, status = "success", metrics = all_metrics,
       metadata = metadata)
}

for (gene_set_name in gene_sets_to_process) {
  cat("\n", paste(rep("=", 70), collapse = ""), "\n", sep = "")
  cat(sprintf("Processing gene set: %s\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n", sep = "")

  train_features <- load_gene_features(train_feature_dir, gene_set_name)
  test_features <- load_gene_features(test_feature_dir, gene_set_name)
  shared_genes <- sort(intersect(names(train_features), names(test_features)))

  if (!is.na(max_genes) && max_genes > 0L) {
    shared_genes <- head(shared_genes, max_genes)
  }

  set_output_dir <- file.path(output_dir, gene_set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("Source genes:      %d\n", length(train_features)))
  cat(sprintf("External genes:    %d\n", length(test_features)))
  cat(sprintf("Shared targets:    %d\n", length(shared_genes)))
  cat(sprintf("Gene-set output:   %s\n", set_output_dir))

  if (length(shared_genes) == 0) {
    warning(sprintf("No shared target genes for gene set %s", gene_set_name))
    next
  }

  results <- vector("list", length(shared_genes))
  names(results) <- shared_genes

  for (i in seq_along(shared_genes)) {
    gene_name <- shared_genes[[i]]
    cat(sprintf("\n[%d/%d] Gene: %s\n", i, length(shared_genes), gene_name))

    results[[gene_name]] <- tryCatch(
      train_cross_nn_for_gene(
        gene_name = gene_name,
        gene_set_name = gene_set_name,
        train_gene = train_features[[gene_name]],
        test_gene = test_features[[gene_name]],
        set_output_dir = set_output_dir
      ),
      error = function(e) {
        list(gene = gene_name, status = "failed", error = e$message)
      }
    )
  }

  aggregate <- write_cross_aggregate(results, set_output_dir, gene_set_name)

  if (!is.null(aggregate$summary) && nrow(aggregate$summary) > 0) {
    cat("\nExternal test summary:\n")
    print(
      aggregate$summary |>
        dplyr::filter(Split == "ExternalTest") |>
        dplyr::select(Model, Split, N_Genes, Median_R2, Median_RMSE,
                      Median_Spearman),
      n = Inf
    )
  }

  if (SAVE_PREDICTIONS) {
    cat("  Aggregating per-gene predictions...\n")
    pred_files <- list.files(set_output_dir,
                             pattern = "^predictions_.*\\.csv$",
                             recursive = TRUE, full.names = TRUE)
    split_label <- function(fn) {
      s <- tolower(sub("^predictions_", "", sub("\\.csv$", "", basename(fn))))
      switch(s,
             sourcetest   = "SourceTest",
             sourcevalid  = "SourceValid",
             sourcetrain  = "SourceTrain",
             externaltest = "ExternalTest",
             s)
    }
    meta_cols <- c("Cell_ID", "Dataset", "SourceSplit", "Actual")
    combined_preds <- dplyr::bind_rows(lapply(pred_files, function(pf) {
      gene <- basename(dirname(pf))
      d <- tryCatch(utils::read.csv(pf, stringsAsFactors = FALSE),
                    error = function(e) NULL)
      if (is.null(d) || nrow(d) == 0L) return(NULL)
      model_cols <- setdiff(names(d), meta_cols)
      if (length(model_cols) == 0L) return(NULL)
      long <- tidyr::pivot_longer(d, cols = dplyr::all_of(model_cols),
                                  names_to = "Model", values_to = "Predicted")
      long$Gene         <- gene
      long$Split        <- split_label(pf)
      long$TrainDataset <- train_dataset
      long$TestDataset  <- test_dataset
      long$FeatureArm   <- feature_arm
      long$ModelMode    <- MODEL_MODE
      long
    }))
    if (!is.null(combined_preds) && nrow(combined_preds) > 0L) {
      combined_preds <- dplyr::rename(combined_preds, Metacell = Cell_ID)
      combined_preds$Residual <- combined_preds$Predicted - combined_preds$Actual
      out_path <- file.path(set_output_dir, "per_gene_predictions_combined.csv")
      utils::write.csv(combined_preds, out_path, row.names = FALSE)
      cat(sprintf("  Predictions saved: %s\n", out_path))
    }
  }
}

runtime <- difftime(Sys.time(), start_time, units = "mins")
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 06a COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Total runtime: %.2f minutes\n", as.numeric(runtime)))
cat(sprintf("Output directory: %s\n\n", output_dir))
