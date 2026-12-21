#!/usr/bin/env Rscript
# ============================================================================
# Step 05a: Cross-Dataset Linear / Tree Model Generalization
# ============================================================================
# Run cross-dataset generalization for the linear/tree pipeline in one of two
# modes: (1) refit on the source dataset after aligning the shared predictor
# space with the external dataset, or (2) reuse the saved validation-selected
# source model and apply it directly to the external dataset when feature
# identities are compatible. This script expects both datasets to have
# completed feature extraction for the same feature arm:
#   - peak_approach
#   - peak_consensus
#   - bins_500bp_genomewide
#
# Example:
#   Rscript combined/R/05a_cross_dataset_linear_tree_models.R \
#     --train-config /path/to/configs/combined/E7.5_rep1/config.R \
#     --test-config /path/to/configs/combined/E7.5_rep2/config.R \
#     --gene-set HVG \
#     --feature-arm bins_500bp_genomewide \
#     --model-mode pretrained
# ============================================================================

# Record start time
start_time <- Sys.time()

# Folder of this script, taken from the --file= argument ("." if not run with Rscript)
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
# Shared helpers live in cross_dataset_utils.R. That file handles config/path
# resolution, cross-dataset feature alignment, scaling, metrics, and loading
# saved source-model artifacts for pretrained mode.
source(file.path(script_dir, "utils", "cross_dataset_utils.R"))

# Print the command-line help text
print_help <- function() {
  cat("
Cross-Dataset Linear / Tree Model Generalization

Usage:
  Rscript combined/R/05a_cross_dataset_linear_tree_models.R [options]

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
  --predictors SET          all = RNA genes + ATAC features, rna = RNA genes only, atac = ATAC features only
                            (refit mode; default: all)
  --cores N                 Gene-level parallel workers (default: config/SLURM)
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

Model options:
  --seed N                  Random seed (default: SEED_MODEL)
  --rf-trees N              Random forest trees (default: RF_N_TREES)
  --rf-threads N            Ranger threads per gene (default: RF_NUM_THREADS)
  --save-trained-models X   true/false (default: SAVE_TRAINED_MODELS)
  --save-predictions X      true/false — write per_gene_predictions_combined.csv
                            with Gene/Metacell/Actual/Predicted/Residual per model
                            (default: false)
  --allow-species-mismatch  Do not stop if configs have different SPECIES

Outputs:
  all_genes_cross_dataset_metrics.csv
  summary_statistics.csv
  processing_status.csv
  one subdirectory per gene with metrics, predictions, coefficients, and metadata
")
}

# Parse the command-line options
opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
# Print help and exit if asked
if (isTRUE(opts$help) || isTRUE(opts$h)) {
  print_help()
  quit(status = 0)
}

# Stop if either config is missing
if (is.null(opts$train_config) || is.null(opts$test_config)) {
  print_help()
  stop("--train-config and --test-config are required")
}

# Load model and data libraries
suppressPackageStartupMessages({
  library(glmnet)
  library(ranger)
  library(dplyr)
  library(Matrix)
  library(parallel)
})

# Load source and external configs separately. The source config provides the
# training defaults, while the external config contributes the evaluation data.
train_cfg <- load_pipeline_config(opts$train_config)
test_cfg <- load_pipeline_config(opts$test_config)

# Sample names of the source and external datasets
train_dataset <- as.character(cfg_get(train_cfg, "SAMPLE_NAME", "train_dataset"))
test_dataset <- as.character(cfg_get(test_cfg, "SAMPLE_NAME", "test_dataset"))
# Label for this source-to-external pair
pair_label <- paste0(path_safe_label(train_dataset), "_to_", path_safe_label(test_dataset))

# Stop if the two configs have different species, unless allowed
allow_species_mismatch <- parse_bool(opts$allow_species_mismatch, default = FALSE)
train_species <- as.character(cfg_get(train_cfg, "SPECIES", "unknown"))
test_species <- as.character(cfg_get(test_cfg, "SPECIES", "unknown"))
if (!allow_species_mismatch && !identical(train_species, test_species)) {
  stop(sprintf(
    "Train/test species differ (%s vs %s). Use --allow-species-mismatch only if features are already ortholog/homology aligned.",
    train_species, test_species
  ))
}

# Feature arm and the feature folders of both datasets
feature_arm <- resolve_feature_arm_label(train_cfg, opts$feature_arm)
train_feature_dir <- resolve_feature_dir(train_cfg, feature_arm, opts$train_feature_dir)
test_feature_dir <- resolve_feature_dir(test_cfg, feature_arm, opts$test_feature_dir)
# refit or pretrained mode
MODEL_MODE <- parse_model_mode(opts$model_mode, default = "refit")
# glmnet penalty used for prediction and coefficients in refit mode
GLMNET_LAMBDA <- as.character(cfg_get(train_cfg, "GLMNET_LAMBDA", "lambda.min"))
if (!GLMNET_LAMBDA %in% c("lambda.min", "lambda.1se")) {
  stop("GLMNET_LAMBDA must be 'lambda.min' or 'lambda.1se'.")
}
# Path-safe run label (empty if not given)
run_label <- normalize_run_label(opts$run_label)
# Predictor set: all features, the RNA predictor genes only, or the ATAC features only
PREDICTORS <- tolower(as.character(opts$predictors %||% "all"))
if (!PREDICTORS %in% c("all", "rna", "atac")) {
  stop("--predictors must be 'all', 'rna' or 'atac'.")
}
# RNA-only or ATAC-only predictors are only allowed in refit mode
if (!identical(PREDICTORS, "all") && !identical(MODEL_MODE, "refit")) {
  stop("--predictors rna or atac requires --model-mode refit.")
}
# RNA-only and ATAC-only results are written under their own run label
if (!identical(PREDICTORS, "all")) {
  suffix <- paste0(PREDICTORS, "_predictors")
  run_label <- if (nzchar(run_label)) paste0(run_label, "_", suffix) else suffix
}
# Cross-dataset results are always written into a dedicated CROSS_DATASET tree
# so they stay separate from standard within-dataset training outputs.
output_dir <- resolve_cross_output_dir(
  train_cfg, "LINEAR_AND_TREE_BASED", pair_label, feature_arm,
  opts$output_dir, run_label
)
if (!identical(MODEL_MODE, "refit")) {
  # Keep different execution modes in different folders so a pretrained
  # transfer run does not overwrite a refit benchmark with the same settings.
  output_dir <- append_mode_dir(output_dir, MODEL_MODE)
}
# Source model folder in pretrained mode, else empty
TRAIN_MODEL_DIR <- if (identical(MODEL_MODE, "pretrained")) {
  # Pretrained mode reuses the saved per-gene artifacts from the source
  # dataset's original step-05 run.
  resolve_source_model_dir(
    train_cfg, "LINEAR_AND_TREE_BASED", opts$train_model_dir
  )
} else {
  ""
}

# Gene sets that have feature files in both datasets
gene_set_arg <- opts$gene_set %||% cfg_get(train_cfg, "MODEL_GENE_SET", "both")
gene_sets_to_process <- resolve_gene_sets_to_process(
  train_feature_dir,
  test_feature_dir,
  gene_set_arg = gene_set_arg,
  config_gene_set = cfg_get(train_cfg, "MODEL_GENE_SET", "both")
)

# Stop if no gene set is shared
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

# Number of gene-level workers: --cores if given, else the smallest of Slurm, config and machine cores
resolve_cores <- function(opts_cores, cfg) {
  explicit <- parse_int(opts_cores, default = NA_integer_)
  if (!is.na(explicit) && explicit > 0) {
    return(explicit)
  }

  # Core counts from Slurm, the config and the machine
  candidates <- c(
    suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA))),
    suppressWarnings(as.integer(cfg_get(cfg, "N_CORES", NA_integer_))),
    suppressWarnings(as.integer(cfg_get(cfg, "MAX_CORES_TRAINING", NA_integer_))),
    suppressWarnings(as.integer(parallel::detectCores()))
  )
  # Keep valid counts and use the smallest
  candidates <- candidates[!is.na(candidates) & candidates > 0]
  if (length(candidates) == 0) 1L else max(1L, min(candidates))
}

# Global settings that apply to every gene processed in this run.
RANDOM_SEED <- parse_int(opts$seed, cfg_get(train_cfg, "SEED_MODEL", 123L))
N_TREES <- parse_int(opts$rf_trees, cfg_get(train_cfg, "RF_N_TREES", 500L))
RF_NUM_THREADS <- parse_int(opts$rf_threads, cfg_get(train_cfg, "RF_NUM_THREADS", 1L))
NUM_CORES <- resolve_cores(opts$cores, train_cfg)
SAVE_TRAINED_MODELS <- parse_bool(
  opts$save_trained_models,
  default = isTRUE(cfg_get(train_cfg, "SAVE_TRAINED_MODELS", TRUE))
)
# Write combined predictions only if asked
SAVE_PREDICTIONS <- parse_bool(opts$save_predictions, default = FALSE)
# External splits to score, minimum shared predictors and optional gene limit
external_splits <- parse_split_list(opts$external_splits, default = "test")
min_common_features <- parse_int(opts$min_common_features, default = 1L)
max_genes <- parse_int(opts$max_genes, default = NA_integer_)

# One BLAS/OpenMP thread per worker when running genes in parallel
if (NUM_CORES > 1) {
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1"
  )
}

# Set the seed and make the output folder
set.seed(RANDOM_SEED)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Print the run settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 05a: Cross-Dataset Linear / Tree Models\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Train dataset:        %s\n", train_dataset))
cat(sprintf("External dataset:     %s\n", test_dataset))
cat(sprintf("Feature arm:          %s\n", feature_arm))
cat(sprintf("Model mode:           %s\n", MODEL_MODE))
cat(sprintf("Predictors:           %s\n", PREDICTORS))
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
cat(sprintf("Random seed:          %d\n", RANDOM_SEED))
cat(sprintf("RF trees:             %d\n", N_TREES))
cat(sprintf("Gene-level cores:     %d\n", NUM_CORES))
cat(sprintf("RF threads per gene:  %d\n", RF_NUM_THREADS))
if (identical(MODEL_MODE, "pretrained")) {
  cat("Save trained models:  n/a (reusing saved source model)\n\n")
} else {
  cat(sprintf("Save trained models:  %s\n", if (SAVE_TRAINED_MODELS) "yes" else "no"))
  cat(sprintf("Save predictions:     %s\n\n", if (SAVE_PREDICTIONS) "yes" else "no"))
}

# Warn that RNA-only pretrained transfer needs the same predictor genes in both datasets
if (identical(MODEL_MODE, "pretrained") && identical(feature_arm, "rna_only")) {
  cat("NOTE: RNA-only pretrained transfer requires the external dataset to contain\n")
  cat("      the exact saved source predictor gene list. If each dataset used its\n")
  cat("      own HVG predictor list during step 04, pretrained transfer can fail\n")
  cat("      even when the target genes overlap. Use refit mode or a shared-HVG\n")
  cat("      feature extraction setup when exact predictor identity is required.\n\n")
}

# OLS predictions for a feature matrix
pred_lm <- function(fit, X) {
  as.numeric(stats::predict(fit, newdata = as.data.frame(X, check.names = FALSE)))
}

# Wrap model-specific prediction calls so the downstream evaluation code can
# treat OLS, glmnet models, and ranger models in a uniform way.
predict_one_model <- function(model_type, model_obj, eval_sets, glmnet_lambda) {
  lapply(eval_sets, function(eval_set) {
    if (is.null(model_obj)) {
      return(rep(NA_real_, nrow(eval_set$X)))
    }

    if (identical(model_type, "OLS")) {
      return(pred_lm(model_obj, eval_set$X))
    }
    if (identical(model_type, "RandomForest")) {
      return(as.numeric(stats::predict(
        model_obj,
        data = as.data.frame(eval_set$X, check.names = FALSE)
      )$predictions))
    }

    as.numeric(stats::predict(model_obj, eval_set$X, s = glmnet_lambda))
  })
}

# One metric row per evaluation set for a model
metrics_for_model <- function(model_name, eval_sets, predictions) {
  do.call(rbind, Map(function(eval_set, pred) {
    make_metric_row(model_name, eval_set, pred)
  }, eval_sets, predictions))
}

# Convert legacy / user-facing model labels into the canonical names used by
# this script so saved models from older runs still load cleanly.
# Lower-case, trimmed model label
normalize_linear_model_name <- function(model_name) {
  key <- tolower(trimws(as.character(model_name)))
  if (key %in% c("ols", "lm", "linear")) return("OLS")
  if (key %in% c("ridge")) return("Ridge")
  if (key %in% c("lasso")) return("Lasso")
  if (key %in% c("elasticnet", "elastic_net", "enet")) return("ElasticNet")
  if (key %in% c("randomforest", "random_forest", "rf", "ranger")) return("RandomForest")
  model_name
}

# One job = one target gene. This function handles the full lifecycle for
# that gene: align predictors, refit or load a model, score every requested
# split, and write the per-gene output files.
train_cross_models_for_gene <- function(job) {
  # Per-gene output folder
  gene_name <- job$gene_name
  gene_output_dir <- file.path(job$output_dir, gene_name)
  dir.create(gene_output_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("\n=== Cross-dataset gene: %s ===\n", gene_name))

  # Model slots; only the fitted or loaded ones are filled
  ols <- NULL
  ridge <- NULL
  lasso <- NULL
  enet <- NULL
  rf <- NULL
  # Path of the saved source model (pretrained mode) and glmnet penalty
  source_model_path <- ""
  glmnet_lambda <- GLMNET_LAMBDA

  if (identical(MODEL_MODE, "pretrained")) {
    # Pretrained mode does not refit. Instead, it loads the saved best model
    # for this source gene and rebuilds the evaluation matrices using the exact
    # saved feature list (and saved scaler when available).
    source_model_path <- find_gene_artifact(
      TRAIN_MODEL_DIR, job$gene_set, gene_name, "trained_models.rds"
    )
    # Stop for this gene if no saved model was found
    if (!nzchar(source_model_path)) {
      return(list(
        gene = gene_name,
        status = "failed",
        error = "Saved source model not found"
      ))
    }

    # Load the saved model, its feature list and its scaler
    pretrained_bundle <- load_pretrained_linear_bundle(
      source_model_path,
      train_gene = job$train_gene,
      gene_name = gene_name
    )
    # Canonical name of the saved best model
    selected_model_name <- normalize_linear_model_name(pretrained_bundle$best_model_name)
    # glmnet penalty recorded with the saved source model (bundles without it used lambda.min)
    glmnet_lambda <- as.character(pretrained_bundle$metadata$glmnet_lambda %||% "lambda.min")
    # Build source and external matrices with the saved feature list and scaler
    prepared <- prepare_pretrained_gene_data(
      train_gene = job$train_gene,
      test_gene = job$test_gene,
      gene_name = gene_name,
      feature_names = pretrained_bundle$feature_names,
      train_dataset = train_dataset,
      test_dataset = test_dataset,
      external_splits = external_splits,
      scaler = pretrained_bundle$scaler,
      min_common_features = min_common_features
    )

    # Stop for this gene if the data could not be prepared
    if (!identical(prepared$status, "success")) {
      return(list(gene = gene_name, status = "failed", error = prepared$error))
    }

    # Put the saved model into its model slot
    if (identical(selected_model_name, "OLS")) {
      ols <- pretrained_bundle$fit
    } else if (identical(selected_model_name, "Ridge")) {
      ridge <- pretrained_bundle$fit
    } else if (identical(selected_model_name, "Lasso")) {
      lasso <- pretrained_bundle$fit
    } else if (identical(selected_model_name, "ElasticNet")) {
      enet <- pretrained_bundle$fit
    } else if (identical(selected_model_name, "RandomForest")) {
      rf <- pretrained_bundle$fit
    } else {
      return(list(
        gene = gene_name,
        status = "failed",
        error = sprintf("Unsupported saved model type: %s", selected_model_name)
      ))
    }
  } else {
    # Refit mode is the stricter benchmark: intersect the source/external
    # feature spaces for this gene, then train fresh models on the aligned
    # source representation before evaluating transfer to the external dataset.
    prepared <- prepare_cross_gene_data(
      train_gene = job$train_gene,
      test_gene = job$test_gene,
      gene_name = gene_name,
      train_dataset = train_dataset,
      test_dataset = test_dataset,
      external_splits = external_splits,
      min_common_features = min_common_features,
      # RNA: the RNA predictor genes; ATAC: every source feature that is not an RNA predictor gene
      keep_features = switch(PREDICTORS,
                             rna = job$train_gene$hvg_feature_names,
                             atac = setdiff(colnames(job$train_gene$train$X), job$train_gene$hvg_feature_names),
                             NULL)
    )

    # Stop for this gene if the data could not be prepared
    if (!identical(prepared$status, "success")) {
      return(list(gene = gene_name, status = "failed", error = prepared$error))
    }
  }

  # Evaluation sets and the source training and validation data
  eval_sets <- prepared$eval_sets
  X_tr <- eval_sets$SourceTrain$X
  y_tr <- eval_sets$SourceTrain$y
  X_va <- eval_sets$SourceVal$X
  y_va <- eval_sets$SourceVal$y

  # Stop if there are no shared predictors or the source target is constant
  if (ncol(X_tr) == 0) {
    return(list(gene = gene_name, status = "failed", error = "No shared predictors"))
  }
  if (stats::sd(y_tr, na.rm = TRUE) == 0) {
    return(list(gene = gene_name, status = "failed", error = "Zero variance in source training labels"))
  }

  # Print the shared predictor and cell counts
  cat(sprintf("  Shared predictors: %d (%d ATAC, %d RNA HVG)\n",
              prepared$n_common_features,
              prepared$n_common_atac_features,
              prepared$n_common_hvg_features))
  cat(sprintf("  Source train cells: %d | source val cells: %d\n",
              nrow(X_tr), nrow(X_va)))

  if (identical(MODEL_MODE, "pretrained")) {
    # Only one saved model is reused here: the validation-selected best model
    # from the source dataset's original step-05 run for this gene.
    cat(sprintf("  - Reusing saved source model: %s\n", source_model_path))
  } else {
    # Seed for this gene's model fits
    set.seed(RANDOM_SEED)

    # OLS on all shared predictors; NULL if it fails
    cat("  - OLS... ")
    ols <- tryCatch(
      stats::lm(
        y ~ .,
        data = data.frame(y = y_tr, as.data.frame(X_tr, check.names = FALSE),
                          check.names = FALSE),
        model = FALSE,
        x = FALSE,
        y = FALSE,
        qr = TRUE
      ),
      error = function(e) {
        cat("FAILED\n")
        NULL
      }
    )
    if (!is.null(ols)) cat("ok\n")

    # Up to 10 CV folds, limited by the number of training cells
    cv_nfolds <- min(10L, nrow(X_tr))
    # Fit a cross-validated glmnet model for one alpha; NULL if skipped or failed
    fit_glmnet <- function(alpha, label) {
      cat(sprintf("  - %s... ", label))
      # Skip with fewer than 3 folds
      if (cv_nfolds < 3L) {
        cat("SKIPPED (too few source training cells)\n")
        return(NULL)
      }
      fit <- tryCatch(
        glmnet::cv.glmnet(
          X_tr,
          y_tr,
          alpha = alpha,
          family = "gaussian",
          standardize = FALSE,
          nfolds = cv_nfolds
        ),
        error = function(e) {
          cat("FAILED\n")
          NULL
        }
      )
      if (!is.null(fit)) cat("ok\n")
      fit
    }

    # Ridge (alpha 0), Lasso (alpha 1) and Elastic Net (alpha 0.5)
    ridge <- fit_glmnet(0, "Ridge")
    lasso <- fit_glmnet(1, "Lasso")
    enet <- fit_glmnet(0.5, "Elastic Net")

    # Random forest with mtry = features / 3; NULL if it fails
    cat("  - Random Forest... ")
    rf <- tryCatch(
      ranger::ranger(
        x = X_tr,
        y = y_tr,
        mtry = max(1L, floor(ncol(X_tr) / 3L)),
        num.trees = N_TREES,
        seed = RANDOM_SEED,
        importance = "impurity",
        num.threads = RF_NUM_THREADS,
        write.forest = TRUE
      ),
      error = function(e) {
        cat("FAILED\n")
        NULL
      }
    )
    if (!is.null(rf)) cat("ok\n")
  }

  # In refit mode this list may contain several fitted models. In pretrained
  # mode it usually contains exactly one entry: the saved best source model.
  model_objects <- Filter(Negate(is.null), list(
    OLS = ols,
    Ridge = ridge,
    Lasso = lasso,
    ElasticNet = enet,
    RandomForest = rf
  ))
  # Stop if no model is available
  if (length(model_objects) == 0) {
    return(list(gene = gene_name, status = "failed", error = "No fitted or loaded models available"))
  }

  # Score every available model on the source splits plus the requested
  # external splits so the output tables have a consistent shape.
  predictions <- lapply(names(model_objects), function(model_name) {
    predict_one_model(model_name, model_objects[[model_name]], eval_sets, glmnet_lambda)
  })
  # Name the predictions by model
  names(predictions) <- names(model_objects)

  # Metric rows for every model and evaluation set
  all_metrics <- dplyr::bind_rows(lapply(names(predictions), function(model_name) {
    metrics_for_model(model_name, eval_sets, predictions[[model_name]])
  }))

  # Gene, dataset, feature arm, mode and feature count columns
  all_metrics$Gene <- gene_name
  all_metrics$GeneSet <- job$gene_set
  all_metrics$TrainDataset <- train_dataset
  all_metrics$TestDataset <- test_dataset
  all_metrics$FeatureArm <- feature_arm
  all_metrics$ModelMode <- MODEL_MODE
  all_metrics$RunLabel <- run_label
  all_metrics$Predictors <- PREDICTORS
  all_metrics$SourceModelPath <- source_model_path
  all_metrics$N_Common_Features <- prepared$n_common_features
  all_metrics$N_Common_ATAC <- prepared$n_common_atac_features
  all_metrics$N_Common_HVG <- prepared$n_common_hvg_features
  all_metrics$N_Source_Features <- prepared$n_source_features
  all_metrics$N_External_Features <- prepared$n_external_features

  # Gene-level outputs are deliberately verbose so a single target can be
  # debugged without rerunning the whole cross-dataset job.
  utils::write.csv(all_metrics, file.path(gene_output_dir, "metrics.csv"),
                   row.names = FALSE)

  # Actual and predicted values per cell for each evaluation set
  for (eval_name in names(eval_sets)) {
    pred_cols <- data.frame(
      lapply(predictions, function(model_preds) model_preds[[eval_name]]),
      check.names = FALSE
    )
    utils::write.csv(
      prediction_frame(eval_sets[[eval_name]], pred_cols),
      file.path(gene_output_dir, paste0("predictions_", tolower(eval_name), ".csv")),
      row.names = FALSE
    )
  }

  # Save which features are shared between the datasets
  utils::write.csv(
    prepared$feature_alignment,
    file.path(gene_output_dir, "feature_alignment.csv"),
    row.names = FALSE
  )

  # Feature names in the order of the model columns
  original_features <- prepared$feature_names
  # OLS coefficients without the intercept (empty if OLS failed)
  ols_coef <- if (!is.null(ols)) {
    data.frame(
      Feature = names(stats::coef(ols))[-1L],
      Coefficient = as.numeric(stats::coef(ols)[-1L]),
      Model = "OLS",
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(Feature = character(0), Coefficient = numeric(0),
               Model = character(0), stringsAsFactors = FALSE)
  }

  # glmnet coefficients at the chosen penalty without the intercept (empty if missing)
  glmnet_coef <- function(fit, model_name) {
    if (is.null(fit)) {
      return(data.frame(Feature = character(0), Coefficient = numeric(0),
                        Model = character(0), stringsAsFactors = FALSE))
    }
    data.frame(
      Feature = original_features,
      Coefficient = as.numeric(stats::coef(fit, s = glmnet_lambda)[-1L]),
      Model = model_name,
      stringsAsFactors = FALSE
    )
  }

  # Ridge, Lasso and Elastic Net coefficients
  ridge_coef <- glmnet_coef(ridge, "Ridge")
  lasso_coef <- glmnet_coef(lasso, "Lasso")
  enet_coef <- glmnet_coef(enet, "ElasticNet")

  # Random forest importance, highest first (empty if RF failed)
  rf_importance <- if (!is.null(rf)) {
    imp <- data.frame(
      Feature = original_features,
      Importance = rf$variable.importance,
      Model = "RandomForest",
      stringsAsFactors = FALSE
    )
    imp[order(imp$Importance, decreasing = TRUE), , drop = FALSE]
  } else {
    data.frame(Feature = character(0), Importance = numeric(0),
               Model = character(0), stringsAsFactors = FALSE)
  }

  # Save coefficients and importances
  utils::write.csv(ols_coef, file.path(gene_output_dir, "coefficients_ols.csv"),
                   row.names = FALSE)
  utils::write.csv(ridge_coef, file.path(gene_output_dir, "coefficients_ridge.csv"),
                   row.names = FALSE)
  utils::write.csv(lasso_coef, file.path(gene_output_dir, "coefficients_lasso.csv"),
                   row.names = FALSE)
  utils::write.csv(enet_coef, file.path(gene_output_dir, "coefficients_enet.csv"),
                   row.names = FALSE)
  utils::write.csv(rf_importance, file.path(gene_output_dir, "rf_importance.csv"),
                   row.names = FALSE)

  # Save the best model in refit mode only
  if (identical(MODEL_MODE, "refit")) {
    # Models that were fitted
    available_models <- Filter(Negate(is.null), model_objects)
    if (SAVE_TRAINED_MODELS && length(available_models) > 0) {
      # Just like step 05, the refit path saves only the source-validation-best
      # model bundle for this gene, not every candidate fit.
      validation_metrics <- all_metrics[
        all_metrics$Split == "SourceVal" &
          all_metrics$Model %in% names(available_models),
        c("Model", "RMSE", "R2", "Spearman"),
        drop = FALSE
      ]

      # Rank by R² and Spearman (NA lowest) and RMSE (NA highest)
      if (nrow(validation_metrics) > 0) {
        validation_metrics$rank_r2 <- ifelse(is.na(validation_metrics$R2), -Inf,
                                             validation_metrics$R2)
        validation_metrics$rank_spearman <- ifelse(
          is.na(validation_metrics$Spearman), -Inf, validation_metrics$Spearman
        )
        validation_metrics$rank_rmse <- ifelse(is.na(validation_metrics$RMSE), Inf,
                                               validation_metrics$RMSE)
        # Sort by highest R², then highest Spearman, then lowest RMSE, then name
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
        # Best model name
        best_model_name <- validation_metrics$Model[[1L]]

        # Save the best model with its settings, preprocessing and selection metrics
        saveRDS(
          list(
            metadata = list(
              train_dataset = train_dataset,
              test_dataset = test_dataset,
              gene_name = gene_name,
              gene_set = job$gene_set,
              feature_arm = feature_arm,
              saved_at = Sys.time(),
              random_seed = RANDOM_SEED,
              n_trees = N_TREES,
              glmnet_lambda = glmnet_lambda,
              selected_model = best_model_name,
              selection_split = "SourceVal",
              selection_rule = "Highest source validation R2, then highest Spearman, then lowest RMSE"
            ),
            preprocessing = list(
              feature_names = prepared$feature_names,
              scaler = prepared$scaler,
              feature_alignment = prepared$feature_alignment
            ),
            selection_metrics = validation_metrics[
              , c("Model", "RMSE", "R2", "Spearman"), drop = FALSE
            ],
            best_model = list(
              name = best_model_name,
              fit = available_models[[best_model_name]]
            )
          ),
          file.path(gene_output_dir, "trained_models.rds"),
          compress = "xz"
        )
      }
    }
  }

  # One-row table of gene, datasets, settings and data sizes
  metadata <- data.frame(
    Gene = gene_name,
    GeneSet = job$gene_set,
    TrainDataset = train_dataset,
    TestDataset = test_dataset,
    FeatureArm = feature_arm,
    ModelMode = MODEL_MODE,
    RunLabel = run_label,
    Predictors = PREDICTORS,
    SourceModelPath = source_model_path,
    GLMNET_Lambda = glmnet_lambda,
    N_Common_Features = prepared$n_common_features,
    N_Common_ATAC = prepared$n_common_atac_features,
    N_Common_HVG = prepared$n_common_hvg_features,
    N_Source_Features = prepared$n_source_features,
    N_External_Features = prepared$n_external_features,
    N_Source_Train_Cells = nrow(eval_sets$SourceTrain$X),
    N_Source_Val_Cells = nrow(eval_sets$SourceVal$X),
    N_Source_Test_Cells = nrow(eval_sets$SourceTest$X),
    RandomSeed = RANDOM_SEED,
    AnalysisDate = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  # Save the metadata
  utils::write.csv(metadata, file.path(gene_output_dir, "analysis_metadata.csv"),
                   row.names = FALSE)

  # Return the status, metrics and metadata
  list(gene = gene_name, status = "success", metrics = all_metrics,
       metadata = metadata)
}

# Run all gene jobs, serially or in parallel
run_gene_jobs <- function(jobs) {
  # Run serially with one core or on Windows
  if (NUM_CORES <= 1L || .Platform$OS.type == "windows") {
    return(lapply(jobs, train_cross_models_for_gene))
  }

  # On Linux/macOS we parallelize across genes; each worker handles one gene
  # at a time and writes to that gene's own output directory.
  parallel::mclapply(jobs, train_cross_models_for_gene, mc.cores = NUM_CORES)
}

# Run each gene set
for (gene_set_name in gene_sets_to_process) {
  # Print a header for this gene set
  cat("\n", paste(rep("=", 70), collapse = ""), "\n", sep = "")
  cat(sprintf("Processing gene set: %s\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n", sep = "")

  # Load the per-gene features of both datasets
  train_features <- load_gene_features(train_feature_dir, gene_set_name)
  test_features <- load_gene_features(test_feature_dir, gene_set_name)
  # Target genes present in both datasets
  shared_genes <- sort(intersect(names(train_features), names(test_features)))

  # Keep only the first max_genes genes if set
  if (!is.na(max_genes) && max_genes > 0L) {
    shared_genes <- head(shared_genes, max_genes)
  }

  # Output folder for this gene set
  set_output_dir <- file.path(output_dir, gene_set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  # Print the gene counts
  cat(sprintf("Source genes:      %d\n", length(train_features)))
  cat(sprintf("External genes:    %d\n", length(test_features)))
  cat(sprintf("Shared targets:    %d\n", length(shared_genes)))
  cat(sprintf("Gene-set output:   %s\n", set_output_dir))

  # Skip the gene set if no target gene is shared
  if (length(shared_genes) == 0) {
    warning(sprintf("No shared target genes for gene set %s", gene_set_name))
    next
  }

  # One job per shared target gene
  jobs <- lapply(shared_genes, function(gene_name) {
    list(
      gene_name = gene_name,
      gene_set = gene_set_name,
      train_gene = train_features[[gene_name]],
      test_gene = test_features[[gene_name]],
      output_dir = set_output_dir
    )
  })

  # Run all genes for this gene set, then collapse the per-gene outputs into
  # aggregate CSVs at the gene-set level.
  results <- run_gene_jobs(jobs)
  names(results) <- shared_genes

  # Combine and save the gene-set metrics
  aggregate <- write_cross_aggregate(results, set_output_dir, gene_set_name)

  # Print the external test summary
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

  # Combine all per-gene predictions into one long table if asked
  if (SAVE_PREDICTIONS) {
    cat("  Aggregating per-gene predictions...\n")
    # All per-gene prediction files
    pred_files <- list.files(set_output_dir,
                             pattern = "^predictions_.*\\.csv$",
                             recursive = TRUE, full.names = TRUE)
    # Split name from a prediction file name
    split_label <- function(fn) {
      s <- tolower(sub("^predictions_", "", sub("\\.csv$", "", basename(fn))))
      switch(s,
             sourcetest   = "SourceTest",
             sourcevalid  = "SourceValid",
             sourcetrain  = "SourceTrain",
             externaltest = "ExternalTest",
             s)
    }
    # Columns that are not model predictions
    meta_cols <- c("Cell_ID", "Dataset", "SourceSplit", "Actual")
    # Read each file and reshape to one row per cell and model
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
    # Rename the cell column, add residuals and save
    if (!is.null(combined_preds) && nrow(combined_preds) > 0L) {
      combined_preds <- dplyr::rename(combined_preds, Metacell = Cell_ID)
      combined_preds$Residual <- combined_preds$Predicted - combined_preds$Actual
      out_path <- file.path(set_output_dir, "per_gene_predictions_combined.csv")
      utils::write.csv(combined_preds, out_path, row.names = FALSE)
      cat(sprintf("  Predictions saved: %s\n", out_path))
    }
  }
}

# Total runtime in minutes
runtime <- difftime(Sys.time(), start_time, units = "mins")
# Print the completion summary
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 05a COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Total runtime: %.2f minutes\n", as.numeric(runtime)))
cat(sprintf("Output directory: %s\n\n", output_dir))
