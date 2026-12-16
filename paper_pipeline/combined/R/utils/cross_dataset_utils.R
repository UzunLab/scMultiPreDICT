# ============================================================================
# scMultiPreDICT - Cross-Dataset Model Utilities
# ============================================================================
# Shared helpers for training on one dataset and evaluating on another.
# These utilities operate on the gene_specific_features.rds files produced by
# Step 04 / Step 04b and do not rerun feature extraction. They support both
# cross-dataset modes used by the step-05a/06a scripts:
#   - refit: align source/external features, then train fresh models
#   - pretrained: reuse a saved source model and rebuild its exact input space
# ============================================================================

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0) b else a
}

# Lightweight CLI parsing keeps the scripts dependency-free and cluster-
# friendly while still supporting long-form flags like --train-config.
parse_cli_args <- function(args) {
  parsed <- list()
  i <- 1L

  while (i <= length(args)) {
    key <- args[[i]]
    if (!grepl("^--", key)) {
      stop(sprintf("Unexpected argument: %s", key))
    }

    name <- gsub("-", "_", sub("^--", "", key))
    if (i == length(args) || grepl("^--", args[[i + 1L]])) {
      parsed[[name]] <- TRUE
      i <- i + 1L
    } else {
      parsed[[name]] <- args[[i + 1L]]
      i <- i + 2L
    }
  }

  parsed
}

normalize_optional_path <- function(path_value) {
  if (is.null(path_value) || length(path_value) == 0) {
    return("")
  }

  path_value <- trimws(as.character(path_value[[1L]]))
  if (!nzchar(path_value)) {
    return("")
  }

  path.expand(path_value)
}

parse_bool <- function(value, default = FALSE) {
  if (is.null(value) || length(value) == 0) {
    return(default)
  }
  if (is.logical(value)) {
    return(isTRUE(value))
  }

  value <- tolower(trimws(as.character(value[[1L]])))
  if (value %in% c("true", "t", "1", "yes", "y")) {
    return(TRUE)
  }
  if (value %in% c("false", "f", "0", "no", "n")) {
    return(FALSE)
  }

  default
}

parse_int <- function(value, default = NA_integer_) {
  if (is.null(value) || length(value) == 0) {
    return(default)
  }
  parsed <- suppressWarnings(as.integer(value[[1L]]))
  if (is.na(parsed)) default else parsed
}

# Normalize a few user-friendly aliases onto the two actual execution modes.
parse_model_mode <- function(value, default = "refit") {
  value <- if (is.null(value) || length(value) == 0) default else value[[1L]]
  value <- tolower(trimws(as.character(value)))

  if (value %in% c("refit", "retrain", "train")) {
    return("refit")
  }
  if (value %in% c("pretrained", "saved", "saved_model", "saved_models",
                   "reuse", "transfer")) {
    return("pretrained")
  }

  stop(sprintf(
    "Invalid model mode: %s. Allowed values: refit, pretrained",
    value
  ))
}

# External evaluation can target one or more splits from the external
# dataset. "all" expands to train/validation/test for convenience.
parse_split_list <- function(value, default = "test") {
  value <- if (is.null(value) || length(value) == 0) default else value[[1L]]
  parts <- trimws(unlist(strsplit(as.character(value), ",")))
  parts <- parts[nzchar(parts)]

  if (length(parts) == 0) {
    parts <- default
  }

  if (any(tolower(parts) == "all")) {
    return(c("train", "validation", "test"))
  }

  parts <- tolower(parts)
  parts[parts %in% c("val", "valid")] <- "validation"
  parts[parts %in% c("te")] <- "test"
  parts[parts %in% c("tr")] <- "train"

  allowed <- c("train", "validation", "test")
  invalid <- setdiff(parts, allowed)
  if (length(invalid) > 0) {
    stop(sprintf(
      "Invalid split(s): %s. Allowed values: train, validation, test, all",
      paste(invalid, collapse = ", ")
    ))
  }

  unique(parts)
}

load_pipeline_config <- function(config_path) {
  config_path <- normalizePath(path.expand(config_path), mustWork = TRUE)
  cfg <- new.env(parent = globalenv())
  sys.source(config_path, envir = cfg)
  cfg$.__config_path__ <- config_path
  cfg
}

cfg_get <- function(cfg, name, default = NULL) {
  if (exists(name, envir = cfg, inherits = FALSE)) {
    get(name, envir = cfg, inherits = FALSE)
  } else {
    default
  }
}

number_to_word <- function(n) {
  words <- c("One", "Two", "Three", "Four", "Five", "Six", "Seven",
             "Eight", "Nine", "Ten")
  if (!is.na(n) && n >= 1 && n <= length(words)) {
    words[[n]]
  } else {
    as.character(n)
  }
}

path_safe_label <- function(value) {
  value <- as.character(value)
  value <- gsub("[^A-Za-z0-9_.-]+", "_", value)
  value <- gsub("_+", "_", value)
  value
}

normalize_run_label <- function(run_label = NULL) {
  if (is.null(run_label) || length(run_label) == 0) {
    return("")
  }

  run_label <- trimws(as.character(run_label[[1L]]))
  if (!nzchar(run_label)) {
    return("")
  }

  path_safe_label(run_label)
}

resolve_feature_arm_label <- function(cfg, feature_arm_arg = NULL) {
  feature_arm_arg <- normalize_optional_path(feature_arm_arg)
  if (nzchar(feature_arm_arg) &&
      !tolower(feature_arm_arg) %in% c("auto", "config")) {
    return(basename(feature_arm_arg))
  }

  as.character(cfg_get(cfg, "ATAC_FEATURE_APPROACH_LABEL", "peak_approach"))
}

# Feature directories follow the repo's existing convention: peak_approach
# typically uses OUTPUT_FEATURES_DIR directly, while alternate bin arms live in
# sibling or nested directories named after the feature arm.
resolve_feature_dir <- function(cfg, feature_arm = NULL, explicit_dir = NULL) {
  explicit_dir <- normalize_optional_path(explicit_dir)
  if (nzchar(explicit_dir)) {
    return(explicit_dir)
  }

  base_dir <- cfg_get(cfg, "OUTPUT_FEATURES_DIR", NULL)
  if (is.null(base_dir)) {
    stop("Config is missing OUTPUT_FEATURES_DIR")
  }
  base_dir <- path.expand(as.character(base_dir))

  feature_arm <- feature_arm %||% cfg_get(cfg, "ATAC_FEATURE_APPROACH_LABEL", "peak_approach")
  feature_arm <- trimws(as.character(feature_arm[[1L]]))

  if (!nzchar(feature_arm) ||
      tolower(feature_arm) %in% c("auto", "config", "peak_approach")) {
    return(base_dir)
  }

  base_leaf <- basename(base_dir)
  if (identical(base_leaf, feature_arm)) {
    return(base_dir)
  }

  if (grepl("^bins_[0-9]+bp_", base_leaf)) {
    return(file.path(dirname(base_dir), feature_arm))
  }

  file.path(base_dir, feature_arm)
}

# Build the cross-dataset output path by mirroring the regular model-result
# tree and swapping in a CROSS_DATASET branch plus the dataset-pair label.
resolve_cross_output_dir <- function(cfg, model_family, pair_label, feature_arm,
                                     explicit_dir = NULL,
                                     run_label = NULL) {
  explicit_dir <- normalize_optional_path(explicit_dir)
  if (nzchar(explicit_dir)) {
    return(explicit_dir)
  }

  run_label <- normalize_run_label(run_label)

  base_results_dir <- cfg_get(cfg, "BASE_RESULTS_DIR", NULL)
  if (is.null(base_results_dir)) {
    stop("Config is missing BASE_RESULTS_DIR. Pass --output-dir explicitly.")
  }

  dimred <- as.character(cfg_get(
    cfg, "DIMRED_METHOD_SUFFIX",
    cfg_get(cfg, "DIM_REDUCTION_METHOD", "method")
  ))
  metacell_param <- as.character(cfg_get(
    cfg, "METACELL_PARAM_DIR",
    paste0("k", cfg_get(cfg, "K_NEIGHBORS", "NA"))
  ))
  feature_param <- as.character(cfg_get(
    cfg, "FEATURE_PARAM_DIR",
    paste0("w", cfg_get(cfg, "GENE_WINDOW_KB", "NA"), "kb_hvg",
           cfg_get(cfg, "N_HVG_FEATURES", "NA"))
  ))

  if (identical(model_family, "LINEAR_AND_TREE_BASED")) {
    model_param <- as.character(cfg_get(
      cfg, "LINEAR_MODEL_PARAM_DIR",
      paste0("rf", cfg_get(cfg, "RF_N_TREES", "NA"), "_seed",
             cfg_get(cfg, "SEED_MODEL", "NA"))
    ))

    output_parts <- c(
      path.expand(as.character(base_results_dir)),
      "models", "CROSS_DATASET", model_family, pair_label,
      dimred, metacell_param, feature_param, model_param, feature_arm
    )
    if (nzchar(run_label)) {
      output_parts <- c(output_parts, run_label)
    }

    return(do.call(file.path, as.list(output_parts)))
  }

  if (identical(model_family, "NEURAL_NETWORKS")) {
    arch_label <- as.character(cfg_get(cfg, "NN_ARCH_LABEL", NULL))
    if (is.null(arch_label) || !nzchar(arch_label)) {
      n_layers <- parse_int(cfg_get(cfg, "NN_N_HIDDEN_LAYERS", 3L), 3L)
      arch_label <- paste0(number_to_word(n_layers), "_hidden_layer")
    }

    output_parts <- c(
      path.expand(as.character(base_results_dir)),
      "models", "CROSS_DATASET", model_family, pair_label,
      dimred, metacell_param, feature_param, arch_label, feature_arm
    )
    if (nzchar(run_label)) {
      output_parts <- c(output_parts, run_label)
    }

    return(do.call(file.path, as.list(output_parts)))
  }

  stop(sprintf("Unknown model family: %s", model_family))
}

append_mode_dir <- function(output_dir, model_mode) {
  output_dir <- path.expand(as.character(output_dir))
  model_mode <- trimws(as.character(model_mode[[1L]]))

  if (!nzchar(model_mode) || identical(model_mode, "refit")) {
    return(output_dir)
  }

  mode_dir <- paste0("mode_", model_mode)
  if (identical(basename(output_dir), mode_dir)) {
    return(output_dir)
  }

  file.path(output_dir, mode_dir)
}

# In pretrained mode we need to find the original within-dataset model output
# directory so we can load the saved per-gene artifacts from the source run.
resolve_source_model_dir <- function(cfg, model_family, explicit_dir = NULL) {
  explicit_dir <- normalize_optional_path(explicit_dir)
  if (nzchar(explicit_dir)) {
    return(explicit_dir)
  }

  if (identical(model_family, "LINEAR_AND_TREE_BASED")) {
    model_dir <- cfg_get(cfg, "OUTPUT_MODELS_LINEAR_DIR", NULL)
  } else if (identical(model_family, "NEURAL_NETWORKS")) {
    model_dir <- cfg_get(cfg, "OUTPUT_MODELS_NN_DIR", NULL)
  } else {
    stop(sprintf("Unknown model family: %s", model_family))
  }

  if (is.null(model_dir) || !nzchar(as.character(model_dir))) {
    stop(sprintf(
      "Config is missing the source model directory for %s.",
      model_family
    ))
  }

  path.expand(as.character(model_dir))
}

# Saved model layouts can vary a little across runs, so this helper first
# checks the expected paths and then falls back to a recursive search.
find_gene_artifact <- function(model_base_dir, gene_set_name, gene_name, filename) {
  model_base_dir <- path.expand(as.character(model_base_dir))

  candidates <- c(
    file.path(model_base_dir, gene_set_name, gene_name, filename),
    file.path(model_base_dir, gene_name, filename)
  )
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) > 0) {
    return(normalizePath(candidates[[1L]], mustWork = TRUE))
  }

  matches <- list.files(
    model_base_dir,
    pattern = paste0("^", gsub("\\.", "\\\\.", basename(filename)), "$"),
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(matches) == 0) {
    return("")
  }

  gene_token <- paste0(.Platform$file.sep, gene_name, .Platform$file.sep)
  matches <- matches[grepl(gene_token, matches, fixed = TRUE)]
  if (length(matches) == 0) {
    return("")
  }

  set_token <- paste0(.Platform$file.sep, gene_set_name, .Platform$file.sep)
  set_matches <- matches[grepl(set_token, matches, fixed = TRUE)]
  if (length(set_matches) > 0) {
    matches <- set_matches
  }

  normalizePath(matches[[1L]], mustWork = TRUE)
}

detect_gene_sets <- function(feature_dir) {
  candidates <- c("HVG", "Random_genes")
  present <- candidates[file.exists(file.path(
    path.expand(feature_dir), candidates, "gene_specific_features.rds"
  ))]
  present
}

resolve_gene_sets_to_process <- function(train_feature_dir, test_feature_dir,
                                         gene_set_arg = NULL,
                                         config_gene_set = "both") {
  available <- intersect(
    detect_gene_sets(train_feature_dir),
    detect_gene_sets(test_feature_dir)
  )

  gene_set <- gene_set_arg %||% config_gene_set %||% "both"
  gene_set <- as.character(gene_set[[1L]])
  if (!nzchar(gene_set) || tolower(gene_set) %in% c("both", "all")) {
    return(available)
  }

  if (tolower(gene_set) == "random") {
    gene_set <- "Random_genes"
  }

  intersect(available, gene_set)
}

load_gene_features <- function(feature_dir, gene_set_name) {
  feature_file <- file.path(
    path.expand(feature_dir), gene_set_name, "gene_specific_features.rds"
  )
  if (!file.exists(feature_file)) {
    stop(sprintf("Feature file not found: %s", feature_file))
  }
  readRDS(feature_file)
}

# Cross-dataset evaluation always uses source-training-derived scaling so the
# external data is transformed exactly the way the source model expects.
fit_minmax_scaler <- function(X_train) {
  X_train <- as.matrix(X_train)
  mins <- apply(X_train, 2L, min, na.rm = TRUE)
  maxs <- apply(X_train, 2L, max, na.rm = TRUE)
  ranges <- maxs - mins
  zerov <- which(!is.finite(ranges) | ranges == 0)
  if (length(zerov) > 0) {
    ranges[zerov] <- 1
  }

  list(mins = mins, ranges = ranges, zero_variance_idx = zerov)
}

apply_minmax_scaler <- function(X, scaler) {
  X <- as.matrix(X)
  X <- sweep(X, 2L, scaler$mins, "-")
  X <- sweep(X, 2L, scaler$ranges, "/")
  if (length(scaler$zero_variance_idx) > 0) {
    X[, scaler$zero_variance_idx] <- 0
  }
  X
}

rmse_metric <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  if (!any(ok)) return(NA_real_)
  sqrt(mean((y[ok] - p[ok])^2))
}

r2_metric <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  if (!any(ok)) return(NA_real_)
  y <- y[ok]
  p <- p[ok]
  ss_tot <- sum((y - mean(y))^2)
  if (!is.finite(ss_tot) || ss_tot == 0) return(NA_real_)
  1 - sum((y - p)^2) / ss_tot
}

spearman_metric <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  if (sum(ok) < 2) return(NA_real_)
  suppressWarnings(stats::cor(y[ok], p[ok], method = "spearman"))
}

make_metric_row <- function(model_name, eval_set, pred) {
  data.frame(
    Model = model_name,
    Split = eval_set$label,
    EvalDataset = eval_set$dataset,
    EvalSourceSplit = eval_set$source_split,
    RMSE = rmse_metric(eval_set$y, pred),
    R2 = r2_metric(eval_set$y, pred),
    Spearman = spearman_metric(eval_set$y, pred),
    stringsAsFactors = FALSE
  )
}

# Older saved bundles may store preprocessing information in slightly
# different shapes. This loader reconstructs a consistent feature list + scaler
# so pretrained transfer can work across historical step-05 outputs.
load_pretrained_linear_bundle <- function(model_path, train_gene = NULL, gene_name = NULL) {
  raw_bundle <- readRDS(model_path)
  preprocessing <- raw_bundle$preprocessing %||% list()
  best_model <- raw_bundle$best_model %||% list()

  feature_names <- preprocessing$feature_names %||% character(0)
  if (length(feature_names) == 0 && !is.null(train_gene)) {
    feature_names <- colnames(train_gene$train$X)
    if (!is.null(gene_name)) {
      feature_names <- setdiff(feature_names, gene_name)
    }
  }
  feature_names <- as.character(feature_names)

  mins <- preprocessing$mins %||% NULL
  ranges <- preprocessing$ranges %||% NULL
  zero_variance_features <- preprocessing$zero_variance_features %||% character(0)
  scaler <- preprocessing$scaler %||% NULL

  if ((is.null(scaler) || is.null(scaler$mins) || is.null(scaler$ranges)) &&
      !is.null(mins) && !is.null(ranges)) {
    zero_idx <- match(zero_variance_features, feature_names)
    zero_idx <- zero_idx[!is.na(zero_idx)]
    scaler <- list(
      mins = mins,
      ranges = ranges,
      zero_variance_idx = zero_idx
    )
  }

  if ((is.null(scaler) || is.null(scaler$mins) || is.null(scaler$ranges)) &&
      !is.null(train_gene) &&
      length(feature_names) > 0 &&
      all(feature_names %in% colnames(train_gene$train$X))) {
    scaler <- fit_minmax_scaler(train_gene$train$X[, feature_names, drop = FALSE])
  }

  list(
    best_model_name = as.character(best_model$name %||% raw_bundle$metadata$selected_model %||% "PretrainedModel"),
    fit = best_model$fit %||% NULL,
    feature_names = feature_names,
    scaler = scaler,
    selection_metrics = raw_bundle$selection_metrics %||% NULL,
    metadata = raw_bundle$metadata %||% list(),
    raw = raw_bundle
  )
}

# Refit mode: derive a shared predictor space by intersecting feature names
# across all required source and external splits for this gene. This is why
# peak-based ATAC transfer can collapse to RNA-only when peak IDs do not match
# exactly across datasets.
prepare_cross_gene_data <- function(train_gene, test_gene, gene_name,
                                    train_dataset, test_dataset,
                                    external_splits = "test",
                                    min_common_features = 1L,
                                    keep_features = NULL) {
  source_splits <- c("train", "validation", "test")
  external_splits <- parse_split_list(external_splits, default = "test")
  required_splits <- unique(c(source_splits, external_splits))

  missing_source <- required_splits[!vapply(required_splits, function(split) {
    !is.null(train_gene[[split]]) && !is.null(train_gene[[split]]$X)
  }, logical(1L))]
  if (length(missing_source) > 0) {
    return(list(
      status = "failed",
      error = sprintf("Source gene is missing split(s): %s",
                      paste(missing_source, collapse = ", "))
    ))
  }

  missing_target <- external_splits[!vapply(external_splits, function(split) {
    !is.null(test_gene[[split]]) && !is.null(test_gene[[split]]$X)
  }, logical(1L))]
  if (length(missing_target) > 0) {
    return(list(
      status = "failed",
      error = sprintf("External gene is missing split(s): %s",
                      paste(missing_target, collapse = ", "))
    ))
  }

  matrices <- c(
    lapply(source_splits, function(split) train_gene[[split]]$X),
    lapply(external_splits, function(split) test_gene[[split]]$X)
  )
  feature_lists <- lapply(matrices, colnames)
  common_features <- Reduce(intersect, feature_lists)
  common_features <- setdiff(common_features, gene_name)
  # Restrict to the requested predictors (e.g. RNA genes only)
  if (!is.null(keep_features)) common_features <- intersect(common_features, keep_features)
  # Preserve the source training-column order so downstream model fitting and
  # coefficient reporting stay consistent with the source representation.
  source_order <- colnames(train_gene$train$X)
  feature_order <- source_order[source_order %in% common_features]
  source_feature_count <- length(setdiff(colnames(train_gene$train$X), gene_name))
  external_feature_count <- length(setdiff(colnames(test_gene[[external_splits[[1L]]]]$X), gene_name))

  cat(sprintf(
    "  Feature alignment: %d source / %d external -> %d common (dropped %d / %d)\n",
    source_feature_count,
    external_feature_count,
    length(feature_order),
    max(source_feature_count - length(feature_order), 0L),
    max(external_feature_count - length(feature_order), 0L)
  ))

  if (length(feature_order) < min_common_features) {
    return(list(
      status = "failed",
      error = sprintf("Only %d common predictor feature(s); minimum is %d",
                      length(feature_order), min_common_features)
    ))
  }

  source_label <- c(
    train = "SourceTrain",
    validation = "SourceVal",
    test = "SourceTest"
  )
  external_label <- c(
    train = "ExternalTrain",
    validation = "ExternalVal",
    test = "ExternalTest"
  )

  make_eval <- function(gene_obj, split, dataset, label) {
    split_obj <- gene_obj[[split]]
    list(
      X = split_obj$X[, feature_order, drop = FALSE],
      y = as.numeric(split_obj$y),
      cells = split_obj$cells,
      dataset = dataset,
      source_split = split,
      label = label
    )
  }

  eval_sets <- list()
  for (split in source_splits) {
    eval_sets[[source_label[[split]]]] <- make_eval(
      train_gene, split, train_dataset, source_label[[split]]
    )
  }
  for (split in external_splits) {
    eval_sets[[external_label[[split]]]] <- make_eval(
      test_gene, split, test_dataset, external_label[[split]]
    )
  }

  # FeatureType is used only for bookkeeping/reporting. Anything not shared as
  # an HVG is counted as ATAC here, which is why exact-name ATAC overlap matters.
  hvg_train <- train_gene$hvg_feature_names %||% character(0)
  hvg_test <- test_gene$hvg_feature_names %||% character(0)
  common_hvgs <- intersect(feature_order, intersect(hvg_train, hvg_test))
  feature_type <- ifelse(feature_order %in% common_hvgs, "RNA_HVG", "ATAC")
  external_reference_split <- external_splits[[1L]]
  external_reference_X <- test_gene[[external_reference_split]]$X

  feature_alignment <- data.frame(
    Feature = feature_order,
    FeatureType = feature_type,
    SourceColumnIndex = match(feature_order, colnames(train_gene$train$X)),
    ExternalColumnIndex = match(feature_order, colnames(external_reference_X)),
    stringsAsFactors = FALSE
  )

  # Fit scaling on the source training split only, then apply the same scaler
  # to source validation/test and all external evaluation splits.
  scaler <- fit_minmax_scaler(eval_sets$SourceTrain$X)
  for (name in names(eval_sets)) {
    eval_sets[[name]]$X <- apply_minmax_scaler(eval_sets[[name]]$X, scaler)
    rownames(eval_sets[[name]]$X) <- eval_sets[[name]]$cells
  }

  list(
    status = "success",
    gene_name = gene_name,
    eval_sets = eval_sets,
    feature_names = feature_order,
    feature_alignment = feature_alignment,
    scaler = scaler,
    n_common_features = length(feature_order),
    n_common_hvg_features = sum(feature_type == "RNA_HVG"),
    n_common_atac_features = sum(feature_type == "ATAC"),
    n_source_features = ncol(train_gene$train$X),
    n_external_features = ncol(external_reference_X)
  )
}

# Pretrained mode: do not rediscover a shared feature space. Instead, require
# that the exact saved predictor list for the source model is present in both
# the source feature object and the external dataset, then rebuild matrices in
# that saved order. For peak-based transfer this usually means you need a shared
# peak definition, such as consensus peaks.
prepare_pretrained_gene_data <- function(train_gene, test_gene, gene_name,
                                         feature_names,
                                         train_dataset, test_dataset,
                                         external_splits = "test",
                                         scaler = NULL,
                                         min_common_features = 1L) {
  source_splits <- c("train", "validation", "test")
  external_splits <- parse_split_list(external_splits, default = "test")
  required_splits <- unique(c(source_splits, external_splits))

  feature_names <- unique(setdiff(as.character(feature_names), gene_name))
  feature_names <- feature_names[nzchar(feature_names)]
  if (length(feature_names) == 0) {
    return(list(
      status = "failed",
      error = "Saved model does not expose any predictor feature names"
    ))
  }

  missing_source <- required_splits[!vapply(required_splits, function(split) {
    !is.null(train_gene[[split]]) && !is.null(train_gene[[split]]$X)
  }, logical(1L))]
  if (length(missing_source) > 0) {
    return(list(
      status = "failed",
      error = sprintf("Source gene is missing split(s): %s",
                      paste(missing_source, collapse = ", "))
    ))
  }

  missing_target <- external_splits[!vapply(external_splits, function(split) {
    !is.null(test_gene[[split]]) && !is.null(test_gene[[split]]$X)
  }, logical(1L))]
  if (length(missing_target) > 0) {
    return(list(
      status = "failed",
      error = sprintf("External gene is missing split(s): %s",
                      paste(missing_target, collapse = ", "))
    ))
  }

  # The saved model can only be reused if every expected predictor survives in
  # the current source features and is also available in the external dataset.
  source_available <- Reduce(intersect, lapply(source_splits, function(split) {
    colnames(train_gene[[split]]$X)
  }))
  external_available <- Reduce(intersect, lapply(external_splits, function(split) {
    colnames(test_gene[[split]]$X)
  }))

  missing_source_features <- setdiff(feature_names, source_available)
  if (length(missing_source_features) > 0) {
    overlap_source_features <- intersect(feature_names, source_available)
    example_missing <- paste(utils::head(missing_source_features, 5L), collapse = ", ")
    return(list(
      status = "failed",
      error = sprintf(
        paste(
          "Saved model expects %d/%d source feature(s) missing from the source feature object",
          "(%d feature(s) still overlap). Example missing feature(s): %s"
        ),
        length(missing_source_features),
        length(feature_names),
        length(overlap_source_features),
        if (nzchar(example_missing)) example_missing else "<none>"
      )
    ))
  }

  missing_external_features <- setdiff(feature_names, external_available)
  if (length(missing_external_features) > 0) {
    overlap_external_features <- intersect(feature_names, external_available)
    example_missing <- paste(utils::head(missing_external_features, 5L), collapse = ", ")
    return(list(
      status = "failed",
      error = sprintf(
        paste(
          "External dataset is missing %d/%d feature(s) required by the saved model",
          "(%d feature(s) overlap). Example missing feature(s): %s"
        ),
        length(missing_external_features),
        length(feature_names),
        length(overlap_external_features),
        if (nzchar(example_missing)) example_missing else "<none>"
      )
    ))
  }

  if (length(feature_names) < min_common_features) {
    return(list(
      status = "failed",
      error = sprintf("Only %d predictor feature(s); minimum is %d",
                      length(feature_names), min_common_features)
    ))
  }

  source_label <- c(
    train = "SourceTrain",
    validation = "SourceVal",
    test = "SourceTest"
  )
  external_label <- c(
    train = "ExternalTrain",
    validation = "ExternalVal",
    test = "ExternalTest"
  )

  make_eval <- function(gene_obj, split, dataset, label) {
    split_obj <- gene_obj[[split]]
    list(
      X = split_obj$X[, feature_names, drop = FALSE],
      y = as.numeric(split_obj$y),
      cells = split_obj$cells,
      dataset = dataset,
      source_split = split,
      label = label
    )
  }

  eval_sets <- list()
  for (split in source_splits) {
    eval_sets[[source_label[[split]]]] <- make_eval(
      train_gene, split, train_dataset, source_label[[split]]
    )
  }
  for (split in external_splits) {
    eval_sets[[external_label[[split]]]] <- make_eval(
      test_gene, split, test_dataset, external_label[[split]]
    )
  }

  hvg_train <- train_gene$hvg_feature_names %||% character(0)
  hvg_test <- test_gene$hvg_feature_names %||% character(0)
  common_hvgs <- intersect(feature_names, intersect(hvg_train, hvg_test))
  feature_type <- ifelse(feature_names %in% common_hvgs, "RNA_HVG", "ATAC")
  external_reference_split <- external_splits[[1L]]
  external_reference_X <- test_gene[[external_reference_split]]$X

  feature_alignment <- data.frame(
    Feature = feature_names,
    FeatureType = feature_type,
    SourceColumnIndex = match(feature_names, colnames(train_gene$train$X)),
    ExternalColumnIndex = match(feature_names, colnames(external_reference_X)),
    stringsAsFactors = FALSE
  )

  # Prefer the scaler bundled with the saved model. If it is missing, rebuild
  # the scaler from the source training matrix using the saved feature order.
  if (is.null(scaler) || is.null(scaler$mins) || is.null(scaler$ranges)) {
    scaler <- fit_minmax_scaler(eval_sets$SourceTrain$X)
  }
  if (is.null(scaler$zero_variance_idx)) {
    scaler$zero_variance_idx <- integer(0)
  }

  for (name in names(eval_sets)) {
    eval_sets[[name]]$X <- apply_minmax_scaler(eval_sets[[name]]$X, scaler)
    rownames(eval_sets[[name]]$X) <- eval_sets[[name]]$cells
  }

  list(
    status = "success",
    gene_name = gene_name,
    eval_sets = eval_sets,
    feature_names = feature_names,
    feature_alignment = feature_alignment,
    scaler = scaler,
    n_common_features = length(feature_names),
    n_common_hvg_features = sum(feature_type == "RNA_HVG"),
    n_common_atac_features = sum(feature_type == "ATAC"),
    n_source_features = ncol(train_gene$train$X),
    n_external_features = ncol(external_reference_X)
  )
}

prediction_frame <- function(eval_set, predictions) {
  data.frame(
    Cell_ID = eval_set$cells,
    Dataset = eval_set$dataset,
    SourceSplit = eval_set$source_split,
    Actual = eval_set$y,
    predictions,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

# Collect per-gene outputs into the standard cross-dataset summary tables so
# downstream analysis can work at the gene-set/run level instead of one gene at
# a time.
write_cross_aggregate <- function(results, output_dir, gene_set_name) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  status_report <- do.call(rbind, lapply(results, function(x) {
    data.frame(
      Gene = x$gene %||% NA_character_,
      Status = x$status %||% "failed",
      GeneSet = gene_set_name,
      Error = x$error %||% "",
      stringsAsFactors = FALSE
    )
  }))
  utils::write.csv(
    status_report,
    file.path(output_dir, "processing_status.csv"),
    row.names = FALSE
  )

  metrics <- do.call(rbind, lapply(results, function(x) {
    if (identical(x$status, "success")) x$metrics else NULL
  }))

  if (!is.null(metrics) && nrow(metrics) > 0) {
    utils::write.csv(
      metrics,
      file.path(output_dir, "all_genes_cross_dataset_metrics.csv"),
      row.names = FALSE
    )

    summary <- metrics |>
      dplyr::group_by(Model, Split, EvalDataset, EvalSourceSplit) |>
      dplyr::summarise(
        N_Genes = dplyr::n_distinct(Gene),
        Median_R2 = stats::median(R2, na.rm = TRUE),
        Median_RMSE = stats::median(RMSE, na.rm = TRUE),
        Median_Spearman = stats::median(Spearman, na.rm = TRUE),
        Mean_R2 = mean(R2, na.rm = TRUE),
        SD_R2 = stats::sd(R2, na.rm = TRUE),
        Mean_RMSE = mean(RMSE, na.rm = TRUE),
        Mean_Spearman = mean(Spearman, na.rm = TRUE),
        .groups = "drop"
      )

    utils::write.csv(
      summary,
      file.path(output_dir, "summary_statistics.csv"),
      row.names = FALSE
    )

    return(list(status = status_report, metrics = metrics, summary = summary))
  }

  list(status = status_report, metrics = NULL, summary = NULL)
}
