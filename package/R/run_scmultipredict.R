# Feature set labels used in result tables
FEATURE_SET_LABELS <- c(rna = "RNA-only", atac = "ATAC-only", rna_atac = "RNA + ATAC")

#' Predict every target gene of one cell population
#'
#' Builds the metacells once, then for each feature set chooses the predictors
#' ([prepare_features()]), and for each target gene fits the models
#' ([fit_models()]) and scores them on the training, validation and test cells
#' ([evaluate()]).
#'
#' @param object Seurat object with `RNA` and `ATAC` assays and a `data_split`
#'   column (see [split_cells()]).
#' @param targets Target genes (see [select_targets()]).
#' @param feature_sets Any of `"rna"`, `"atac"` and `"rna_atac"`.
#' @param bins Optional bin count matrix from [count_bins()]; if given, ATAC
#'   features are bins instead of peaks.
#' @param metacells Optional output of [build_metacells()] for `object`; if
#'   given, it is used instead of building the metacells again (and `bins` is
#'   ignored), so genes can be run in separate jobs.
#' @param config Settings from [scmp_config()].
#' @param n_cores Genes fitted in parallel (forked processes; 1 on Windows).
#' @param keep_predictions Keep the predictions of every cell.
#'
#' @return A list: `metrics` (one row per gene, feature set, model and split),
#'   `predictions` (or `NULL`), `features` (the [prepare_features()] output per
#'   feature set), `failed` (genes that stopped with an error) and `config`.
#' @export
run_scmultipredict <- function(object, targets, feature_sets = c("rna", "atac", "rna_atac"), bins = NULL,
                               config = scmp_config(), n_cores = 1, keep_predictions = FALSE, metacells = NULL) {
  feature_sets <- match.arg(feature_sets, names(FEATURE_SET_LABELS), several.ok = TRUE)
  if (.Platform$OS.type == "windows") n_cores <- 1
  if (is.null(metacells)) {
    metacells <- build_metacells(object, config, bins)
  } else if (!identical(metacells$train$cells, colnames(object)[object$data_split == "train"])) {
    stop("`metacells` were not built from `object` (training cells differ)")
  }
  representation <- if (metacells$train$atac$type == "peaks") "Peaks" else "Bins"
  sets <- c(train = "train", validation = "validation", test = "test")

  # Fits and scores one gene; returns its metrics and predictions
  one_gene <- function(gene, plan) {
    data <- gene_features(plan, metacells, gene)
    fit <- fit_models(data, config)
    metrics <- list()
    predictions <- list()
    for (set in sets) {
      p <- predict_models(fit, data[[set]]$X)
      metrics[[set]] <- cbind(split = set, evaluate(data[[set]]$y, p), n_features = ncol(data$train$X))
      if (keep_predictions) {
        predictions[[set]] <- data.frame(cell = data[[set]]$cells, split = set, observed = data[[set]]$y,
                                         stats::setNames(p, MODEL_LABELS[names(p)]), check.names = FALSE)
      }
    }
    list(metrics = do.call(rbind, metrics), predictions = do.call(rbind, predictions))
  }

  metrics <- list()
  predictions <- list()
  plans <- list()
  failed <- list()
  for (fs in feature_sets) {
    plan <- prepare_features(object, metacells, targets, fs, config)
    plans[[fs]] <- plan
    message(sprintf("%s: fitting %d genes", FEATURE_SET_LABELS[[fs]], length(plan$targets)))
    res <- parallel::mclapply(plan$targets, function(g) tryCatch(one_gene(g, plan), error = function(e) e),
                              mc.cores = n_cores)
    names(res) <- plan$targets
    # Labels of this feature set, added to every row
    label <- data.frame(feature_set = FEATURE_SET_LABELS[[fs]],
                        atac_representation = if (fs == "rna") NA_character_ else representation)
    for (g in plan$targets) {
      r <- res[[g]]
      if (inherits(r, "error")) {
        failed[[length(failed) + 1]] <- data.frame(target_gene = g, label, error = conditionMessage(r))
        next
      }
      metrics[[length(metrics) + 1]] <- data.frame(target_gene = g, label, r$metrics)
      if (keep_predictions) predictions[[length(predictions) + 1]] <- data.frame(target_gene = g, label, r$predictions,
                                                                                 check.names = FALSE)
    }
  }
  if (length(failed) > 0) warning(length(failed), " gene model(s) stopped with an error; see `failed`")

  # Cells per split, shared by all genes
  n_cells <- table(factor(object$data_split, levels = sets))
  metrics <- do.call(rbind, metrics)
  if (!is.null(metrics)) {
    metrics$n_train <- n_cells[["train"]]
    metrics$n_validation <- n_cells[["validation"]]
    metrics$n_test <- n_cells[["test"]]
    rownames(metrics) <- NULL
  }
  list(metrics = metrics, predictions = if (keep_predictions) do.call(rbind, predictions) else NULL,
       features = plans, failed = do.call(rbind, failed), config = config)
}

#' Save the results of run_scmultipredict()
#'
#' Writes `metrics.csv`, `predictions.csv.gz` (if kept), `failed.csv` (if any),
#' the predictors of each feature set and the settings used (`config.yaml`).
#'
#' @param results Output of [run_scmultipredict()].
#' @param dir Output folder (created if needed).
#'
#' @return The output folder, invisibly.
#' @export
write_results <- function(results, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(results$metrics, file.path(dir, "metrics.csv"), row.names = FALSE)
  if (!is.null(results$predictions)) {
    con <- gzfile(file.path(dir, "predictions.csv.gz"), "w")
    utils::write.csv(results$predictions, con, row.names = FALSE)
    close(con)
  }
  if (!is.null(results$failed)) utils::write.csv(results$failed, file.path(dir, "failed.csv"), row.names = FALSE)
  # Predictors per feature set: RNA predictors (one list) and ATAC features per gene
  for (fs in names(results$features)) {
    plan <- results$features[[fs]]
    if (!is.null(plan$rna_predictors)) writeLines(plan$rna_predictors, file.path(dir, paste0("rna_predictors_", fs, ".txt")))
    if (!is.null(plan$atac_features)) {
      atac <- data.frame(target_gene = rep(names(plan$atac_features), lengths(plan$atac_features)),
                         feature = unlist(plan$atac_features, use.names = FALSE))
      utils::write.csv(atac, file.path(dir, paste0("atac_features_", fs, ".csv")), row.names = FALSE)
    }
  }
  yaml::write_yaml(results$config, file.path(dir, "config.yaml"))
  invisible(dir)
}

#' Write the predictors of each gene for the Python models
#'
#' One folder per gene with `train.csv`, `val.csv` and `test.csv` (columns
#' `cell_id`, `y`, then the predictors, unscaled) and `feature_metadata.csv`
#' (feature type and genomic position), the input of the MLP and ResNet scripts.
#'
#' @param plan Output of [prepare_features()].
#' @param metacells Output of [build_metacells()] (the one the plan was made from).
#' @param dir Output folder (created if needed).
#' @param genes Genes to export (default: all targets of the plan).
#'
#' @return The output folder, invisibly.
#' @export
export_for_python <- function(plan, metacells, dir, genes = plan$targets) {
  missing <- setdiff(genes, plan$targets)
  if (length(missing) > 0) stop("not targets of `plan`: ", paste(missing, collapse = ", "))
  files <- c(train = "train.csv", validation = "val.csv", test = "test.csv")
  for (gene in genes) {
    data <- gene_features(plan, metacells, gene)
    gene_dir <- file.path(dir, gene)
    dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)
    for (set in names(files)) {
      d <- data[[set]]
      utils::write.csv(data.frame(cell_id = d$cells, y = d$y, as.matrix(d$X), check.names = FALSE),
                       file.path(gene_dir, files[[set]]), row.names = FALSE)
    }
    # Feature type and position: peaks are chr-start-end, bins chr:start-end, RNA predictors have no position
    features <- colnames(data$train$X)
    is_atac <- features %in% plan$atac_features[[gene]]
    parts <- regmatches(features, regexec("^(.+)[-:]([0-9]+)-([0-9]+)$", features))
    position <- function(i) ifelse(is_atac, vapply(parts, function(x) if (length(x) == 4) x[i] else NA_character_, ""), NA)
    meta <- data.frame(Feature = features,
                       Feature_Type = ifelse(is_atac, sub("s$", "", plan$atac_type), "hvg"),
                       Chr = position(2), Start = as.numeric(position(3)), End = as.numeric(position(4)))
    meta$Midpoint <- (meta$Start + meta$End) / 2
    utils::write.csv(meta, file.path(gene_dir, "feature_metadata.csv"), row.names = FALSE)
  }
  invisible(dir)
}
