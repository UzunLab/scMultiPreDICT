# Model keys used in config$models$use, and their labels in result tables
MODEL_LABELS <- c(ols = "OLS", ridge = "Ridge", lasso = "Lasso", elastic_net = "Elastic Net",
                  random_forest = "Random Forest", xgboost = "XGBoost")

#' Fit the regression models of one target gene
#'
#' Scales the predictors to \[0, 1\] with the minimum and range of the training
#' cells, then fits the models listed in `config$models$use` on the training
#' cells: OLS, Ridge, Lasso and Elastic Net (glmnet, lambda chosen by
#' cross-validation), Random Forest (ranger) and XGBoost (early stopping on the
#' validation cells). A model that fails to fit is returned as `NULL`.
#'
#' The random state matches the manuscript run when all six models are fitted:
#' the seed is set once before OLS (the glmnet folds follow in model order) and
#' again before XGBoost.
#'
#' @param data Output of [gene_features()] for one gene.
#' @param config Settings from [scmp_config()]; uses its `models` section.
#'
#' @return A list with `scaling` (`features`, `mins`, `ranges`, `zero_range`)
#'   and `models` (one fit per model in `config$models$use`, `NULL` if it failed).
#' @export
fit_models <- function(data, config = scmp_config()) {
  s <- config$models
  use <- s$use
  unknown <- setdiff(use, names(MODEL_LABELS))
  if (length(unknown) > 0) stop("unknown model(s) in models$use: ", paste(unknown, collapse = ", "))
  X_tr <- as.matrix(data$train$X)
  y_tr <- data$train$y
  if (ncol(X_tr) == 0) stop("no predictors")
  if ("xgboost" %in% use && nrow(data$validation$X) == 0) {
    stop("XGBoost needs validation cells for early stopping; add a validation split or drop xgboost from models$use")
  }

  # Min-max scaling fitted on the training cells; columns with zero range are set to 0
  mins <- apply(X_tr, 2, min, na.rm = TRUE)
  ranges <- apply(X_tr, 2, max, na.rm = TRUE) - mins
  zero_range <- which(!is.finite(ranges) | ranges == 0)
  ranges[zero_range] <- 1
  scaling <- list(features = colnames(X_tr), mins = mins, ranges = ranges, zero_range = zero_range)
  X_tr <- scale_features(X_tr, scaling)

  # Returns NULL instead of stopping when a model cannot be fitted
  try_fit <- function(expr) tryCatch(expr, error = function(e) NULL)
  glmnet_fit <- function(alpha) {
    try_fit(glmnet::cv.glmnet(X_tr, y_tr, alpha = alpha, family = "gaussian", standardize = FALSE,
                              nfolds = s$glmnet_folds))
  }

  models <- list()
  set.seed(s$seed)
  if ("ols" %in% use) {
    models["ols"] <- list(try_fit(stats::lm(y ~ ., data = data.frame(y = y_tr, X_tr, check.names = FALSE),
                                            model = FALSE, x = FALSE, y = FALSE, qr = TRUE)))
  }
  if ("ridge" %in% use) models["ridge"] <- list(glmnet_fit(0))
  if ("lasso" %in% use) models["lasso"] <- list(glmnet_fit(1))
  if ("elastic_net" %in% use) models["elastic_net"] <- list(glmnet_fit(0.5))
  if ("random_forest" %in% use) {
    models["random_forest"] <- list(try_fit(ranger::ranger(
      x = X_tr, y = y_tr, mtry = max(1, floor(ncol(X_tr) / 3)), num.trees = s$rf_trees, seed = s$seed,
      importance = "impurity", num.threads = s$rf_threads, write.forest = TRUE)))
  }
  if ("xgboost" %in% use) {
    set.seed(s$seed)
    X_va <- scale_features(as.matrix(data$validation$X), scaling)
    models["xgboost"] <- list(try_fit({
      dtrain <- xgboost::xgb.DMatrix(data = X_tr, label = y_tr)
      dval <- xgboost::xgb.DMatrix(data = X_va, label = data$validation$y)
      xgboost::xgb.train(
        params = list(objective = "reg:squarederror", eta = s$xgb_eta, max_depth = s$xgb_max_depth,
                      subsample = s$xgb_subsample, colsample_bytree = s$xgb_colsample,
                      min_child_weight = s$xgb_min_child_weight, gamma = 0, alpha = 0, lambda = 1,
                      nthread = s$xgb_threads),
        data = dtrain, nrounds = s$xgb_max_rounds, evals = list(train = dtrain, val = dval),
        early_stopping_rounds = s$xgb_early_stopping, verbose = 0)
    }))
  }
  failed <- names(models)[vapply(models, is.null, logical(1))]
  if (length(failed) > 0) warning("model(s) not fitted: ", paste(failed, collapse = ", "))
  list(scaling = scaling, models = models, glmnet_lambda = s$glmnet_lambda)
}

#' Predict with the models of one target gene
#'
#' @param fit Output of [fit_models()].
#' @param X Cells x features, same columns as the training predictors (unscaled).
#'
#' @return A named list of numeric vectors, one per model (`NA` for a model that
#'   was not fitted or cannot predict, such as a rank-deficient OLS fit).
#' @export
predict_models <- function(fit, X) {
  X <- as.matrix(X)
  if (!identical(colnames(X), fit$scaling$features)) stop("columns of `X` differ from the training predictors")
  X <- scale_features(X, fit$scaling)
  lapply(stats::setNames(names(fit$models), names(fit$models)), function(m) {
    model <- fit$models[[m]]
    if (is.null(model)) return(rep(NA_real_, nrow(X)))
    # A model whose prediction fails gets NA for every cell
    tryCatch({
      if (m == "ols") {
        as.numeric(suppressWarnings(stats::predict(model, as.data.frame(X))))
      } else if (m == "random_forest") {
        as.numeric(stats::predict(model, data = as.data.frame(X))$predictions)
      } else if (m == "xgboost") {
        as.numeric(stats::predict(model, X))
      } else {
        as.numeric(stats::predict(model, X, s = fit$glmnet_lambda))
      }
    }, error = function(e) rep(NA_real_, nrow(X)))
  })
}

#' Score predictions against the observed expression
#'
#' Spearman correlation, R^2 and RMSE per model. When a model predicts the
#' same value for every cell while the observed expression varies, its Spearman
#' correlation is scored 0 and flagged. Models left without a Spearman
#' correlation get a reason.
#'
#' @param y Observed expression of the cells.
#' @param predictions Output of [predict_models()] for the same cells.
#'
#' @return A data frame with one row per model: `model`, `spearman`, `r2`,
#'   `rmse`, `constant_prediction_scored_zero` and `excluded_reason`.
#' @export
evaluate <- function(y, predictions) {
  y_varies <- stats::sd(y, na.rm = TRUE) > 0
  rows <- lapply(names(predictions), function(m) {
    p <- predictions[[m]]
    rmse <- sqrt(mean((y - p)^2, na.rm = TRUE))
    r2 <- 1 - sum((y - p)^2, na.rm = TRUE) / sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
    # Spearman over cells with both values (NA when fewer than two)
    ok <- !is.na(y) & !is.na(p)
    spearman <- if (sum(ok) > 1) suppressWarnings(stats::cor(y[ok], p[ok], method = "spearman")) else NA_real_
    # Constant prediction of a varying observation: scored 0
    constant <- is.na(spearman) && !is.na(rmse) && isTRUE(y_varies)
    if (constant) spearman <- 0
    reason <- if (!is.na(spearman)) NA_character_ else if (is.na(rmse)) "No prediction (model not fitted or not estimable)" else
      if (!isTRUE(y_varies)) "Observed expression constant" else "Spearman correlation not estimable"
    data.frame(model = unname(MODEL_LABELS[m]), spearman = spearman, r2 = r2, rmse = rmse,
               constant_prediction_scored_zero = constant, excluded_reason = reason)
  })
  do.call(rbind, rows)
}

# Applies min-max scaling fitted on training cells
scale_features <- function(X, scaling) {
  X <- sweep(sweep(X, 2, scaling$mins, "-"), 2, scaling$ranges, "/")
  X[, scaling$zero_range] <- 0
  X
}
