test_that("all six models are fitted and predict every cell", {
  data <- make_gene_data()
  fit <- fit_models(data, test_config())
  expect_named(fit$models, c("ols", "ridge", "lasso", "elastic_net", "random_forest", "xgboost"))
  p <- predict_models(fit, data$test$X)
  expect_true(all(lengths(p) == nrow(data$test$X)))
  expect_false(anyNA(unlist(p)))
})

test_that("scaling uses the training cells only", {
  data <- make_gene_data()
  fit <- fit_models(data, test_config())
  expect_equal(unname(fit$scaling$mins), unname(apply(data$train$X, 2, min)))
  # Changing test cells does not change the fit
  data2 <- data
  data2$test$X[] <- 100
  fit2 <- fit_models(data2, test_config())
  expect_equal(predict_models(fit, data$validation$X), predict_models(fit2, data$validation$X))
})

test_that("zero-range predictors are set to 0", {
  data <- make_gene_data()
  data$train$X[, 3] <- 1
  fit <- fit_models(data, test_config())
  expect_equal(unname(fit$scaling$zero_range), 3L)
  expect_true(all(scale_features(data$test$X, fit$scaling)[, 3] == 0))
})

test_that("fits are reproducible", {
  data <- make_gene_data()
  expect_equal(predict_models(fit_models(data, test_config()), data$test$X),
               predict_models(fit_models(data, test_config()), data$test$X))
})

test_that("models$use selects models and unknown names stop", {
  data <- make_gene_data()
  cfg <- test_config()
  cfg$models$use <- c("ols", "random_forest")
  expect_named(fit_models(data, cfg)$models, c("ols", "random_forest"))
  cfg$models$use <- "svm"
  expect_error(fit_models(data, cfg), "unknown model")
})

test_that("predict_models checks the predictor columns", {
  data <- make_gene_data()
  fit <- fit_models(data, test_config())
  expect_error(predict_models(fit, data$test$X[, 5:1]), "differ")
})

test_that("a model that cannot predict gets NA and the others are kept", {
  data <- make_gene_data()
  fit <- fit_models(data, test_config())
  fit$models$ols <- structure(list(), class = "not_a_model")
  p <- predict_models(fit, data$test$X)
  expect_true(all(is.na(p$ols)))
  expect_false(anyNA(unlist(p[names(p) != "ols"])))
  expect_equal(evaluate(data$test$y, p)$excluded_reason[1], "No prediction (model not fitted or not estimable)")
})

test_that("evaluate scores constant predictions 0 and gives reasons", {
  y <- c(1, 2, 3, 4)
  e <- evaluate(y, list(ols = c(1, 2, 3, 5), ridge = rep(2, 4), lasso = rep(NA_real_, 4)))
  expect_equal(e$model, c("OLS", "Ridge", "Lasso"))
  expect_equal(e$spearman, c(1, 0, NA))
  expect_equal(e$constant_prediction_scored_zero, c(FALSE, TRUE, FALSE))
  expect_equal(e$excluded_reason, c(NA, NA, "No prediction (model not fitted or not estimable)"))
  expect_equal(e$rmse[1], sqrt(1 / 4))
  expect_equal(e$r2[1], 1 - 1 / 5)
  # Constant observation: not scored
  e <- evaluate(rep(1, 4), list(ols = c(1, 2, 3, 4)))
  expect_true(is.na(e$spearman))
  expect_equal(e$excluded_reason, "Observed expression constant")
})
