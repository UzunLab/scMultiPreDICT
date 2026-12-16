test_that("run_scmultipredict returns metrics for every gene, feature set, model and split", {
  obj <- make_test_object()
  cfg <- test_config()
  targets <- paste0("Gene", c(1, 3, 5))
  res <- run_scmultipredict(obj, targets, config = cfg, keep_predictions = TRUE)
  m <- res$metrics
  expect_setequal(unique(m$feature_set), c("RNA-only", "ATAC-only", "RNA + ATAC"))
  expect_equal(nrow(m), 3 * 3 * 6 * 3)
  expect_true(all(is.na(m$atac_representation[m$feature_set == "RNA-only"])))
  expect_true(all(m$atac_representation[m$feature_set != "RNA-only"] == "Peaks"))
  expect_equal(unique(m$n_test), sum(obj$data_split == "test"))
  expect_equal(nrow(res$predictions), 3 * 3 * ncol(obj))
  expect_null(res$failed)

  dir <- new_tempdir()
  write_results(res, dir)
  expect_true(all(file.exists(file.path(dir, c("metrics.csv", "predictions.csv.gz", "config.yaml",
                                                "rna_predictors_rna.txt", "atac_features_atac.csv")))))
  expect_equal(nrow(utils::read.csv(file.path(dir, "metrics.csv"))), nrow(m))
})

test_that("bins are labeled as bins", {
  obj <- make_test_object()
  res <- run_scmultipredict(obj, "Gene1", feature_sets = "atac", bins = make_test_bins(obj), config = test_config())
  expect_true(all(res$metrics$atac_representation == "Bins"))
})

test_that("genes run in separate calls with saved metacells match one call", {
  obj <- make_test_object()
  cfg <- test_config()
  targets <- paste0("Gene", c(1, 3))
  whole <- run_scmultipredict(obj, targets, config = cfg)$metrics
  mc <- build_metacells(obj, cfg)
  parts <- do.call(rbind, lapply(targets, function(g) run_scmultipredict(obj, g, config = cfg, metacells = mc)$metrics))
  key <- c("target_gene", "feature_set", "model", "split")
  expect_equal(parts[do.call(order, parts[key]), ], whole[do.call(order, whole[key]), ], ignore_attr = TRUE)

  bins <- make_test_bins(obj)
  res <- run_scmultipredict(obj, "Gene1", feature_sets = "atac", config = cfg, metacells = build_metacells(obj, cfg, bins))
  expect_true(all(res$metrics$atac_representation == "Bins"))
  first_train <- which(obj$data_split == "train")[1]
  expect_error(run_scmultipredict(obj[, -first_train], "Gene1", config = cfg, metacells = mc), "training cells differ")
})

test_that("export_for_python writes the Python model input", {
  obj <- make_test_object()
  cfg <- test_config()
  mc <- build_metacells(obj, cfg)
  plan <- prepare_features(obj, mc, "Gene1", "rna_atac", cfg)
  dir <- new_tempdir()
  export_for_python(plan, mc, dir)
  files <- file.path(dir, "Gene1", c("train.csv", "val.csv", "test.csv", "feature_metadata.csv"))
  expect_true(all(file.exists(files)))
  train <- utils::read.csv(files[1], check.names = FALSE)
  expect_equal(colnames(train)[1:2], c("cell_id", "y"))
  expect_equal(nrow(train), sum(obj$data_split == "train"))
  meta <- utils::read.csv(files[4])
  expect_equal(meta$Feature, colnames(train)[-(1:2)])
  expect_equal(sum(meta$Feature_Type == "peak"), length(plan$atac_features$Gene1))
  expect_false(anyNA(meta$Start[meta$Feature_Type == "peak"]))
})
