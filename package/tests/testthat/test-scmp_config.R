test_that("defaults are the manuscript settings", {
  cfg <- scmp_config()
  expect_equal(cfg$metacells$k, 20)
  expect_equal(cfg$features$gene_window_kb, 250)
  expect_equal(cfg$models$rf_trees, 100)
  expect_equal(cfg$split$train + cfg$split$validation + cfg$split$test, 1)
})

test_that("a user file changes only the settings it gives", {
  f <- tempfile(fileext = ".yaml")
  writeLines(c("metacells:", "  k: 10"), f)
  cfg <- scmp_config(f)
  expect_equal(cfg$metacells$k, 10)
  expect_equal(cfg$metacells$pca_dims, 30)
})

test_that("impossible or misspelled settings stop with a message", {
  f <- tempfile(fileext = ".yaml")
  writeLines(c("split:", "  train: 0.8"), f)
  expect_error(scmp_config(f), "must sum to 1")
  writeLines(c("metacell:", "  k: 10"), f)
  expect_error(scmp_config(f), "Unknown section")
  writeLines(c("metacells:", "  k: 2.5"), f)
  expect_error(scmp_config(f), "positive whole number")
  expect_error(scmp_config("no_such_file.yaml"), "not found")
})