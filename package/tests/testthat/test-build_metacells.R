test_that("each cell is averaged over k neighbors from its own set, itself included", {
  scores <- matrix(c(1:10, rep(0, 10)), ncol = 2, dimnames = list(paste0("c", 1:10), NULL))
  A <- knn_smoothing_matrix(scores, k = 3)
  expect_equal(unname(Matrix::colSums(A)), rep(1, 10))          # weights of each cell sum to 1
  expect_equal(unname(Matrix::colSums(A > 0)), rep(3, 10))      # 3 neighbors per cell
  expect_true(all(Matrix::diag(A) > 0))                         # the cell itself is a neighbor
  expect_equal(unname(which(A[, "c1"] > 0)), 1:3)               # nearest cells of c1: c1, c2, c3
})

test_that("metacells have one column per cell of each set", {
  obj <- make_test_object()
  mc <- build_metacells(obj, test_config())
  expect_named(mc, c("train", "validation", "test"))
  for (set in names(mc)) {
    cells <- colnames(obj)[obj$data_split == set]
    expect_equal(mc[[set]]$cells, cells)
    expect_equal(colnames(mc[[set]]$rna), cells)
    expect_equal(dim(mc[[set]]$rna), c(nrow(obj[["RNA"]]), length(cells)))
    expect_equal(dim(mc[[set]]$atac$counts), c(nrow(obj[["ATAC"]]), length(cells)))
    expect_equal(dim(mc[[set]]$atac$smoothing), c(length(cells), length(cells)))
    expect_equal(names(mc[[set]]$atac$lib), cells)
    expect_equal(dim(atac_values(mc[[set]], rownames(obj[["ATAC"]])[1:5])), c(5, length(cells)))
  }
})

test_that("atac_values gives log1p CPM of the smoothed counts", {
  mc <- build_metacells(make_test_object(), test_config())$train
  smoothed <- mc$atac$counts %*% mc$atac$smoothing
  expected <- as.matrix(log1p(t(t(smoothed) / (Matrix::colSums(smoothed) + 1e-8)) * 1e6))
  expect_identical(as.matrix(atac_values(mc, rownames(smoothed))), expected)
  expect_error(atac_values(mc, "chrZ:1-500"), "not in the ATAC counts")
})

test_that("test cells do not change the training or validation metacells", {
  a <- build_metacells(make_test_object(), test_config())
  b <- build_metacells(make_test_object(scramble_test = TRUE), test_config())
  expect_equal(a$train, b$train)
  expect_equal(a$validation, b$validation)
  expect_false(isTRUE(all.equal(a$test$rna, b$test$rna)))
})

test_that("the same object gives the same metacells", {
  obj <- make_test_object()
  expect_equal(build_metacells(obj, test_config()), build_metacells(obj, test_config()))
})

test_that("an object without a data split stops with an error", {
  obj <- make_test_object()
  obj$data_split <- NULL
  expect_error(build_metacells(obj, test_config()), "data_split")
})

test_that("bin metacells: same RNA as peaks, ATAC on the bins", {
  obj <- make_test_object()
  bins <- make_test_bins(obj)
  mc_bins <- build_metacells(obj, test_config(), bins = bins)
  mc_peaks <- build_metacells(obj, test_config())
  for (set in names(mc_bins)) {
    cells <- colnames(obj)[obj$data_split == set]
    expect_equal(mc_bins[[set]]$rna, mc_peaks[[set]]$rna)
    expect_equal(dimnames(mc_bins[[set]]$atac$counts), list(rownames(bins), cells))
    expect_equal(dim(atac_values(mc_bins[[set]], rownames(bins)[1:5])), c(5, length(cells)))
  }
  # Bin values: log1p of the smoothed counts scaled to 1e6 per cell
  a <- mc_bins$train$atac
  smoothed <- a$counts %*% a$smoothing
  expected <- as.matrix(log1p(smoothed %*% Matrix::Diagonal(x = 1e6 / Matrix::colSums(smoothed))))
  dimnames(expected) <- dimnames(smoothed)
  expect_identical(as.matrix(atac_values(mc_bins$train, rownames(bins))), expected)
})

test_that("bin metacells: test cells do not change the training or validation metacells", {
  obj <- make_test_object()
  bins <- make_test_bins(obj)
  scrambled <- bins
  test <- which(obj$data_split == "test")
  scrambled[, test] <- apply(as.matrix(bins[, test]), 2, rev)
  a <- build_metacells(obj, test_config(), bins = bins)
  b <- build_metacells(obj, test_config(), bins = scrambled)
  expect_equal(a$train, b$train)
  expect_equal(a$validation, b$validation)
  expect_false(isTRUE(all.equal(a$test$atac$smoothing, b$test$atac$smoothing)))
})

test_that("bins must have the object's cells in the object's order", {
  obj <- make_test_object()
  bins <- make_test_bins(obj)
  expect_error(build_metacells(obj, test_config(), bins = bins[, rev(colnames(bins))]), "same order")
})
