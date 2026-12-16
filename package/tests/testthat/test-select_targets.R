test_that("peaks are counted only within the window around the TSS", {
  obj <- make_test_object()
  atac <- obj[["ATAC"]]
  genes <- paste0("Gene", 1:10)
  n25 <- count_peaks_near_tss(atac, genes, rownames(atac), window_kb = 25)
  n50 <- count_peaks_near_tss(atac, genes, rownames(atac), window_kb = 50)
  expect_equal(unname(n25[c("Gene1", "Gene3")]), c(1L, 1L))   # peak at the TSS
  expect_equal(unname(n25[c("Gene2", "Gene4")]), c(0L, 0L))   # peak 40 kb away
  expect_equal(unname(n50[c("Gene2", "Gene4")]), c(1L, 1L))   # inside a 50-kb window
  expect_true(is.na(n25[["Gene10"]]))                          # no annotation
})

test_that("targets are the most variable genes that pass the peak rule", {
  res <- select_targets(make_test_object(), test_config())
  d <- res$details
  expect_equal(length(res$targets), 10)
  expect_true(all(d$passes_peak_rule[d$selected]))
  # Selected in order of variability: the first 10 passing genes
  expect_equal(res$targets, utils::head(d$gene[d$passes_peak_rule], 10))
  # Only odd, annotated genes can pass at 25 kb
  idx <- as.integer(sub("Gene", "", res$targets))
  expect_true(all(idx %% 2 == 1 & idx %% 10 != 0))
})

test_that("test cells do not influence the choice of targets", {
  a <- select_targets(make_test_object(), test_config())
  b <- select_targets(make_test_object(scramble_test = TRUE), test_config())
  expect_identical(a$targets, b$targets)
})

test_that("an object without a data split stops with an error", {
  obj <- make_test_object()
  obj$data_split <- NULL
  expect_error(select_targets(obj, test_config()), "data_split")
})

test_that("whole-tissue targets are the sorted union of the cell types' targets", {
  expect_equal(union_targets(list(c("B", "A"), c("C", "A"))), c("A", "B", "C"))
})