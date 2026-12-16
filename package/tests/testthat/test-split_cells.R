test_that("a new split has the configured sizes and no overlap", {
  sp <- split_cells(paste0("cell", 1:1000))
  expect_equal(as.vector(table(sp$data_split)[c("train", "validation", "test")]), c(700, 200, 100))
  expect_equal(sp$cell_barcode, paste0("cell", 1:1000))
  expect_false(anyNA(sp$data_split))
})

test_that("the test set takes the remainder when sizes are not whole numbers", {
  sp <- split_cells(paste0("cell", 1:15))
  # floor(0.7 * 15) = 10, floor(0.2 * 15) = 3, test = 2
  expect_equal(as.vector(table(sp$data_split)[c("train", "validation", "test")]), c(10, 3, 2))
})

test_that("the same seed gives the same split and another seed a different one", {
  cells <- paste0("cell", 1:500)
  expect_identical(split_cells(cells), split_cells(cells))
  cfg <- scmp_config()
  cfg$split$seed <- 1
  expect_false(identical(split_cells(cells)$data_split, split_cells(cells, config = cfg)$data_split))
})

test_that("a cell type copies the labels of its whole tissue", {
  tissue <- split_cells(paste0("cell", 1:1000))
  ct_cells <- paste0("cell", c(900, 5, 432, 77))
  ct <- split_cells(ct_cells, inherit_from = tissue)
  expect_equal(ct$data_split, tissue$data_split[match(ct_cells, tissue$cell_barcode)])
})

test_that("bad input stops with an error", {
  tissue <- split_cells(paste0("cell", 1:10))
  expect_error(split_cells(character(0)), "empty")
  expect_error(split_cells(c("a", "a", "b")), "duplicated")
  expect_error(split_cells(c("cell1", "other"), inherit_from = tissue), "1 cells are not in")
})