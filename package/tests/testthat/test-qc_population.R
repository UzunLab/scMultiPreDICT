test_that("QC keeps cells strictly inside the thresholds, skips NULL thresholds and fails missing metrics", {
  m <- data.frame(nFeature_RNA = c(500, 501, 3000, 3200, 1000), nCount_RNA = 1000, percent.mt = c(1, 1, 1, 1, NA),
                  nCount_ATAC = 5000, nucleosome_signal = 0.5, TSS.enrichment = 5)
  expect_equal(qc_keep(m, min_features_rna = 500, max_features_rna = 3200), c(FALSE, TRUE, TRUE, FALSE, TRUE))
  expect_equal(qc_keep(m, max_percent_mt = 15), c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_true(all(qc_keep(m)))
})

# Peaks of the fragment test object: fragments of cells 1, 2, 3 and 5 fall in peak 1, of cell 4 in peak 2
fragment_peaks <- function() GenomicRanges::GRanges("chr1", IRanges::IRanges(c(1, 1001), c(1000, 2000)))

test_that("build_population counts the population's fragments in the peaks", {
  skip_if_not_installed("Rsamtools")
  obj <- make_fragment_object()
  pop <- build_population(obj, fragment_peaks(), cells = c("cell1", "cell2", "cell4"))
  counts <- SeuratObject::GetAssayData(pop, assay = "ATAC", layer = "counts")
  expect_equal(colnames(pop), c("cell1", "cell2", "cell4"))
  expect_equal(unname(counts[1, "cell4"]), 0)
  expect_gt(counts[2, "cell4"], 0)
  expect_gt(counts[1, "cell1"], counts[1, "cell2"])           # cell1 has two fragments there, cell2 one
  expect_equal(unname(pop$nCount_ATAC), unname(Matrix::colSums(counts)))
  expect_false("data_split" %in% colnames(pop[[]]))
})

test_that("build_population keeps genes detected in enough cells, overall or of one group", {
  skip_if_not_installed("Rsamtools")
  # Gene1 only in cell1, Gene2 only in cell5, Gene3 and Gene4 in every cell (SeuratObject needs at least two genes)
  rna <- rbind(c(1, 0, 0, 0, 0), c(0, 0, 0, 0, 1), c(1, 1, 1, 1, 1), c(1, 1, 1, 1, 1))
  obj <- make_fragment_object(rna)
  genes <- function(...) rownames(build_population(obj, fragment_peaks(), min_gene_fraction = 0.5, ...)[["RNA"]])
  expect_equal(genes(), c("Gene3", "Gene4"))
  # Groups A (cells 1-2) and B (cells 3-4); cell5 in no group: Gene1 reaches 0.5 in A, Gene2 in no group
  expect_equal(genes(gene_groups = c("A", "A", "B", "B", NA)), c("Gene1", "Gene3", "Gene4"))
  expect_equal(genes(keep_genes = "Gene2"), c("Gene2", "Gene3", "Gene4"))
})

test_that("build_population and call_peaks check their inputs", {
  skip_if_not_installed("Rsamtools")
  obj <- make_fragment_object()
  expect_error(build_population(obj, fragment_peaks(), cells = "cell9"), "not in `object`")
  expect_error(build_population(obj, fragment_peaks(), gene_groups = "A"), "one label per cell")
  expect_error(call_peaks(obj, groups = "A"), "one label per cell")
  expect_error(build_population(make_test_object(), fragment_peaks()), "fragment")
  expect_error(call_peaks(make_test_object()), "fragment")
})
