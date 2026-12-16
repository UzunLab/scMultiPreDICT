test_that("bins tile the standard chromosomes, the last bin ending at the chromosome end", {
  genome <- GenomeInfoDb::Seqinfo(c("chr1", "chr2", "chrUn_KI270302v1"), c(1200, 500, 100), genome = "hg38")
  bins <- genome_bins(genome, 500)
  expect_equal(names(bins), c("chr1:1-500", "chr1:501-1000", "chr1:1001-1200", "chr2:1-500"))
  expect_equal(GenomicRanges::width(bins), c(500, 500, 200, 500))
})

test_that("fragments are counted per bin and bins empty in the training cells are dropped", {
  skip_if_not_installed("Rsamtools")
  obj <- make_fragment_object()
  genome <- GenomeInfoDb::Seqinfo("chr1", 2000, genome = "hg38")
  counts <- count_bins(obj, genome)
  # Bin 3 has fragments only in the validation cell; bins 2 and 4 have none
  expect_equal(rownames(counts), "chr1:1-500")
  expect_equal(colnames(counts), colnames(obj))
  expect_true(all(counts[1, c("cell1", "cell2", "cell3", "cell5")] > 0))
  expect_equal(unname(counts[1, "cell4"]), 0)
  expect_gt(counts[1, "cell1"], counts[1, "cell2"])           # cell1 has two fragments there, cell2 one
})

test_that("counting bins needs a data split and an attached fragment file", {
  skip_if_not_installed("Rsamtools")
  obj <- make_fragment_object()
  genome <- GenomeInfoDb::Seqinfo("chr1", 2000, genome = "hg38")
  no_split <- obj
  no_split$data_split <- NULL
  expect_error(count_bins(no_split, genome), "data_split")
  no_frag <- make_test_object()
  expect_error(count_bins(no_frag, genome), "fragment")
})
