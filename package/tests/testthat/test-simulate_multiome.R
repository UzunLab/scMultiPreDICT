test_that("simulate_multiome returns paired RNA and ATAC with an annotation and a split", {
  obj <- simulate_multiome(n_genes = 30, n_cells = 100)
  expect_equal(dim(obj[["RNA"]]), c(30L, 100L))
  expect_equal(dim(obj[["ATAC"]]), c(60L, 100L))
  expect_setequal(Signac::Annotation(obj[["ATAC"]])$gene_name, rownames(obj[["RNA"]]))
  expect_equal(as.vector(table(obj$data_split)[c("train", "validation", "test")]), c(70L, 20L, 10L))
})

test_that("each gene's RNA follows its TSS peak", {
  obj <- simulate_multiome(n_genes = 30, n_cells = 300)
  rna <- as.matrix(SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts"))
  atac <- as.matrix(SeuratObject::GetAssayData(obj, assay = "ATAC", layer = "counts"))
  tss <- seq_len(30) * 1e5
  # Correlation of each gene with its TSS peak and with its downstream peak
  r_tss <- sapply(1:30, function(i) stats::cor(rna[i, ], atac[paste0("chr1-", tss[i] - 250, "-", tss[i] + 250), ],
                                               method = "spearman"))
  r_far <- sapply(1:30, function(i) stats::cor(rna[i, ], atac[paste0("chr1-", tss[i] + 40000, "-", tss[i] + 40500), ],
                                               method = "spearman"))
  expect_gt(stats::median(r_tss), 0.2)
  expect_lt(abs(stats::median(r_far)), 0.1)
})

test_that("simulate_multiome runs through target selection and the pipeline", {
  obj <- simulate_multiome()
  cfg <- test_config()
  targets <- select_targets(obj, cfg)$targets
  expect_length(targets, cfg$targets$n_hvg)
  res <- run_scmultipredict(obj, targets[1:2], feature_sets = "rna_atac", config = cfg)
  expect_null(res$failed)
  expect_equal(nrow(res$metrics), 2 * 6 * 3)
})
