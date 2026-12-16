# Small multiome object for tests. Gene i sits on chr1 at i * 100 kb (+ strand).
# Odd genes have a peak at their TSS, even genes only a peak 40 kb downstream
# (outside a 25-kb window); every 10th gene has no annotation.
make_test_object <- function(n_genes = 200, n_cells = 300, seed = 1, scramble_test = FALSE) {
  set.seed(seed)
  genes <- paste0("Gene", seq_len(n_genes))
  cells <- paste0("cell", seq_len(n_cells))
  rna <- matrix(stats::rpois(n_genes * n_cells, rep(stats::runif(n_genes, 0.2, 5), n_cells)),
                n_genes, n_cells, dimnames = list(genes, cells))

  tss <- seq_len(n_genes) * 1e5
  peak_start <- ifelse(seq_len(n_genes) %% 2 == 1, tss - 250, tss + 40000)
  peaks <- paste0("chr1-", peak_start, "-", peak_start + 500)
  atac <- matrix(stats::rpois(n_genes * n_cells, 2), n_genes, n_cells, dimnames = list(peaks, cells))

  split <- split_cells(cells)$data_split
  # Shuffle each test cell's RNA counts across genes (to check that test cells are not used)
  if (scramble_test) {
    test <- which(split == "test")
    rna[, test] <- apply(rna[, test], 2, sample)
  }

  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(rna, sparse = TRUE), assay = "RNA")
  obj[["ATAC"]] <- Signac::CreateChromatinAssay(Matrix::Matrix(atac, sparse = TRUE), sep = c("-", "-"))
  annotated <- seq_len(n_genes) %% 10 != 0
  Signac::Annotation(obj[["ATAC"]]) <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(tss[annotated], width = 5000), strand = "+", gene_name = genes[annotated],
    gene_id = genes[annotated], tx_id = genes[annotated], gene_biotype = "protein_coding", type = "exon")
  obj$data_split <- split
  obj
}

# Bin counts for the test object: its peak counts, renamed chr:start-end as count_bins() names bins
make_test_bins <- function(obj) {
  counts <- SeuratObject::GetAssayData(obj, assay = "ATAC", layer = "counts")
  rownames(counts) <- sub("-", ":", rownames(counts))
  counts
}

# Object with a fragment file on chr1 (2,000 bp: bins 1-500, 501-1000, 1001-1500, 1501-2000).
# Training cells have fragments in bin 1, the validation cell only in bin 3, the test cell in bin 1
make_fragment_object <- function(rna = NULL) {
  cells <- paste0("cell", 1:5)
  # Sorted by position, as tabix requires
  frags <- data.frame(chr = "chr1",
                      start = c(100, 120, 140, 160, 180, 1100),
                      end = c(200, 220, 240, 260, 280, 1200),
                      cell = c("cell1", "cell1", "cell2", "cell3", "cell5", "cell4"),
                      count = 1)
  tsv <- tempfile(fileext = ".tsv")
  utils::write.table(frags, tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  path <- Rsamtools::bgzip(tsv, dest = paste0(tsv, ".gz"))
  Rsamtools::indexTabix(path, format = "bed")
  fragments <- Signac::CreateFragmentObject(path, cells = stats::setNames(cells, cells), validate.fragments = FALSE)
  # RNA counts: given (genes x 5 cells) or 3 genes all 1
  if (is.null(rna)) rna <- matrix(1, 3, 5)
  rna <- Matrix::Matrix(rna, sparse = TRUE, dimnames = list(paste0("Gene", seq_len(nrow(rna))), cells))
  atac <- Matrix::Matrix(matrix(1, 2, 5, dimnames = list(c("chr1-1-1000", "chr1-1001-2000"), cells)), sparse = TRUE)
  obj <- SeuratObject::CreateSeuratObject(rna, assay = "RNA")
  obj[["ATAC"]] <- Signac::CreateChromatinAssay(atac, sep = c("-", "-"), fragments = fragments)
  obj$data_split <- c("train", "train", "train", "validation", "test")
  obj
}

# Settings small enough for the test object
test_config <- function() {
  cfg <- scmp_config()
  cfg$targets$n_variable_genes <- 50
  cfg$targets$n_hvg <- 10
  cfg$metacells$n_variable_features <- 100
  cfg$metacells$pca_dims <- 10
  cfg$metacells$lsi_dims <- 10
  cfg$metacells$k <- 5
  cfg$features$n_variable_genes <- 50
  cfg$features$n_hvg_predictors <- 20
  cfg$models$rf_trees <- 20
  cfg$models$xgb_max_rounds <- 20
  cfg
}

# Empty temporary folder
new_tempdir <- function() {
  d <- tempfile()
  dir.create(d)
  d
}

# Predictors and response of one gene, in the form gene_features() returns: y depends on the first two columns
make_gene_data <- function(n = c(train = 60, validation = 20, test = 20), p = 5, seed = 1) {
  set.seed(seed)
  lapply(n, function(k) {
    X <- matrix(stats::runif(k * p), k, p, dimnames = list(NULL, c("chr1-1-500", "chr1:501-1000", paste0("Gene", 3:p))))
    list(X = X, y = 2 * X[, 1] - X[, 2] + stats::rnorm(k, sd = 0.1), cells = paste0("cell", seq_len(k)))
  })
}