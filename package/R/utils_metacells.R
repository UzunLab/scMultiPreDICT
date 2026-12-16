# RNA PCA on the training cells: z-scored log-normalized expression of the variable genes
fit_rna_pca <- function(train, n_features, dims) {
  SeuratObject::DefaultAssay(train) <- "RNA"
  train <- Seurat::NormalizeData(train, verbose = FALSE)
  train <- Seurat::FindVariableFeatures(train, nfeatures = n_features, verbose = FALSE)
  features <- SeuratObject::VariableFeatures(train)
  X <- SeuratObject::GetAssayData(train, assay = "RNA", layer = "data")[features, , drop = FALSE]
  mu <- Matrix::rowMeans(X)
  X2 <- X
  X2@x <- X2@x^2
  sd <- sqrt(pmax(1e-8, Matrix::rowMeans(X2) - mu^2))
  pr <- irlba::prcomp_irlba(t((X - mu) / sd), n = dims, center = FALSE, scale. = FALSE)
  rownames(pr$rotation) <- features
  list(features = features, mu = mu, sd = sd, rotation = pr$rotation, scores = pr$x)
}

# Validation or test cells in the training PCA space: centered with the training means, not scaled
# (as the manuscript pipeline), then multiplied by the training loadings
project_rna_pca <- function(object, fit) {
  object <- Seurat::NormalizeData(object, assay = "RNA", verbose = FALSE)
  X <- SeuratObject::GetAssayData(object, assay = "RNA", layer = "data")[fit$features, , drop = FALSE]
  as.matrix(t(X - fit$mu) %*% fit$rotation)
}

# ATAC LSI on the training cells (Signac TF-IDF and SVD); component 1 dropped
fit_atac_lsi <- function(train, dims, min_cutoff = "q05") {
  SeuratObject::DefaultAssay(train) <- "ATAC"
  counts <- SeuratObject::GetAssayData(train, assay = "ATAC", layer = "counts")
  # No more components than cells or features allow
  dims <- min(dims, max(2, ncol(counts) - 1), max(2, nrow(counts) - 1))
  train <- Signac::FindTopFeatures(train, min.cutoff = min_cutoff, verbose = FALSE)
  train <- Signac::RunTFIDF(train, verbose = FALSE)
  train <- Signac::RunSVD(train, n = dims, verbose = FALSE)
  params <- lsi_projection_params(counts, train[["lsi"]])
  scores <- SeuratObject::Embeddings(train, "lsi")
  # Projecting the training cells must give back their fitted coordinates
  check <- vapply(seq_len(ncol(scores)), function(i) stats::cor(scores[, i], project_lsi(counts, params)[, i]), 0)
  if (min(check) < 0.999) stop("LSI projection does not reproduce the training embeddings")
  list(params = params, scores = scores[, -1, drop = FALSE])
}

# Training quantities needed to project new cells into the LSI space (as shared/R/atac_lsi_utils.R)
lsi_projection_params <- function(counts, reduction, scale_factor = 10000) {
  loadings <- SeuratObject::Loadings(reduction)
  svd <- methods::slot(reduction, "misc")
  totals <- Matrix::rowSums(counts[rownames(loadings), , drop = FALSE])
  idf <- ncol(counts) / totals
  idf[totals == 0] <- 0
  list(features = rownames(loadings), loadings = loadings, d = svd$d, embed_mean = colMeans(svd$u),
       embed_sd = apply(svd$u, 2, stats::sd), idf = idf, scale_factor = scale_factor)
}

# Cells (columns of counts) in the training LSI space, component 1 included
project_lsi <- function(counts, params) {
  cell_totals <- Matrix::colSums(counts)
  cell_totals[cell_totals == 0] <- 1
  tfidf <- Matrix::Diagonal(x = params$idf) %*% counts[params$features, , drop = FALSE] %*%
    Matrix::Diagonal(x = 1 / cell_totals)
  tfidf <- methods::as(tfidf, "CsparseMatrix")
  tfidf@x <- log1p(tfidf@x * params$scale_factor)
  v <- sweep(as.matrix(Matrix::crossprod(tfidf, params$loadings)), 2, params$d, "/")
  emb <- sweep(sweep(v, 2, params$embed_mean, "-"), 2, params$embed_sd, "/")
  dimnames(emb) <- list(colnames(counts), colnames(params$loadings))
  emb
}

# Column means and SDs of the training scores, used to z-score every set
z_fit <- function(M) {
  sd <- apply(M, 2, stats::sd)
  sd[!is.finite(sd) | sd < 1e-8] <- 1
  list(mu = colMeans(M), sd = sd)
}
z_apply <- function(M, z) sweep(sweep(M, 2, z$mu, "-"), 2, z$sd, "/")

# Averaging matrix: column j holds weight 1/k on cell j's k nearest neighbors (the cell included)
knn_smoothing_matrix <- function(scores, k) {
  n <- nrow(scores)
  k_use <- max(1, min(k - 1, n - 1))
  nn <- RANN::nn2(scores, scores, k = k_use + 1, searchtype = "standard")
  Matrix::sparseMatrix(i = as.vector(t(nn$nn.idx)), j = rep(seq_len(n), each = k_use + 1), x = 1 / (k_use + 1),
                       dims = c(n, n), dimnames = list(rownames(scores), rownames(scores)))
}

# Smoothed counts as log1p counts per million
smooth_log_cpm <- function(counts, A) {
  smoothed <- counts[, colnames(A), drop = FALSE] %*% A
  lib <- Matrix::colSums(smoothed)
  log1p(t(t(smoothed) / (lib + 1e-8)) * 1e6)
}

# Smoothed library size of each cell: column sums of counts %*% A, summed as in the manuscript run
# (peaks: one product of all peaks; bins: 100,000-bin chunks added up, 0 replaced by 1)
smoothed_library <- function(counts, A, type = c("peaks", "bins")) {
  type <- match.arg(type)
  counts <- counts[, colnames(A), drop = FALSE]
  if (type == "peaks") {
    lib <- Matrix::colSums(counts %*% A)
  } else {
    lib <- numeric(ncol(A))
    for (start in seq.int(1L, nrow(counts), by = 100000L)) {
      rows <- start:min(start + 99999L, nrow(counts))
      lib <- lib + Matrix::colSums(counts[rows, , drop = FALSE] %*% A)
    }
    lib[lib == 0] <- 1
  }
  stats::setNames(as.vector(lib), colnames(A))
}

# Seurat object with one ChromatinAssay (ATAC) built from a bin count matrix with chr:start-end row names
bin_object <- function(counts) {
  assay <- Signac::CreateChromatinAssay(counts, sep = c(":", "-"), min.cells = 0, min.features = 0)
  obj <- Seurat::CreateSeuratObject(assay, assay = "ATAC")
  if (nrow(obj[["ATAC"]]) != nrow(counts)) stop("the bin assay lost bins")
  obj
}

# Signac renames bins (chr-start-end); map its names back to the count matrix's names, row by row
to_bin_names <- function(x, obj, counts) rownames(counts)[match(x, rownames(obj[["ATAC"]]))]

# Bins for the bin LSI: Signac FindTopFeatures on the training counts (all bins if the cutoff keeps none), in its order
variable_bins <- function(train_counts, cutoff) {
  obj <- Signac::FindTopFeatures(bin_object(train_counts), min.cutoff = cutoff, verbose = FALSE)
  bins <- SeuratObject::VariableFeatures(obj)
  if (length(bins) == 0) {
    obj <- Signac::FindTopFeatures(obj, min.cutoff = "q0", verbose = FALSE)
    bins <- SeuratObject::VariableFeatures(obj)
  }
  bins <- to_bin_names(bins, obj, train_counts)
  if (anyNA(bins)) stop("variable bin names do not match the bin count matrix")
  bins
}

# Bin LSI on the training cells' counts of the variable bins (all of them used); projection uses the matrix's bin names
fit_bin_lsi <- function(train_counts, dims) {
  obj <- bin_object(train_counts)
  fit <- fit_atac_lsi(obj, dims, min_cutoff = "q0")
  names_used <- to_bin_names(fit$params$features, obj, train_counts)
  if (anyNA(names_used)) stop("LSI bin names do not match the bin count matrix")
  fit$params$features <- names_used
  rownames(fit$params$loadings) <- names_used
  names(fit$params$idf) <- names_used
  fit
}