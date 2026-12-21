# Projection of new cells into an ATAC LSI space fitted with Signac RunTFIDF
# (method 1) and RunSVD on training cells.

# Collect the training quantities needed to reproduce the TF-IDF, SVD, and
# embedding scaling for new cells.
#   counts_train  : features x training cells raw counts (all features used for TF)
#   reduction     : DimReduc returned by Signac::RunSVD on the training object
#   feature_names : rows of counts_train matching the rows of the LSI loadings
get_lsi_projection_params <- function(counts_train, reduction,
                                      feature_names = rownames(Seurat::Loadings(reduction)),
                                      scale_factor = 10000) {
  # SVD results and the named loadings
  svd_result <- methods::slot(reduction, "misc")
  loadings <- Seurat::Loadings(reduction)
  rownames(loadings) <- feature_names

  # Stop if a loading feature is missing from the training counts
  missing_features <- setdiff(feature_names, rownames(counts_train))
  if (length(missing_features) > 0) {
    stop(sprintf("%d LSI features are missing from the training counts, e.g. %s",
                 length(missing_features), paste(head(missing_features, 3), collapse = ", ")))
  }

  # Signac method-1 IDF: number of training cells / total counts per feature
  feature_totals <- Matrix::rowSums(counts_train[feature_names, , drop = FALSE])
  idf <- ncol(counts_train) / feature_totals
  # Features with no training counts carry zero weight in the training TF-IDF and SVD
  idf[feature_totals == 0] <- 0

  # Return the projection quantities
  list(
    features     = feature_names,
    loadings     = loadings,
    d            = svd_result$d,
    embed_mean   = colMeans(svd_result$u),
    embed_sd     = apply(svd_result$u, 2, stats::sd),
    idf          = idf,
    scale_factor = scale_factor
  )
}

# Project cells (columns of counts) into the training LSI space.
# Returns a cells x components matrix including component 1.
project_lsi <- function(counts, params) {
  # Stop if a loading feature is missing from the counts
  missing_features <- setdiff(params$features, rownames(counts))
  if (length(missing_features) > 0) {
    stop(sprintf("%d LSI features are missing from the counts being projected, e.g. %s",
                 length(missing_features), paste(head(missing_features, 3), collapse = ", ")))
  }

  # Term frequency uses each cell's total counts across all features
  cell_totals <- Matrix::colSums(counts)
  cell_totals[cell_totals == 0] <- 1

  # log1p(IDF * TF * scale_factor) on the LSI features
  feature_counts <- counts[params$features, , drop = FALSE]
  tfidf <- Matrix::Diagonal(x = params$idf) %*% feature_counts %*% Matrix::Diagonal(x = 1 / cell_totals)
  tfidf <- methods::as(tfidf, "CsparseMatrix")
  tfidf@x <- log1p(tfidf@x * params$scale_factor)

  # Left singular vectors: t(TF-IDF) %*% V / d
  cell_vectors <- as.matrix(Matrix::crossprod(tfidf, params$loadings))
  cell_vectors <- sweep(cell_vectors, 2, params$d, "/")

  # Per-component standardization with the training mean and SD
  embeddings <- sweep(sweep(cell_vectors, 2, params$embed_mean, "-"), 2, params$embed_sd, "/")
  rownames(embeddings) <- colnames(counts)
  colnames(embeddings) <- colnames(params$loadings)
  embeddings
}

# Stop if projecting the training cells does not reproduce their fitted LSI embeddings.
check_lsi_projection <- function(counts_train, params, train_embeddings, min_correlation = 0.999) {
  # Project the training cells and line them up with the fitted embeddings
  projected <- project_lsi(counts_train, params)
  fitted <- train_embeddings[rownames(projected), colnames(projected), drop = FALSE]
  # Correlation of projected and fitted values per component
  component_correlation <- vapply(seq_len(ncol(fitted)),
                                  function(i) stats::cor(fitted[, i], projected[, i]),
                                  numeric(1))
  # Stop if any component correlates below the threshold
  if (any(!is.finite(component_correlation)) || min(component_correlation) < min_correlation) {
    stop(sprintf("LSI projection does not reproduce training embeddings (min component correlation %.4f)",
                 min(component_correlation)))
  }
  # Print the check result
  cat(sprintf("[INFO] LSI projection check passed: min component correlation %.6f, max abs difference %.2e\n",
              min(component_correlation), max(abs(projected - fitted))))
  invisible(component_correlation)
}
