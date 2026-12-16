#' Build metacells by k-nearest-neighbor smoothing
#'
#' Fits an RNA PCA and an ATAC LSI on the training cells, projects the
#' validation and test cells into them, and smooths each cell over its `k`
#' nearest neighbors within its own set: RNA over RNA neighbors and ATAC over
#' ATAC neighbors. ATAC is either the peaks of the `ATAC` assay or genome-wide
#' bins from [count_bins()].
#'
#' @param object Seurat object with `RNA` and `ATAC` assays and a `data_split`
#'   column (see [split_cells()]).
#' @param config Settings from [scmp_config()]; uses its `metacells` section.
#' @param bins Optional bin count matrix from [count_bins()] (bins x cells, in
#'   the cell order of `object`). If given, ATAC metacells use bins instead of peaks.
#'
#' @return A list with elements `train`, `validation` and `test`, each a list
#'   with `cells`, `rna` (genes x cells, log1p CPM) and `atac`: the set's raw
#'   ATAC counts (`counts`), its smoothing matrix (`smoothing`) and smoothed
#'   library sizes (`lib`). Smoothed ATAC values are computed for chosen
#'   features with [atac_values()].
#' @export
build_metacells <- function(object, config = scmp_config(), bins = NULL) {
  s <- config$metacells
  if (!"data_split" %in% colnames(object[[]])) stop("`object` has no `data_split` column; see split_cells()")
  sets <- c("train", "validation", "test")
  empty <- sets[!sets %in% object$data_split]
  if (length(empty) > 0) stop("no cells in: ", paste(empty, collapse = ", "))
  if (!is.null(bins) && !identical(colnames(bins), colnames(object))) {
    stop("columns of `bins` must be the cells of `object`, in the same order; see count_bins()")
  }

  # Same random state as the manuscript run: seed set before subsetting to the training cells
  # (subsetting a Seurat object draws random numbers, and the PCA's random start follows it)
  set.seed(s$seed)
  is_train <- object$data_split == "train"
  train <- object[, is_train]
  rna_fit <- fit_rna_pca(train, s$n_variable_features, s$pca_dims)

  # ATAC LSI: peaks of the ATAC assay, or the variable bins of the training cells
  if (is.null(bins)) {
    atac_all <- SeuratObject::GetAssayData(object, assay = "ATAC", layer = "counts")
    lsi_features <- rownames(atac_all)
    atac_fit <- fit_atac_lsi(train, s$lsi_dims)
  } else {
    atac_all <- bins
    lsi_features <- variable_bins(bins[, is_train, drop = FALSE], s$bin_quantile_cutoff)
    atac_fit <- fit_bin_lsi(bins[lsi_features, is_train, drop = FALSE], s$lsi_dims)
  }
  atac_z <- z_fit(atac_fit$scores)

  out <- list()
  for (set in sets) {
    cells <- colnames(object)[object$data_split == set]
    part <- object[, cells]
    rna_counts <- SeuratObject::GetAssayData(part, assay = "RNA", layer = "counts")
    atac_counts <- atac_all[, cells, drop = FALSE]
    if (set == "train") {
      rna_scores <- rna_fit$scores
      atac_scores <- atac_fit$scores
    } else {
      rna_scores <- project_rna_pca(part, rna_fit)
      atac_scores <- project_lsi(atac_counts[lsi_features, , drop = FALSE], atac_fit$params)[, -1, drop = FALSE]
    }
    rownames(rna_scores) <- rownames(atac_scores) <- cells
    # Neighbors within this set only: RNA from PCA scores, ATAC from z-scored LSI scores
    A_rna <- knn_smoothing_matrix(rna_scores, s$k)
    A_atac <- knn_smoothing_matrix(z_apply(atac_scores, atac_z), s$k)
    atac_type <- if (is.null(bins)) "peaks" else "bins"
    out[[set]] <- list(cells = cells, rna = smooth_log_cpm(rna_counts, A_rna),
                       atac = list(type = atac_type, counts = atac_counts,
                                   smoothing = A_atac, lib = smoothed_library(atac_counts, A_atac, atac_type)))
  }
  out
}

#' Smoothed ATAC values of chosen peaks or bins
#'
#' @param metacells One set from [build_metacells()], for example `mc$train`.
#' @param features Peak or bin names (rows of `metacells$atac$counts`).
#'
#' @return Features x cells, log1p counts per million of the smoothed counts
#'   (library size over all peaks or bins).
#' @export
atac_values <- function(metacells, features) {
  a <- metacells$atac
  missing <- setdiff(features, rownames(a$counts))
  if (length(missing) > 0) stop(length(missing), " features are not in the ATAC counts, e.g. ", missing[1])
  smoothed <- a$counts[features, , drop = FALSE] %*% a$smoothing
  # Counts per million, computed as in the manuscript run for peaks and for bins
  if (a$type == "peaks") return(log1p(t(t(smoothed) / (a$lib + 1e-8)) * 1e6))
  out <- log1p(smoothed %*% Matrix::Diagonal(x = 1e6 / a$lib))
  dimnames(out) <- dimnames(smoothed)
  out
}
