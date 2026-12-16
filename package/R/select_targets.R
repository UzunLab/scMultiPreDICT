#' Select target genes of a cell population
#'
#' Finds the highly variable genes of the training cells and keeps, in order
#' of variability, the first `n_hvg` that have at least `min_peaks` variable
#' ATAC peaks within `peak_window_kb` of their TSS.
#'
#' @param object Seurat object with an `RNA` assay, an `ATAC` chromatin assay
#'   with a gene annotation, and a `data_split` column (see [split_cells()]).
#' @param config Settings from [scmp_config()]; uses its `targets` section.
#'
#' @return A list with `targets` (character vector, most variable first) and
#'   `details` (one row per candidate gene: rank, number of variable peaks,
#'   whether it passed the peak rule and whether it was selected).
#' @export
select_targets <- function(object, config = scmp_config()) {
  s <- config$targets
  if (!"data_split" %in% colnames(object[[]])) stop("`object` has no `data_split` column; see split_cells()")

  # Training cells only, so test cells do not influence the choice of targets
  train <- object[, object$data_split == "train"]

  # Candidate genes: highly variable genes, most variable first
  SeuratObject::DefaultAssay(train) <- "RNA"
  train <- Seurat::NormalizeData(train, verbose = FALSE)
  train <- Seurat::FindVariableFeatures(train, nfeatures = s$n_variable_genes, verbose = FALSE)
  candidates <- SeuratObject::VariableFeatures(train)

  # Variable ATAC peaks; all peaks if none pass the cutoff
  SeuratObject::DefaultAssay(train) <- "ATAC"
  train <- Signac::FindTopFeatures(train, assay = "ATAC", min.cutoff = s$peak_quantile_cutoff, verbose = FALSE)
  variable_peaks <- SeuratObject::VariableFeatures(train)
  if (length(variable_peaks) == 0) {
    train <- Signac::FindTopFeatures(train, assay = "ATAC", min.cutoff = "q0", verbose = FALSE)
    variable_peaks <- SeuratObject::VariableFeatures(train)
  }

  n_peaks <- count_peaks_near_tss(train[["ATAC"]], candidates, variable_peaks, s$peak_window_kb)
  passes <- !is.na(n_peaks) & n_peaks >= s$min_peaks
  targets <- utils::head(candidates[passes], s$n_hvg)
  if (length(targets) < s$n_hvg) warning("only ", length(targets), " genes pass the peak rule (", s$n_hvg, " requested)")

  details <- data.frame(gene = candidates, hvg_rank = seq_along(candidates), n_variable_peaks = n_peaks,
                        passes_peak_rule = passes, selected = candidates %in% targets, row.names = NULL)
  list(targets = targets, details = details)
}

#' Target genes of a whole tissue
#'
#' The union of the target genes of the tissue's cell types, sorted.
#'
#' @param target_lists List of character vectors, one per cell type (the
#'   `targets` of [select_targets()]).
#' @return Sorted character vector.
#' @export
union_targets <- function(target_lists) {
  sort(unique(unlist(target_lists)))
}