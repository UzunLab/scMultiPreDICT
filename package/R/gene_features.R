#' Choose the predictors of each target gene
#'
#' Decides, once per cell population, which features predict each target:
#' RNA predictors are the first `n_hvg_predictors` of the training cells'
#' variable genes; ATAC predictors are the variable peaks (training cells)
#' overlapping the window of `gene_window_kb` around the target's TSS, or the
#' bins whose center lies in that window. The values are taken later, gene by
#' gene, with [gene_features()].
#'
#' @param object Seurat object with `RNA` and `ATAC` assays (gene annotation
#'   attached) and a `data_split` column.
#' @param metacells Output of [build_metacells()] (peaks or bins).
#' @param targets Target genes (see [select_targets()]).
#' @param feature_set `"rna_atac"`, `"rna"` or `"atac"`.
#' @param config Settings from [scmp_config()]; uses its `features` section.
#'
#' @return A list: `feature_set`, `atac_type` (`"peaks"`, `"bins"` or `NULL`),
#'   `targets` (targets with features, in input order), `rna_predictors`
#'   (ordered, or `NULL`) and `atac_features` (peak or bin names per target, or `NULL`).
#' @export
prepare_features <- function(object, metacells, targets, feature_set = c("rna_atac", "rna", "atac"),
                             config = scmp_config()) {
  feature_set <- match.arg(feature_set)
  f <- config$features
  if (!"data_split" %in% colnames(object[[]])) stop("`object` has no `data_split` column; see split_cells()")
  train <- object[, object$data_split == "train"]
  # Targets need smoothed expression
  kept <- targets[targets %in% rownames(metacells$train$rna)]

  rna_predictors <- NULL
  if (feature_set != "atac") {
    # First n_hvg_predictors of the training cells' variable genes (vst ranking)
    SeuratObject::DefaultAssay(train) <- "RNA"
    train <- Seurat::FindVariableFeatures(train, selection.method = "vst", nfeatures = f$n_variable_genes, verbose = FALSE)
    candidates <- intersect(SeuratObject::VariableFeatures(train), rownames(metacells$train$rna))
    rna_predictors <- utils::head(candidates, f$n_hvg_predictors)
  }

  atac_features <- NULL
  atac_type <- NULL
  if (feature_set != "rna") {
    atac_type <- metacells$train$atac$type
    # Window of gene_window_kb on each side of each target's TSS
    annotation <- Signac::Annotation(object[["ATAC"]])
    genes <- collapse_to_gene_ranges(annotation[annotation$gene_name %in% kept])
    window_bp <- f$gene_window_kb * 1000
    windows <- GenomicRanges::promoters(genes, upstream = window_bp, downstream = window_bp)
    if (atac_type == "peaks") {
      # Variable peaks of the training cells, in assay order; a peak counts if it overlaps the window
      train <- Signac::FindTopFeatures(train, assay = "ATAC", min.cutoff = f$peak_quantile_cutoff, verbose = FALSE)
      variable <- SeuratObject::VariableFeatures(train, assay = "ATAC")
      if (length(variable) == 0) {
        train <- Signac::FindTopFeatures(train, assay = "ATAC", min.cutoff = "q0", verbose = FALSE)
        variable <- SeuratObject::VariableFeatures(train, assay = "ATAC")
      }
      ranges <- Signac::granges(object[["ATAC"]])
      names(ranges) <- rownames(object[["ATAC"]])
      ranges <- ranges[names(ranges) %in% variable]
    } else {
      # Bins (with counts in training cells), in genome order; a bin counts if its center is in the window
      ranges <- Signac::StringToGRanges(rownames(metacells$train$atac$counts), sep = c(":", "-"))
      names(ranges) <- rownames(metacells$train$atac$counts)
      centers <- floor((GenomicRanges::start(ranges) + GenomicRanges::end(ranges)) / 2)
      IRanges::ranges(ranges) <- IRanges::IRanges(centers, width = 1, names = names(ranges))
    }
    hits <- GenomicRanges::findOverlaps(ranges, windows, ignore.strand = TRUE)
    atac_features <- split(names(ranges)[S4Vectors::queryHits(hits)], names(windows)[S4Vectors::subjectHits(hits)])
    atac_features <- atac_features[lengths(atac_features) >= f$min_atac_features]
    kept <- kept[kept %in% names(atac_features)]
    atac_features <- atac_features[kept]
  }

  if (length(kept) < length(targets)) {
    message(sprintf("%d of %d targets have no smoothed expression or too few peaks or bins; left out",
                    length(targets) - length(kept), length(targets)))
  }
  list(feature_set = feature_set, atac_type = atac_type, targets = kept,
       rna_predictors = rna_predictors, atac_features = atac_features)
}

#' Predictors and response of one target gene
#'
#' @param plan Output of [prepare_features()].
#' @param metacells Output of [build_metacells()] (the one the plan was made from).
#' @param gene One target gene of `plan$targets`.
#'
#' @return A list with `train`, `validation` and `test`, each with `X` (cells x
#'   features: ATAC features first, then RNA predictors without the target),
#'   `y` (the target's smoothed expression) and `cells`.
#' @export
gene_features <- function(plan, metacells, gene) {
  if (!gene %in% plan$targets) stop("`gene` is not a target of `plan`: ", gene)
  out <- list()
  for (set in c("train", "validation", "test")) {
    m <- metacells[[set]]
    blocks <- list()
    if (!is.null(plan$atac_features)) blocks$atac <- Matrix::t(atac_values(m, plan$atac_features[[gene]]))
    if (!is.null(plan$rna_predictors)) blocks$rna <- Matrix::t(m$rna[setdiff(plan$rna_predictors, gene), , drop = FALSE])
    out[[set]] <- list(X = do.call(cbind, unname(blocks)), y = as.numeric(m$rna[gene, ]), cells = m$cells)
  }
  out
}
