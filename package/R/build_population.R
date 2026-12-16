#' Build the object of one cell population
#'
#' Selects the population's cells, keeps the genes detected in enough of its
#' cells, and counts each cell's ATAC fragments in a peak set.
#'
#' @param object QC-filtered Seurat object of the sample (see [run_qc()]), with
#'   the ATAC assay's fragment file and gene annotation attached.
#' @param peaks Peaks to count (GRanges): your own, or from [call_peaks()]. In the
#'   paper, every cell type of a sample uses its whole tissue's peak set.
#' @param cells Cells of the population (default: all cells of `object`).
#' @param gene_groups Optional cell-type label of each cell in `cells` (`NA` for
#'   cells outside the listed types). If given, a gene is kept when it is detected
#'   in at least `min_gene_fraction` of the cells of at least one type (the paper's
#'   rule for a whole tissue); otherwise, of all the population's cells.
#' @param min_gene_fraction Fraction of cells in which a gene must be detected.
#' @param keep_genes Genes kept whatever their detection.
#'
#' @return Seurat object of the population: `RNA` (kept genes) and `ATAC`
#'   (fragment counts in `peaks`) assays, metadata of `object` without
#'   `data_split`, and `nCount_ATAC` / `nFeature_ATAC` from the new peak counts.
#' @export
build_population <- function(object, peaks, cells = colnames(object), gene_groups = NULL,
                             min_gene_fraction = 0.10, keep_genes = NULL) {
  missing_cells <- setdiff(cells, colnames(object))
  if (length(missing_cells) > 0) stop(length(missing_cells), " `cells` are not in `object`")
  if (!is.null(gene_groups) && length(gene_groups) != length(cells)) stop("`gene_groups` needs one label per cell in `cells`")
  fragments <- Signac::Fragments(object[["ATAC"]])
  if (length(fragments) == 0) stop("no fragment file attached to the ATAC assay")

  if (inherits(object[["RNA"]], "Assay5")) object[["RNA"]] <- SeuratObject::JoinLayers(object[["RNA"]])
  rna <- SeuratObject::GetAssayData(object, assay = "RNA", layer = "counts")[, cells, drop = FALSE]

  # Genes detected in >= min_gene_fraction of the cells (of at least one group, if groups are given)
  detected <- function(in_group) Matrix::rowSums(rna[, in_group, drop = FALSE] > 0) / length(in_group) >= min_gene_fraction
  if (is.null(gene_groups)) {
    keep <- detected(seq_along(cells))
  } else {
    groups <- unique(stats::na.omit(gene_groups))
    keep <- Reduce(`|`, lapply(groups, function(g) detected(which(gene_groups == g))))
  }
  keep <- keep | rownames(rna) %in% keep_genes
  message(sprintf("Genes: %d of %d kept", sum(keep), length(keep)))

  # Metadata of the population's cells, without the old split and ATAC counts (recomputed below)
  meta <- object[[]][cells, setdiff(colnames(object[[]]), c("data_split", "nCount_ATAC", "nFeature_ATAC")), drop = FALSE]
  population <- SeuratObject::CreateSeuratObject(rna[keep, , drop = FALSE], assay = "RNA", meta.data = meta)

  # Fragment counts of the population's cells in the peaks
  frags <- Signac::CreateFragmentObject(Signac::GetFragmentData(fragments[[1]], "path"), cells = cells, validate.fragments = TRUE)
  counts <- Signac::FeatureMatrix(frags, features = peaks, cells = cells, verbose = FALSE)
  population[["ATAC"]] <- Signac::CreateChromatinAssay(counts, fragments = frags, annotation = Signac::Annotation(object[["ATAC"]]),
                                                       genome = GenomeInfoDb::seqinfo(object[["ATAC"]]))
  population$nCount_ATAC <- Matrix::colSums(counts)
  population$nFeature_ATAC <- Matrix::colSums(counts > 0)
  population
}
