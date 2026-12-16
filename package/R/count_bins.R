#' Count ATAC fragments in fixed genome-wide bins
#'
#' Tiles the standard chromosomes into bins of `bin_size` base pairs, counts
#' each cell's fragments in every bin, and keeps the bins with at least one
#' fragment in the training cells.
#'
#' @param object Seurat object with an `ATAC` assay that has its fragment file
#'   attached, and a `data_split` column (see [split_cells()]).
#' @param genome Chromosome lengths: a `Seqinfo` object, or anything
#'   `GenomeInfoDb::seqinfo()` accepts, such as a BSgenome
#'   (`BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38`).
#' @param bin_size Bin width in base pairs.
#' @param process_n Bins counted per chunk (more is faster but uses more memory).
#'
#' @return Sparse matrix of fragment counts, bins x cells, with bins named
#'   `chr:start-end` and cells in the order of `colnames(object)`.
#' @export
count_bins <- function(object, genome, bin_size = 500, process_n = 5000) {
  if (!"data_split" %in% colnames(object[[]])) stop("`object` has no `data_split` column; see split_cells()")
  fragments <- Signac::Fragments(object[["ATAC"]])
  if (length(fragments) == 0) stop("no fragment file attached to the ATAC assay")
  bins <- genome_bins(genome, bin_size)
  # Signac names rows chr-start-end (and drops chromosomes absent from the fragment file); renamed to chr:start-end
  counts <- Signac::FeatureMatrix(fragments, features = bins, cells = colnames(object),
                                  process_n = process_n, verbose = FALSE)
  signac_names <- paste(GenomicRanges::seqnames(bins), GenomicRanges::start(bins), GenomicRanges::end(bins), sep = "-")
  rownames(counts) <- names(bins)[match(rownames(counts), signac_names)]
  counts <- counts[, colnames(object), drop = FALSE]
  # Bins with no fragments in the training cells are dropped
  counts[Matrix::rowSums(counts[, object$data_split == "train", drop = FALSE]) > 0, , drop = FALSE]
}
