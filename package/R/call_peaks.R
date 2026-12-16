#' Call a sample's peaks with MACS2
#'
#' Calls peaks with MACS2 (through `Signac::CallPeaks()`) on all fragments of
#' the sample's fragment file. If cell groups are given, also calls peaks
#' separately for each group with at least `min_cells` cells and merges
#' overlapping peaks of the two calls. Peaks outside the standard chromosomes or
#' overlapping the blacklist are removed. This is how the paper built each
#' sample's peak set, shared by the whole tissue and its cell types.
#'
#' @param object Seurat object of the sample with an `ATAC` assay and its
#'   fragment file attached (see [read_multiome()] and [run_qc()]).
#' @param groups Optional cell-type label of each cell of `object` (`NA` for
#'   unlabelled cells, which get no group call).
#' @param min_cells Smallest group that gets its own peak call.
#' @param genome `"hg38"` or `"mm10"`: sets the default `effective_genome_size`
#'   and `blacklist`.
#' @param effective_genome_size MACS2 effective genome size.
#' @param blacklist Regions to remove (GRanges), or `NULL` to keep all peaks.
#' @param macs2_path Path to the MACS2 program (`NULL`: searched on the `PATH`).
#' @param outdir Folder for the MACS2 files.
#'
#' @return Peaks (GRanges), to pass to [build_population()].
#' @export
call_peaks <- function(object, groups = NULL, min_cells = 100, genome = c("hg38", "mm10"),
                       effective_genome_size = c(hg38 = 2.7e9, mm10 = 1.87e9)[[genome]],
                       blacklist = list(hg38 = Signac::blacklist_hg38_unified, mm10 = Signac::blacklist_mm10)[[genome]],
                       macs2_path = NULL, outdir = tempdir()) {
  genome <- match.arg(genome)
  fragments <- Signac::Fragments(object[["ATAC"]])
  if (length(fragments) == 0) stop("no fragment file attached to the ATAC assay")
  if (!is.null(groups) && length(groups) != ncol(object)) stop("`groups` needs one label per cell of `object`")

  # One call on the whole fragment file
  peaks <- Signac::CallPeaks(fragments[[1]], macs2.path = macs2_path, outdir = outdir, name = "all_fragments",
                             effective.genome.size = effective_genome_size, verbose = FALSE)
  if (!is.null(groups)) {
    # Groups with at least min_cells cells
    sizes <- table(groups)
    populations <- names(sizes)[sizes >= min_cells]
    if (length(populations) > 0) {
      message(sprintf("Group peak calls (>= %d cells): %s", min_cells, paste(populations, collapse = ", ")))
      object$scmp_peak_group <- groups
      group_peaks <- Signac::CallPeaks(object, assay = "ATAC", group.by = "scmp_peak_group", idents = populations,
                                       macs2.path = macs2_path, outdir = outdir,
                                       effective.genome.size = effective_genome_size, verbose = FALSE)
      # Union of the two calls, overlapping peaks merged
      peaks <- GenomicRanges::reduce(c(GenomicRanges::granges(peaks), GenomicRanges::granges(group_peaks)))
    }
  }
  # Standard chromosomes only, blacklist regions removed
  peaks <- GenomeInfoDb::keepStandardChromosomes(peaks, pruning.mode = "coarse")
  if (!is.null(blacklist)) peaks <- IRanges::subsetByOverlaps(peaks, blacklist, invert = TRUE)
  message(sprintf("Peaks: %d", length(peaks)))
  peaks
}
