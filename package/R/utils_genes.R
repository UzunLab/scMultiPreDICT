# One range per gene: the outermost coordinates of its annotation records on the
# chromosome and strand of its first record (as shared/R/gene_annotation_utils.R)
collapse_to_gene_ranges <- function(annotation) {
  annotation <- annotation[!is.na(annotation$gene_name)]
  if (length(annotation) == 0) return(annotation)
  genes <- unique(annotation$gene_name)
  first <- annotation[match(genes, annotation$gene_name)]
  idx <- match(annotation$gene_name, genes)
  same_locus <- as.character(GenomicRanges::seqnames(annotation)) == as.character(GenomicRanges::seqnames(first))[idx] &
    as.character(GenomicRanges::strand(annotation)) == as.character(GenomicRanges::strand(first))[idx]
  annotation <- annotation[same_locus]
  starts <- tapply(GenomicRanges::start(annotation), annotation$gene_name, min)
  ends <- tapply(GenomicRanges::end(annotation), annotation$gene_name, max)
  out <- first
  IRanges::ranges(out) <- IRanges::IRanges(start = as.integer(starts[genes]), end = as.integer(ends[genes]))
  GenomicRanges::mcols(out) <- GenomicRanges::mcols(out)[, "gene_name", drop = FALSE]
  names(out) <- genes
  out
}

# Number of the given peaks within window_kb of each gene's TSS; NA for genes without annotation
count_peaks_near_tss <- function(atac, genes, peaks, window_kb) {
  peak_ranges <- Signac::granges(atac)
  names(peak_ranges) <- rownames(atac)
  annotation <- Signac::Annotation(atac)
  # Same chromosome naming and standard chromosomes in peaks and annotation
  GenomeInfoDb::seqlevelsStyle(annotation) <- GenomeInfoDb::seqlevelsStyle(peak_ranges)
  peak_ranges <- GenomeInfoDb::keepStandardChromosomes(peak_ranges, pruning.mode = "coarse")
  annotation <- GenomeInfoDb::keepStandardChromosomes(annotation, pruning.mode = "coarse")
  common <- intersect(GenomeInfoDb::seqlevels(peak_ranges), GenomeInfoDb::seqlevels(annotation))
  peak_ranges <- GenomeInfoDb::keepSeqlevels(peak_ranges, common, pruning.mode = "coarse")
  annotation <- GenomeInfoDb::keepSeqlevels(annotation, common, pruning.mode = "coarse")

  gene_ranges <- collapse_to_gene_ranges(annotation[annotation$gene_name %in% genes])
  # Window of window_kb on each side of the TSS
  windows <- GenomicRanges::promoters(gene_ranges, upstream = window_kb * 1000, downstream = window_kb * 1000)
  counts <- GenomicRanges::countOverlaps(windows, peak_ranges[names(peak_ranges) %in% peaks], ignore.strand = TRUE)
  stats::setNames(as.integer(counts[genes]), genes)
}