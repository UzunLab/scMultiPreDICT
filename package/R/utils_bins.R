# Fixed-width bins tiling the standard chromosomes; the last bin of each chromosome ends at the chromosome end
genome_bins <- function(genome, bin_size) {
  if (!methods::is(genome, "Seqinfo")) genome <- GenomeInfoDb::seqinfo(genome)
  lengths <- GenomeInfoDb::seqlengths(genome)
  chroms <- names(lengths)[is.finite(lengths) & lengths > 0]
  chroms <- chroms[chroms %in% GenomeInfoDb::standardChromosomes(genome)]
  if (length(chroms) == 0) stop("`genome` has no standard chromosomes with known lengths")
  starts <- lapply(chroms, function(chr) seq.int(1, lengths[[chr]], by = bin_size))
  ends <- mapply(function(chr, s) pmin(s + bin_size - 1, lengths[[chr]]), chroms, starts, SIMPLIFY = FALSE)
  bins <- GenomicRanges::GRanges(rep(chroms, lengths(starts)), IRanges::IRanges(unlist(starts), unlist(ends)))
  names(bins) <- paste0(GenomicRanges::seqnames(bins), ":", GenomicRanges::start(bins), "-", GenomicRanges::end(bins))
  bins
}
