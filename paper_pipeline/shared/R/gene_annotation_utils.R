# Gene-level annotation helpers shared by the target selection, metacell, and
# feature extraction steps.

# Collapse exon/CDS/UTR/gap records into one range per gene spanning all of the
# gene's records on its first-listed chromosome and strand, so promoters() is
# centred on the gene's 5'-most TSS.
collapse_to_gene_ranges <- function(gene_annotation) {
  # Drop records without a gene name
  gene_annotation <- gene_annotation[!is.na(gene_annotation$gene_name)]
  if (length(gene_annotation) == 0) return(gene_annotation)

  # First record of each gene
  gene_names <- unique(gene_annotation$gene_name)
  first_record <- gene_annotation[match(gene_names, gene_annotation$gene_name)]

  # Keep only records on the same chromosome and strand as each gene's first record
  record_gene_idx <- match(gene_annotation$gene_name, gene_names)
  same_locus <- as.character(GenomicRanges::seqnames(gene_annotation)) ==
    as.character(GenomicRanges::seqnames(first_record))[record_gene_idx] &
    as.character(GenomicRanges::strand(gene_annotation)) ==
    as.character(GenomicRanges::strand(first_record))[record_gene_idx]
  gene_annotation <- gene_annotation[same_locus]

  # Outermost coordinates of each gene's records
  gene_starts <- tapply(GenomicRanges::start(gene_annotation), gene_annotation$gene_name, min)
  gene_ends   <- tapply(GenomicRanges::end(gene_annotation), gene_annotation$gene_name, max)

  # Gene ranges with the first record's chromosome, strand and metadata
  gene_ranges <- first_record
  IRanges::ranges(gene_ranges) <- IRanges::IRanges(
    start = as.integer(gene_starts[gene_names]),
    end   = as.integer(gene_ends[gene_names])
  )

  # Keep only gene-level metadata columns
  gene_columns <- intersect(c("gene_name", "gene_id", "gene_biotype"),
                            colnames(GenomicRanges::mcols(gene_ranges)))
  GenomicRanges::mcols(gene_ranges) <- GenomicRanges::mcols(gene_ranges)[, gene_columns, drop = FALSE]
  names(gene_ranges) <- gene_names
  gene_ranges
}
