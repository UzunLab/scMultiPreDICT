#!/usr/bin/env Rscript
# ============================================================================
# Extract a Consensus Peak Set from Two Seurat/Signac Objects
# ============================================================================
# Builds a shared peak BED by taking the union of ATAC peak coordinates from two
# datasets and optionally merging nearby intervals.
# ============================================================================

# Load Signac and GenomicRanges
suppressPackageStartupMessages({
  library(Signac)
  library(GenomicRanges)
})

# a if not NULL or empty, else b
`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0) b else a
}

# Parse --flag value pairs; a flag without a value is TRUE
parse_cli_args <- function(args) {
  parsed <- list()
  i <- 1L
  # Read each flag and its value; stop on an argument that is not a flag
  while (i <= length(args)) {
    key <- args[[i]]
    if (!grepl('^--', key)) {
      stop(sprintf('Unexpected argument: %s', key))
    }
    name <- gsub('-', '_', sub('^--', '', key))
    if (i == length(args) || grepl('^--', args[[i + 1L]])) {
      parsed[[name]] <- TRUE
      i <- i + 1L
    } else {
      parsed[[name]] <- args[[i + 1L]]
      i <- i + 2L
    }
  }
  parsed
}

# Trimmed label, or the fallback if empty
normalize_label <- function(value, fallback) {
  value <- value %||% fallback
  value <- trimws(as.character(value[[1L]]))
  if (!nzchar(value)) fallback else value
}

# Peak names as chr-start-end
coord_names_from_granges <- function(gr) {
  paste0(as.character(seqnames(gr)), '-', start(gr), '-', end(gr))
}

# Print the command-line help text
usage <- function() {
  cat('Extract and Merge Consensus Peaks

')
  cat('Usage:
')
  cat('  Rscript combined/R/utils/extract_consensus_peaks.R [options]

')
  cat('Required:
')
  cat('  --seurat-rep1 PATH      Path to replicate 1 Seurat object
')
  cat('  --seurat-rep2 PATH      Path to replicate 2 Seurat object

')
  cat('Options:
')
  cat('  --output-dir PATH       Output directory (default: ./consensus_peaks)
')
  cat('  --merge-distance N      Merge peaks within N bp (default: 0)
')
  cat('  --label-rep1 LABEL      Label for replicate 1 outputs (default: rep1)
')
  cat('  --label-rep2 LABEL      Label for replicate 2 outputs (default: rep2)
')
}

# Parse the options; print help and exit if asked or if a Seurat path is missing
opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
if (isTRUE(opts$help) || isTRUE(opts$h) || is.null(opts$seurat_rep1) || is.null(opts$seurat_rep2)) {
  usage()
  if (is.null(opts$seurat_rep1) || is.null(opts$seurat_rep2)) quit(status = 1)
  quit(status = 0)
}

# Input Seurat objects, output folder and merge distance
seurat_rep1 <- normalizePath(path.expand(opts$seurat_rep1), mustWork = TRUE)
seurat_rep2 <- normalizePath(path.expand(opts$seurat_rep2), mustWork = TRUE)
output_dir <- path.expand(as.character(opts$output_dir %||% './consensus_peaks'))
merge_distance <- suppressWarnings(as.integer(opts$merge_distance %||% 0L))
# Stop if the merge distance is negative or not an integer
if (is.na(merge_distance) || merge_distance < 0L) {
  stop('--merge-distance must be a non-negative integer')
}
# Labels used in output file names
label_rep1 <- normalize_label(opts$label_rep1, 'rep1')
label_rep2 <- normalize_label(opts$label_rep2, 'rep2')

# Make the output folder
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Print the run settings
cat('=', rep('=', 70), '
', sep = '')
cat('CONSENSUS PEAK EXTRACTION
')
cat('=', rep('=', 70), '

', sep = '')
cat(sprintf('Replicate 1:      %s
', seurat_rep1))
cat(sprintf('Replicate 2:      %s
', seurat_rep2))
cat(sprintf('Merge distance:   %d bp
', merge_distance))
cat(sprintf('Output dir:       %s

', output_dir))

# Load both Seurat objects
so_rep1 <- readRDS(seurat_rep1)
so_rep2 <- readRDS(seurat_rep2)

# ATAC peak ranges named chr-start-end, sorted
get_peak_ranges <- function(seurat_obj) {
  gr <- granges(seurat_obj[['ATAC']])
  names(gr) <- coord_names_from_granges(gr)
  sort(gr)
}

# Peaks of each object and both combined
gr_rep1 <- get_peak_ranges(so_rep1)
gr_rep2 <- get_peak_ranges(so_rep2)
all_peaks <- sort(c(gr_rep1, gr_rep2))

# Print the peak counts
cat(sprintf('Peaks in %s: %d
', label_rep1, length(gr_rep1)))
cat(sprintf('Peaks in %s: %d
', label_rep2, length(gr_rep2)))
cat(sprintf('Combined before merge: %d
', length(all_peaks)))

# Merge overlapping peaks and peaks closer than the merge distance
merged_peaks <- reduce(all_peaks, min.gapwidth = merge_distance + 1L, ignore.strand = TRUE)
names(merged_peaks) <- coord_names_from_granges(merged_peaks)
cat(sprintf('Consensus peaks after merge: %d

', length(merged_peaks)))

# BED table of the merged peaks (0-based starts)
bed_df <- data.frame(
  chrom = as.character(seqnames(merged_peaks)),
  chromStart = start(merged_peaks) - 1L,
  chromEnd = end(merged_peaks),
  name = names(merged_peaks),
  score = 1000L,
  strand = '*',
  stringsAsFactors = FALSE
)

# Write the consensus BED as plain text and gzipped
consensus_bed <- file.path(output_dir, 'consensus_peaks.bed')
consensus_bed_gz <- paste0(consensus_bed, '.gz')
utils::write.table(
  bed_df,
  file = consensus_bed,
  sep = '	',
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
con <- gzfile(consensus_bed_gz, open = 'wt')
utils::write.table(
  bed_df,
  file = con,
  sep = '	',
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
close(con)

# Write a GRanges as a BED file
write_peak_bed <- function(gr, bed_path) {
  utils::write.table(
    data.frame(
      chrom = as.character(seqnames(gr)),
      chromStart = start(gr) - 1L,
      chromEnd = end(gr),
      name = names(gr),
      score = 1000L,
      strand = '*',
      stringsAsFactors = FALSE
    ),
    file = bed_path,
    sep = '	',
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}

# Write each object's original peaks
rep1_bed <- file.path(output_dir, sprintf('%s_original_peaks.bed', label_rep1))
rep2_bed <- file.path(output_dir, sprintf('%s_original_peaks.bed', label_rep2))
write_peak_bed(gr_rep1, rep1_bed)
write_peak_bed(gr_rep2, rep2_bed)

# Peak counts per object and for the consensus set
summary_df <- data.frame(
  Dataset = c(label_rep1, label_rep2, 'consensus'),
  NumPeaks = c(length(gr_rep1), length(gr_rep2), length(merged_peaks)),
  Source = c('original_peaks', 'original_peaks', 'merged_consensus'),
  stringsAsFactors = FALSE
)
# Save the summary table
summary_file <- file.path(output_dir, 'peak_summary.tsv')
utils::write.table(summary_df, file = summary_file, sep = '	', quote = FALSE, row.names = FALSE)

# Print the summary and output paths
cat('Summary:
')
print(summary_df)
cat(sprintf('
Consensus BED:   %s
', consensus_bed_gz))
cat(sprintf('Replicate BEDs:  %s, %s
', rep1_bed, rep2_bed))
cat(sprintf('Summary file:    %s
', summary_file))
