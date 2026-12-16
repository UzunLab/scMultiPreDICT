#!/usr/bin/env Rscript
# ============================================================================
# Extract a Consensus Peak Set from Two Seurat/Signac Objects
# ============================================================================
# Builds a shared peak BED by taking the union of ATAC peak coordinates from two
# datasets and optionally merging nearby intervals.
# ============================================================================

suppressPackageStartupMessages({
  library(Signac)
  library(GenomicRanges)
})

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0) b else a
}

parse_cli_args <- function(args) {
  parsed <- list()
  i <- 1L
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

normalize_label <- function(value, fallback) {
  value <- value %||% fallback
  value <- trimws(as.character(value[[1L]]))
  if (!nzchar(value)) fallback else value
}

coord_names_from_granges <- function(gr) {
  paste0(as.character(seqnames(gr)), '-', start(gr), '-', end(gr))
}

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

opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
if (isTRUE(opts$help) || isTRUE(opts$h) || is.null(opts$seurat_rep1) || is.null(opts$seurat_rep2)) {
  usage()
  if (is.null(opts$seurat_rep1) || is.null(opts$seurat_rep2)) quit(status = 1)
  quit(status = 0)
}

seurat_rep1 <- normalizePath(path.expand(opts$seurat_rep1), mustWork = TRUE)
seurat_rep2 <- normalizePath(path.expand(opts$seurat_rep2), mustWork = TRUE)
output_dir <- path.expand(as.character(opts$output_dir %||% './consensus_peaks'))
merge_distance <- suppressWarnings(as.integer(opts$merge_distance %||% 0L))
if (is.na(merge_distance) || merge_distance < 0L) {
  stop('--merge-distance must be a non-negative integer')
}
label_rep1 <- normalize_label(opts$label_rep1, 'rep1')
label_rep2 <- normalize_label(opts$label_rep2, 'rep2')

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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

so_rep1 <- readRDS(seurat_rep1)
so_rep2 <- readRDS(seurat_rep2)

get_peak_ranges <- function(seurat_obj) {
  gr <- granges(seurat_obj[['ATAC']])
  names(gr) <- coord_names_from_granges(gr)
  sort(gr)
}

gr_rep1 <- get_peak_ranges(so_rep1)
gr_rep2 <- get_peak_ranges(so_rep2)
all_peaks <- sort(c(gr_rep1, gr_rep2))

cat(sprintf('Peaks in %s: %d
', label_rep1, length(gr_rep1)))
cat(sprintf('Peaks in %s: %d
', label_rep2, length(gr_rep2)))
cat(sprintf('Combined before merge: %d
', length(all_peaks)))

merged_peaks <- reduce(all_peaks, min.gapwidth = merge_distance + 1L, ignore.strand = TRUE)
names(merged_peaks) <- coord_names_from_granges(merged_peaks)
cat(sprintf('Consensus peaks after merge: %d

', length(merged_peaks)))

bed_df <- data.frame(
  chrom = as.character(seqnames(merged_peaks)),
  chromStart = start(merged_peaks) - 1L,
  chromEnd = end(merged_peaks),
  name = names(merged_peaks),
  score = 1000L,
  strand = '*',
  stringsAsFactors = FALSE
)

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

rep1_bed <- file.path(output_dir, sprintf('%s_original_peaks.bed', label_rep1))
rep2_bed <- file.path(output_dir, sprintf('%s_original_peaks.bed', label_rep2))
write_peak_bed(gr_rep1, rep1_bed)
write_peak_bed(gr_rep2, rep2_bed)

summary_df <- data.frame(
  Dataset = c(label_rep1, label_rep2, 'consensus'),
  NumPeaks = c(length(gr_rep1), length(gr_rep2), length(merged_peaks)),
  Source = c('original_peaks', 'original_peaks', 'merged_consensus'),
  stringsAsFactors = FALSE
)
summary_file <- file.path(output_dir, 'peak_summary.tsv')
utils::write.table(summary_df, file = summary_file, sep = '	', quote = FALSE, row.names = FALSE)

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
