# Shared helpers of the pipeline's R steps: command-line arguments, package loading and genome resources

# Packages only from the environment's own library (not a personal ~/R library)
invisible(.libPaths(.Library))

# Named arguments given as --key value; returns a list (missing keys are NULL)
parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  keys <- grep("^--", args)
  out <- list()
  for (i in keys) {
    value <- if (i < length(args) && !startsWith(args[i + 1], "--")) args[i + 1] else "true"
    out[[sub("^--", "", args[i])]] <- value
  }
  out
}

# Value of an argument, or the default when it is missing or empty
arg <- function(args, key, default = NULL) {
  v <- args[[key]]
  if (is.null(v) || !nzchar(v) || v %in% c("null", "NA")) default else v
}

# Loads scMultiPreDICT from the library installed by the pipeline's first step (or the default library)
load_scmp <- function(args) {
  lib <- arg(args, "lib")
  if (!is.null(lib)) .libPaths(c(normalizePath(lib), .libPaths()))
  suppressPackageStartupMessages(library(scMultiPreDICT))
}

# Settings: package defaults, replaced by the values of the given YAML file
load_config <- function(args) scMultiPreDICT::scmp_config(arg(args, "config"))

# Chromosome lengths of a genome build
genome_seqinfo <- function(genome) {
  pkg <- switch(genome, hg38 = "BSgenome.Hsapiens.UCSC.hg38", mm10 = "BSgenome.Mmusculus.UCSC.mm10",
                stop("genome must be hg38 or mm10: ", genome))
  GenomeInfoDb::seqinfo(getExportedValue(pkg, pkg))
}

# Gene annotation as in the paper: Ensembl genes (EnsDb v86 human, v79 mouse), UCSC chromosome names,
# standard chromosomes only
genome_annotation <- function(genome) {
  pkg <- switch(genome, hg38 = "EnsDb.Hsapiens.v86", mm10 = "EnsDb.Mmusculus.v79", stop("genome must be hg38 or mm10: ", genome))
  a <- Signac::GetGRangesFromEnsDb(ensdb = getExportedValue(pkg, pkg))
  style <- GenomeInfoDb::mapSeqlevels(GenomeInfoDb::seqlevels(a), "UCSC")
  a <- GenomeInfoDb::renameSeqlevels(a, style[!is.na(style)])
  a <- GenomeInfoDb::keepStandardChromosomes(a, pruning.mode = "coarse")
  GenomeInfoDb::genome(a) <- genome
  a
}

# Cell-type label of each cell from a two-column table (barcode, celltype); NA for cells not in the table
read_labels <- function(path, cells) {
  if (is.null(path)) return(NULL)
  labels <- utils::read.delim(path, colClasses = "character")
  if (!all(c("barcode", "celltype") %in% colnames(labels))) stop("labels file needs columns barcode and celltype: ", path)
  labels$celltype[match(cells, labels$barcode)]
}

# Cell types listed in a samplesheet field ("A;B;C"); character(0) when empty
split_list <- function(x) if (is.null(x)) character(0) else trimws(strsplit(x, ";")[[1]])
