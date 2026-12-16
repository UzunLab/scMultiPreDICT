#!/usr/bin/env Rscript
# ============================================================================
# Step_040c: Consensus-Peak Feature Extraction (ATAC-only)
# ============================================================================
# This ATAC-only variant of step 04 rebuilds the peak feature space on a shared
# consensus BED so peak-based transfer can use aligned ATAC predictors.
#
# Output contract matches the standard ATAC-only step 04:
#   OUTPUT_FEATURES_DIR/<gene_set>/gene_specific_features.rds
#
# The only difference is how the ATAC matrix is constructed:
#   1. load a pair-specific consensus peak BED
#   2. aggregate original ATAC peaks into those consensus intervals
#   3. select variable consensus peaks from training cells only
#   4. extract per-gene ATAC features on the shared consensus peak set
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
})

get_script_dir <- function() {
  sourced_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(sourced_files) > 0) {
    return(dirname(normalizePath(sourced_files[[length(sourced_files)]], mustWork = FALSE)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = FALSE)))
  }
  "."
}

script_dir <- get_script_dir()

env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) {
    config_path <- "config_template.R"
  }
}

if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Shared R helpers (script run directly or through run_pipeline.R)
shared_r_dir <- normalizePath(file.path(script_dir, c("../../shared/R", "../shared/R")), mustWork = FALSE)
shared_r_dir <- shared_r_dir[file.exists(file.path(shared_r_dir, "gene_annotation_utils.R"))][1]
if (is.na(shared_r_dir)) stop("Could not locate shared/R helpers relative to ", script_dir)
source(file.path(shared_r_dir, "gene_annotation_utils.R"))

if (exists("load_annotation_packages", inherits = TRUE) &&
    is.function(get("load_annotation_packages", inherits = TRUE))) {
  load_annotation_packages()
}

if (!exists("CONSENSUS_PEAKS_BED", inherits = TRUE) ||
    !nzchar(trimws(as.character(CONSENSUS_PEAKS_BED[[1L]])))) {
  stop("CONSENSUS_PEAKS_BED is required for ATAC-only consensus feature extraction.")
}
CONSENSUS_PEAKS_BED <- path.expand(trimws(as.character(CONSENSUS_PEAKS_BED[[1L]])))
if (!file.exists(CONSENSUS_PEAKS_BED)) {
  stop("Consensus peaks BED not found: ", CONSENSUS_PEAKS_BED)
}

get_ensdb_local <- function() {
  if (exists("ENSDB_PACKAGE", inherits = TRUE)) {
    ensdb_pkg <- get("ENSDB_PACKAGE", inherits = TRUE)
    if (!requireNamespace(ensdb_pkg, quietly = TRUE)) {
      stop("Configured EnsDb package is not installed: ", ensdb_pkg)
    }

    if (identical(ensdb_pkg, "EnsDb.Mmusculus.v79")) {
      return(EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)
    }
    if (identical(ensdb_pkg, "EnsDb.Hsapiens.v86")) {
      return(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
    }

    ensdb_ns <- asNamespace(ensdb_pkg)
    ensdb_candidates <- grep("^EnsDb", ls(ensdb_ns), value = TRUE)
    if (length(ensdb_candidates) == 0) {
      stop("Could not find an EnsDb object inside package: ", ensdb_pkg)
    }
    return(get(ensdb_candidates[[1L]], envir = ensdb_ns))
  }

  if (exists("SPECIES", inherits = TRUE) && identical(get("SPECIES", inherits = TRUE), "human")) {
    if (!requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE)) {
      stop("Package 'EnsDb.Hsapiens.v86' is required for human annotations.")
    }
    return(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
  }

  if (!requireNamespace("EnsDb.Mmusculus.v79", quietly = TRUE)) {
    stop("Package 'EnsDb.Mmusculus.v79' is required for mouse annotations.")
  }
  EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79
}

normalize_optional_path_local <- function(path_value) {
  if (is.null(path_value) || length(path_value) == 0) {
    return("")
  }

  path_value <- trimws(as.character(path_value[[1L]]))
  if (!nzchar(path_value)) {
    return("")
  }

  path.expand(path_value)
}

resolve_feature_output_root <- function(base_dir, feature_arm) {
  base_dir <- path.expand(as.character(base_dir))
  feature_arm <- trimws(as.character(feature_arm[[1L]]))
  if (!nzchar(feature_arm) || identical(basename(base_dir), feature_arm)) {
    return(base_dir)
  }
  file.path(base_dir, feature_arm)
}

resolve_target_gene_file_local <- function(resolved_var, user_var, auto_var, use_gene_set) {
  if (exists(resolved_var, inherits = TRUE)) {
    return(normalize_optional_path_local(get(resolved_var, inherits = TRUE)))
  }

  user_path <- if (exists(user_var, inherits = TRUE)) {
    normalize_optional_path_local(get(user_var, inherits = TRUE))
  } else {
    ""
  }
  auto_path <- if (exists(auto_var, inherits = TRUE)) {
    normalize_optional_path_local(get(auto_var, inherits = TRUE))
  } else {
    ""
  }

  if (nzchar(user_path)) {
    return(user_path)
  }
  if (use_gene_set || (nzchar(auto_path) && file.exists(auto_path))) {
    return(auto_path)
  }

  ""
}

coord_names_from_granges <- function(gr) {
  paste0(as.character(seqnames(gr)), "-", start(gr), "-", end(gr))
}

parse_consensus_bed <- function(bed_path) {
  bed_df <- utils::read.table(
    bed_path,
    sep = "\t",
    header = FALSE,
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
  )
  if (ncol(bed_df) < 3) {
    stop("Consensus BED must have at least 3 columns: chrom, start, end")
  }

  gr <- GRanges(
    seqnames = bed_df[[1L]],
    ranges = IRanges(start = as.integer(bed_df[[2L]]) + 1L,
                     end = as.integer(bed_df[[3L]]))
  )
  names(gr) <- coord_names_from_granges(gr)
  gr
}

build_peak_mapping <- function(source_ranges, consensus_ranges) {
  overlaps <- findOverlaps(source_ranges, consensus_ranges, type = "within", ignore.strand = TRUE)
  if (length(overlaps) == 0) {
    stop("No original ATAC peaks map into the consensus peak set.")
  }

  Matrix::sparseMatrix(
    i = subjectHits(overlaps),
    j = queryHits(overlaps),
    x = 1,
    dims = c(length(consensus_ranges), length(source_ranges)),
    dimnames = list(names(consensus_ranges), names(source_ranges))
  )
}

aggregate_to_consensus_counts <- function(feature_matrix, peak_map, consensus_names, source_names) {
  mat <- if (inherits(feature_matrix, "dgCMatrix")) {
    feature_matrix
  } else {
    Matrix::Matrix(feature_matrix, sparse = TRUE)
  }
  mat <- methods::as(mat, "dgCMatrix")

  if (!all(source_names %in% rownames(mat))) {
    stop("Source ATAC matrix is missing one or more original peaks needed for consensus aggregation.")
  }
  mat <- mat[source_names, , drop = FALSE]

  aggregated <- peak_map %*% mat
  aggregated <- methods::as(aggregated, "dgCMatrix")
  aggregated <- Matrix::drop0(aggregated)
  rownames(aggregated) <- consensus_names
  colnames(aggregated) <- colnames(mat)
  aggregated
}

aggregate_to_consensus_log1p <- function(log1p_matrix, peak_map, consensus_names, source_names) {
  mat <- if (inherits(log1p_matrix, "dgCMatrix")) {
    log1p_matrix
  } else {
    Matrix::Matrix(log1p_matrix, sparse = TRUE)
  }
  mat <- methods::as(mat, "dgCMatrix")

  if (!all(source_names %in% rownames(mat))) {
    stop("Smoothed ATAC matrix is missing one or more original peaks needed for consensus aggregation.")
  }
  mat <- mat[source_names, , drop = FALSE]

  if (length(mat@x) > 0) {
    mat@x <- expm1(mat@x)
  }
  aggregated <- peak_map %*% mat
  aggregated <- methods::as(aggregated, "dgCMatrix")
  aggregated <- Matrix::drop0(aggregated)
  if (length(aggregated@x) > 0) {
    aggregated@x <- log1p(aggregated@x)
  }
  rownames(aggregated) <- consensus_names
  colnames(aggregated) <- colnames(mat)
  aggregated
}

make_consensus_training_object <- function(consensus_counts, consensus_ranges) {
  # Seurat v5 rejects a one-feature dummy Assay5 during CreateSeuratObject()
  # validation, so we create two empty RNA features purely to host the cells.
  dummy_counts <- Matrix::Matrix(
    0,
    nrow = 2,
    ncol = ncol(consensus_counts),
    sparse = TRUE,
    dimnames = list(c("dummy1", "dummy2"), colnames(consensus_counts))
  )
  obj <- Seurat::CreateSeuratObject(counts = dummy_counts, assay = "RNA")
  obj[["ATAC"]] <- Signac::CreateChromatinAssay(
    counts = consensus_counts,
    ranges = consensus_ranges
  )
  DefaultAssay(obj) <- "ATAC"
  obj
}

extract_gene_peak_features <- function(gene_peak_names, smoothed_data) {
  all_peak_names <- rownames(smoothed_data$atac_log1p)
  avail <- intersect(gene_peak_names, all_peak_names)
  if (length(avail) == 0) {
    return(NULL)
  }
  feature_matrix <- smoothed_data$atac_log1p[avail, , drop = FALSE]
  feature_matrix <- t(feature_matrix)
  colnames(feature_matrix) <- avail
  feature_matrix
}

extract_gene_expression <- function(gene_name, smoothed_data) {
  all_gene_names <- rownames(smoothed_data$rna_log1p)
  if (!gene_name %in% all_gene_names) {
    warning(sprintf("Gene %s not found in RNA data", gene_name))
    return(NULL)
  }
  as.numeric(smoothed_data$rna_log1p[gene_name, ])
}

consensus_feature_arm <- if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE) &&
                              nzchar(as.character(ATAC_FEATURE_APPROACH_LABEL[[1L]]))) {
  as.character(ATAC_FEATURE_APPROACH_LABEL[[1L]])
} else {
  "peak_consensus"
}

if (!exists("ATAC_FEATURES_INPUT_DIR") && exists("OUTPUT_METACELLS_DIR")) {
  ATAC_FEATURES_INPUT_DIR <- OUTPUT_METACELLS_DIR
}
if (!exists("ATAC_FEATURES_OUTPUT_DIR") && exists("OUTPUT_FEATURES_DIR")) {
  ATAC_FEATURES_OUTPUT_DIR <- OUTPUT_FEATURES_DIR
}
if (!exists("ATAC_INPUT_SPLIT_DIR") && exists("OUTPUT_SPLITS_DIR")) {
  ATAC_INPUT_SPLIT_DIR <- OUTPUT_SPLITS_DIR
} else if (!exists("ATAC_INPUT_SPLIT_DIR") && exists("INPUT_SEURAT_SPLITS")) {
  input_seurat_splits_compat <- normalize_optional_path_local(INPUT_SEURAT_SPLITS)
  if (nzchar(input_seurat_splits_compat)) {
    ATAC_INPUT_SPLIT_DIR <- dirname(input_seurat_splits_compat)
  }
}
if (!exists("ATAC_FEATURES_GENE_WINDOW_KB") && exists("GENE_WINDOW_KB")) {
  ATAC_FEATURES_GENE_WINDOW_KB <- GENE_WINDOW_KB
}
if (!exists("ATAC_FEATURES_MIN_PEAKS_PER_GENE") && exists("MIN_PEAKS_PER_GENE")) {
  ATAC_FEATURES_MIN_PEAKS_PER_GENE <- MIN_PEAKS_PER_GENE
}
if (!exists("ATAC_RANDOM_SEED") && exists("SEED_FEATURES")) {
  ATAC_RANDOM_SEED <- SEED_FEATURES
}
if (!exists("ATAC_RANDOM_SEED")) {
  ATAC_RANDOM_SEED <- 123L
}
if (!exists("ATAC_MIN_PEAK_QUANTILE")) {
  ATAC_MIN_PEAK_QUANTILE <- "q5"
}

ATAC_FEATURES_INPUT_DIR <- path.expand(ATAC_FEATURES_INPUT_DIR)
ATAC_FEATURES_OUTPUT_DIR <- path.expand(ATAC_FEATURES_OUTPUT_DIR)
feature_output_root <- resolve_feature_output_root(ATAC_FEATURES_OUTPUT_DIR, consensus_feature_arm)
dir.create(feature_output_root, recursive = TRUE, showWarnings = FALSE)

gene_window_kb <- ATAC_FEATURES_GENE_WINDOW_KB
min_peaks_per_gene <- ATAC_FEATURES_MIN_PEAKS_PER_GENE
seed <- ATAC_RANDOM_SEED
set.seed(seed)

model_gene_set <- if (exists("MODEL_GENE_SET", inherits = TRUE)) MODEL_GENE_SET else "both"
use_hvg_targets <- model_gene_set %in% c("HVG", "both")
use_random_targets <- model_gene_set %in% c("Random_genes", "both")

resolved_hvg_gene_file <- resolve_target_gene_file_local(
  "RESOLVED_HVG_GENE_FILE", "HVG_GENE_FILE", "AUTO_HVG_GENE_FILE", use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_local(
  "RESOLVED_RANDOM_GENE_FILE", "RANDOM_GENE_FILE", "AUTO_RANDOM_GENE_FILE", use_random_targets
)

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 040c: Consensus-Peak Feature Extraction (ATAC-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Consensus BED:        %s\n", CONSENSUS_PEAKS_BED))
cat(sprintf("Feature arm label:    %s\n", consensus_feature_arm))
cat(sprintf("Metacell input dir:   %s\n", ATAC_FEATURES_INPUT_DIR))
cat(sprintf("Feature output root:  %s\n\n", feature_output_root))

cat("=== Loading preprocessed data (ATAC-only consensus) ===\n")
if (exists("INPUT_SEURAT_SPLITS") && nzchar(INPUT_SEURAT_SPLITS) && file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  seurat_obj_file <- path.expand(INPUT_SEURAT_SPLITS)
  cat(sprintf("Using multiome Seurat splits: %s\n", seurat_obj_file))
} else if (exists("ATAC_INPUT_SPLIT_DIR") && nzchar(ATAC_INPUT_SPLIT_DIR)) {
  seurat_obj_file <- file.path(ATAC_INPUT_SPLIT_DIR, paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))
} else {
  stop(
    "ATAC consensus feature extraction requires the combined split Seurat object. ",
    "Set INPUT_SEURAT_SPLITS in the config, or provide ATAC_INPUT_SPLIT_DIR/OUTPUT_SPLITS_DIR."
  )
}

if (!file.exists(seurat_obj_file)) {
  stop(sprintf("Seurat splits RDS not found: %s", seurat_obj_file))
}
seurat_obj <- readRDS(seurat_obj_file)
cat(sprintf("Loaded Seurat object: %d cells, %d peaks\n", ncol(seurat_obj), nrow(seurat_obj[["ATAC"]])))

cat("\nLoading smoothed ATAC data...\n")
smoothed_train <- readRDS(file.path(ATAC_FEATURES_INPUT_DIR, "smoothed_train.rds"))
smoothed_val <- readRDS(file.path(ATAC_FEATURES_INPUT_DIR, "smoothed_validation.rds"))
smoothed_test <- readRDS(file.path(ATAC_FEATURES_INPUT_DIR, "smoothed_test.rds"))

cat(sprintf("Train: %d cells\n", length(smoothed_train$cells)))
cat(sprintf("Validation: %d cells\n", length(smoothed_val$cells)))
cat(sprintf("Test: %d cells\n", length(smoothed_test$cells)))

if (!exists("RNA_METACELL_DIR")) {
  RNA_METACELL_DIR <- gsub("scATAC_only", "scRNA_only", BASE_OUTPUT_DIR)
}
RNA_METACELL_DIR <- normalize_optional_path_local(RNA_METACELL_DIR)
rna_k_dir <- if (exists("K_NEIGHBORS")) paste0("k", K_NEIGHBORS) else ""

input_dir_rna_candidates <- unique(Filter(
  nzchar,
  c(
    RNA_METACELL_DIR,
    file.path(RNA_METACELL_DIR, "metacells", SAMPLE_NAME, "pca", rna_k_dir),
    file.path(RNA_METACELL_DIR, "metacells", SAMPLE_NAME, "pca")
  )
))

find_existing_rna_metacell_dir <- function(candidate_dirs) {
  for (candidate_dir in candidate_dirs) {
    if (file.exists(file.path(candidate_dir, "smoothed_train.rds"))) {
      return(candidate_dir)
    }
  }
  ""
}

input_dir_rna <- find_existing_rna_metacell_dir(input_dir_rna_candidates)
if (!nzchar(input_dir_rna)) {
  stop(
    "RNA metacell files not found for ATAC consensus feature extraction.\n",
    "Checked:\n  - ",
    paste(input_dir_rna_candidates, collapse = "\n  - "),
    "\nSet RNA_METACELL_DIR to either the scRNA-only processed root or the exact metacell directory."
  )
}
cat(sprintf("Using RNA metacell directory: %s\n", input_dir_rna))

smoothed_train_rna <- readRDS(file.path(input_dir_rna, "smoothed_train.rds"))
smoothed_val_rna <- readRDS(file.path(input_dir_rna, "smoothed_validation.rds"))
smoothed_test_rna <- readRDS(file.path(input_dir_rna, "smoothed_test.rds"))

inject_rna_targets <- function(atac_split, rna_split, split_name) {
  overlap_cells <- intersect(atac_split$cells, rna_split$cells)
  if (length(overlap_cells) == 0) {
    stop(sprintf("No overlapping cells found between ATAC and RNA metacells for split '%s'.", split_name))
  }

  if (length(overlap_cells) != length(atac_split$cells)) {
    cat(sprintf("WARNING: %s - using %d/%d overlapping cells with RNA metacells\n",
                split_name, length(overlap_cells), length(atac_split$cells)))
    atac_split$atac_log1p <- atac_split$atac_log1p[, overlap_cells, drop = FALSE]
    atac_split$cells <- overlap_cells
  }

  atac_split$rna_log1p <- rna_split$rna_log1p[, atac_split$cells, drop = FALSE]

  stopifnot(
    identical(colnames(atac_split$atac_log1p), atac_split$cells),
    identical(colnames(atac_split$rna_log1p), atac_split$cells)
  )
  atac_split
}

smoothed_train <- inject_rna_targets(smoothed_train, smoothed_train_rna, "train")
smoothed_val <- inject_rna_targets(smoothed_val, smoothed_val_rna, "validation")
smoothed_test <- inject_rna_targets(smoothed_test, smoothed_test_rna, "test")
cat("✓ RNA expression data successfully added to all splits\n")

consensus_peak_ranges <- parse_consensus_bed(CONSENSUS_PEAKS_BED)
consensus_peak_names <- names(consensus_peak_ranges)
cat(sprintf("\nLoaded %d consensus peaks\n", length(consensus_peak_ranges)))

DefaultAssay(seurat_obj) <- "ATAC"
original_peak_ranges <- granges(seurat_obj[["ATAC"]])
original_peak_names <- rownames(GetAssayData(seurat_obj[["ATAC"]], slot = "counts"))
names(original_peak_ranges) <- original_peak_names

peak_map <- build_peak_mapping(original_peak_ranges, consensus_peak_ranges)
cat(sprintf("Mapped %d original ATAC peaks into %d consensus peaks\n",
            ncol(peak_map), nrow(peak_map)))

train_cells_for_peaks <- colnames(seurat_obj)[seurat_obj$data_split == "train"]
train_atac_counts <- GetAssayData(seurat_obj[["ATAC"]], slot = "counts")[, train_cells_for_peaks, drop = FALSE]
consensus_train_counts <- aggregate_to_consensus_counts(
  train_atac_counts,
  peak_map,
  consensus_peak_names,
  original_peak_names
)
consensus_train_obj <- make_consensus_training_object(consensus_train_counts, consensus_peak_ranges)
consensus_train_obj <- FindTopFeatures(
  consensus_train_obj,
  assay = "ATAC",
  min.cutoff = ATAC_MIN_PEAK_QUANTILE,
  verbose = FALSE
)
variable_peaks <- VariableFeatures(consensus_train_obj)
if (length(variable_peaks) == 0) {
  cat("FindTopFeatures returned 0 consensus peaks; retrying with q0\n")
  consensus_train_obj <- FindTopFeatures(
    consensus_train_obj,
    assay = "ATAC",
    min.cutoff = "q0",
    verbose = FALSE
  )
  variable_peaks <- VariableFeatures(consensus_train_obj)
}
if (length(variable_peaks) == 0) {
  cat("No variable consensus peaks identified. Using all consensus peaks.\n")
  variable_peaks <- consensus_peak_names
}
cat(sprintf("Selected %d variable consensus peaks from training cells only\n", length(variable_peaks)))

smoothed_train_consensus <- smoothed_train
smoothed_val_consensus <- smoothed_val
smoothed_test_consensus <- smoothed_test
smoothed_train_consensus$atac_log1p <- aggregate_to_consensus_log1p(
  smoothed_train$atac_log1p, peak_map, consensus_peak_names, original_peak_names
)
smoothed_val_consensus$atac_log1p <- aggregate_to_consensus_log1p(
  smoothed_val$atac_log1p, peak_map, consensus_peak_names, original_peak_names
)
smoothed_test_consensus$atac_log1p <- aggregate_to_consensus_log1p(
  smoothed_test$atac_log1p, peak_map, consensus_peak_names, original_peak_names
)

cat("Aggregated smoothed ATAC matrices onto the consensus peak set\n")
cat(sprintf("  Train matrix:       %d peaks x %d cells\n",
            nrow(smoothed_train_consensus$atac_log1p),
            ncol(smoothed_train_consensus$atac_log1p)))
cat(sprintf("  Validation matrix:  %d peaks x %d cells\n",
            nrow(smoothed_val_consensus$atac_log1p),
            ncol(smoothed_val_consensus$atac_log1p)))
cat(sprintf("  Test matrix:        %d peaks x %d cells\n\n",
            nrow(smoothed_test_consensus$atac_log1p),
            ncol(smoothed_test_consensus$atac_log1p)))

cat("\n=== Extracting gene annotations ===\n")
gene_annotation <- tryCatch(
  Annotation(seurat_obj[["ATAC"]]),
  error = function(e) NULL
)

if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
  cat(sprintf("Using annotation attached to ATAC assay: %d entries\n", length(gene_annotation)))
} else {
  ensdb <- get_ensdb_local()
  cat(sprintf("Using EnsDb package: %s\n", if (exists("ENSDB_PACKAGE")) ENSDB_PACKAGE else "auto"))
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)
  if (SPECIES == "mouse") {
    seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- "UCSC"
  }
  cat(sprintf("Using EnsDb fallback annotation: %d entries\n", length(gene_annotation)))
}

seqlevelsStyle(gene_annotation) <- seqlevelsStyle(consensus_peak_ranges)
consensus_peak_ranges <- keepStandardChromosomes(consensus_peak_ranges, pruning.mode = "coarse")
gene_annotation <- keepStandardChromosomes(gene_annotation, pruning.mode = "coarse")
common_seqlevels <- intersect(seqlevels(consensus_peak_ranges), seqlevels(gene_annotation))
consensus_peak_ranges <- keepSeqlevels(consensus_peak_ranges, common_seqlevels, pruning.mode = "coarse")
gene_annotation <- keepSeqlevels(gene_annotation, common_seqlevels, pruning.mode = "coarse")
consensus_peak_names <- names(consensus_peak_ranges)
variable_peaks <- intersect(variable_peaks, consensus_peak_names)

gene_sets <- list()
if (use_hvg_targets && nzchar(resolved_hvg_gene_file)) {
  if (!file.exists(resolved_hvg_gene_file)) {
    stop("Resolved HVG gene file does not exist: ", resolved_hvg_gene_file)
  }
  hvg_genes <- readLines(resolved_hvg_gene_file)
  hvg_genes <- hvg_genes[nzchar(hvg_genes)]
  if (length(hvg_genes) > 0) {
    gene_sets$HVG <- hvg_genes
  }
} else if (use_hvg_targets) {
  stop("ATAC consensus feature extraction requires an HVG target gene file when MODEL_GENE_SET includes HVG.")
}

if (use_random_targets && nzchar(resolved_random_gene_file)) {
  if (!file.exists(resolved_random_gene_file)) {
    stop("Resolved random gene file does not exist: ", resolved_random_gene_file)
  }
  random_genes <- readLines(resolved_random_gene_file)
  random_genes <- unique(random_genes[nzchar(random_genes)])
  if (length(random_genes) > 0) {
    gene_sets$Random_genes <- random_genes
  }
} else if (use_random_targets) {
  stop("ATAC consensus feature extraction requires a random-gene file when MODEL_GENE_SET includes Random_genes.")
}

if (length(gene_sets) == 0) {
  stop("No target gene sets resolved for ATAC consensus feature extraction.")
}

cat(sprintf("\nTotal gene sets to process: %d\n", length(gene_sets)))
for (set_name in names(gene_sets)) {
  cat(sprintf("  - %s: %d genes\n", set_name, length(gene_sets[[set_name]])))
}

cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("=== PROCESSING GENE SETS (ATAC-only consensus) ===\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

for (set_name in names(gene_sets)) {
  cat(sprintf("\n\n>>> Processing gene set: %s (%d genes) <<<\n",
              set_name, length(gene_sets[[set_name]])))
  cat(paste(rep("-", 70), collapse = ""), "\n")

  target_genes <- gene_sets[[set_name]]
  set_output_dir <- file.path(feature_output_root, set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  target_gene_idx <- which(gene_annotation$gene_name %in% target_genes)
  gene_annotation_set <- gene_annotation[target_gene_idx]

  # One gene-level range per target gene
  gene_annotation_set <- collapse_to_gene_ranges(gene_annotation_set)

  missing_genes <- setdiff(target_genes, gene_annotation_set$gene_name)
  if (length(missing_genes) > 0) {
    cat(sprintf("Warning: %d target genes do not have genomic annotations and will be skipped\n",
                length(missing_genes)))
  }

  if (length(gene_annotation_set) == 0) {
    cat(sprintf("ERROR: No genes in %s set have genomic annotations. Skipping.\n", set_name))
    next
  }

  window_bp <- gene_window_kb * 1000L
  gene_windows <- promoters(gene_annotation_set, upstream = window_bp, downstream = window_bp)
  names(gene_windows) <- gene_annotation_set$gene_name

  peak_ranges_variable <- consensus_peak_ranges[consensus_peak_names %in% variable_peaks]
  hits <- findOverlaps(peak_ranges_variable, gene_windows, ignore.strand = TRUE)

  peak_names_from_gr <- names(peak_ranges_variable)
  gene_to_peak_names <- split(peak_names_from_gr[queryHits(hits)],
                              names(gene_windows)[subjectHits(hits)])

  n_peaks_per_gene <- sapply(gene_to_peak_names, length)
  if (length(n_peaks_per_gene) > 0) {
    cat(sprintf("  Median consensus peaks per gene: %.0f\n", median(n_peaks_per_gene)))
    cat(sprintf("  Min: %d | Max: %d\n", min(n_peaks_per_gene), max(n_peaks_per_gene)))
  } else {
    cat("  No target genes overlap variable consensus peaks in this gene set.\n")
  }

  valid_genes <- names(gene_to_peak_names)[n_peaks_per_gene >= min_peaks_per_gene]
  gene_to_peak_names <- gene_to_peak_names[valid_genes]
  cat(sprintf("  Genes with ≥%d consensus peaks: %d\n",
              min_peaks_per_gene, length(gene_to_peak_names)))

  gene_features <- list()
  n_genes <- length(gene_to_peak_names)
  progress_interval <- max(1L, floor(max(1L, n_genes) / 20L))

  for (i in seq_along(gene_to_peak_names)) {
    gene_name <- names(gene_to_peak_names)[i]
    gene_peak_names <- gene_to_peak_names[[i]]

    if (i %% progress_interval == 0L || i == n_genes) {
      cat(sprintf("  [%d/%d] %.1f%% complete\r", i, n_genes, 100 * i / n_genes))
    }

    tryCatch({
      train_peaks <- extract_gene_peak_features(gene_peak_names, smoothed_train_consensus)
      val_peaks <- extract_gene_peak_features(gene_peak_names, smoothed_val_consensus)
      test_peaks <- extract_gene_peak_features(gene_peak_names, smoothed_test_consensus)

      if (is.null(train_peaks) || is.null(val_peaks) || is.null(test_peaks) ||
          ncol(train_peaks) == 0 || ncol(val_peaks) == 0 || ncol(test_peaks) == 0) {
        next
      }

      train_y <- extract_gene_expression(gene_name, smoothed_train_consensus)
      val_y <- extract_gene_expression(gene_name, smoothed_val_consensus)
      test_y <- extract_gene_expression(gene_name, smoothed_test_consensus)

      gene_features[[gene_name]] <- list(
        gene_name = gene_name,
        n_peaks = length(gene_peak_names),
        n_total_features = ncol(train_peaks),
        peak_names = colnames(train_peaks),
        train = list(X = train_peaks, y = train_y, cells = smoothed_train_consensus$cells),
        validation = list(X = val_peaks, y = val_y, cells = smoothed_val_consensus$cells),
        test = list(X = test_peaks, y = test_y, cells = smoothed_test_consensus$cells)
      )
    }, error = function(e) {
      cat(sprintf("\nWarning: Failed to extract consensus features for gene %s: %s\n",
                  gene_name, e$message))
    })
  }
  cat("\n")

  gene_features <- gene_features[!sapply(gene_features, is.null)]
  cat(sprintf("Successfully extracted features for %d genes\n", length(gene_features)))

  output_file <- file.path(set_output_dir, "gene_specific_features.rds")
  saveRDS(gene_features, output_file)
  cat(sprintf("Saved: %s\n", output_file))

  if (length(gene_features) > 0) {
    feature_metadata <- data.frame(
      gene_name = names(gene_features),
      n_peaks = sapply(gene_features, function(x) x$n_peaks),
      n_total_features = sapply(gene_features, function(x) x$n_total_features),
      n_train_cells = sapply(gene_features, function(x) nrow(x$train$X)),
      n_val_cells = sapply(gene_features, function(x) nrow(x$validation$X)),
      n_test_cells = sapply(gene_features, function(x) nrow(x$test$X)),
      stringsAsFactors = FALSE
    )
    metadata_file <- file.path(set_output_dir, "gene_features_metadata.csv")
    utils::write.csv(feature_metadata, metadata_file, row.names = FALSE)
    cat(sprintf("Saved metadata: %s\n", metadata_file))
  }

  params <- list(
    sample_name = SAMPLE_NAME,
    gene_set = set_name,
    feature_arm = consensus_feature_arm,
    consensus_bed = CONSENSUS_PEAKS_BED,
    gene_window_kb = gene_window_kb,
    min_peaks_per_gene = min_peaks_per_gene,
    n_genes_extracted = length(gene_features),
    seed = seed,
    extraction_date = Sys.time()
  )
  params_file <- file.path(set_output_dir, "feature_extraction_params.rds")
  saveRDS(params, params_file)
  cat(sprintf("Saved parameters: %s\n", params_file))
}

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("ATAC-only consensus feature extraction complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Output root: %s\n", feature_output_root))
