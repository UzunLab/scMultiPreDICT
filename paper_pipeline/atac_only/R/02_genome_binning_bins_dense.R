# ============================================================================
# Step 02: Standalone genome-wide 500 bp ATAC binning for the dense workflow
# ============================================================================
# Purpose: tile the genome into fixed-width bins once, count fragments into
# those bins for each split, and save the reusable raw count bundle that later
# steps consume for metacell construction and per-gene feature extraction.
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
})

# Folder of this script (sourced or run with Rscript)
get_script_dir <- function() {
  sourced_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(sourced_files) > 0) {
    return(dirname(normalizePath(sourced_files[[length(sourced_files)]], mustWork = FALSE)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  }
  "."
}
script_dir <- get_script_dir()

# Config: SCMULTIPREDICT_CONFIG, otherwise config_template.R next to this script
env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) config_path <- "config_template.R"
}
if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Genome annotation packages of the config, if defined
if (exists("load_annotation_packages", inherits = TRUE) &&
    is.function(get("load_annotation_packages", inherits = TRUE))) {
  load_annotation_packages()
}

# Shared helpers: gene annotation, ATAC LSI, binning
for (shared_helper in c("gene_annotation_utils.R", "atac_lsi_utils.R", "binning_utils.R")) {
  source(file.path(script_dir, "..", "..", "shared", "R", shared_helper))
}

# Output folders of the config, if defined
if (exists("create_output_directories", inherits = TRUE) &&
    is.function(get("create_output_directories", inherits = TRUE))) {
  create_output_directories()
}

# Binning defaults for settings the config does not set
if (!exists("ATAC_BIN_SIZE_BP")) ATAC_BIN_SIZE_BP <- 500L
if (!exists("ATAC_BIN_LABEL")) {
  ATAC_BIN_LABEL <- sprintf("bins_%dbp_genomewide", as.integer(ATAC_BIN_SIZE_BP))
}
if (!exists("ATAC_BIN_PROCESS_N")) ATAC_BIN_PROCESS_N <- 5000L
if (!exists("ATAC_BIN_COUNT_ALL_CELLS_AT_ONCE")) ATAC_BIN_COUNT_ALL_CELLS_AT_ONCE <- TRUE
if (!exists("ATAC_BIN_VALIDATE_FRAGMENTS")) ATAC_BIN_VALIDATE_FRAGMENTS <- TRUE
if (!exists("ATAC_BIN_KEEP_ZERO_BINS")) ATAC_BIN_KEEP_ZERO_BINS <- FALSE
if (!exists("ATAC_BIN_ZERO_FILTER_SCOPE")) ATAC_BIN_ZERO_FILTER_SCOPE <- "train"
if (!exists("ATAC_BIN_STANDARD_CHROMS_ONLY")) ATAC_BIN_STANDARD_CHROMS_ONLY <- TRUE

# Metacell folder (ATAC_METACELL_OUTPUT_DIR or OUTPUT_METACELLS_DIR); bins are shared across k, so the k<k> level is dropped
base_metacell_dir <- if (exists("ATAC_METACELL_OUTPUT_DIR")) {
  ATAC_METACELL_OUTPUT_DIR
} else if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}

resolve_bin_shared_root <- function(dir_path) {
  dir_path <- sub("/+$", "", path.expand(dir_path))
  if (grepl("^k[0-9]+$", basename(dir_path))) dirname(dir_path) else dir_path
}

shared_bin_root <- resolve_bin_shared_root(base_metacell_dir)
# Shared bin folder and its genome_bins/ output folder
if (!exists("ATAC_BIN_SHARED_DIR")) {
  ATAC_BIN_SHARED_DIR <- file.path(shared_bin_root, ATAC_BIN_LABEL)
}
if (!exists("ATAC_BIN_GENOME_OUTPUT_DIR")) {
  ATAC_BIN_GENOME_OUTPUT_DIR <- file.path(ATAC_BIN_SHARED_DIR, "genome_bins")
}

ATAC_BIN_GENOME_OUTPUT_DIR <- path.expand(ATAC_BIN_GENOME_OUTPUT_DIR)
dir.create(ATAC_BIN_GENOME_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Split Seurat object: INPUT_SEURAT_SPLITS if it exists, otherwise from OUTPUT_SPLITS_DIR or ATAC_INPUT_SPLIT_DIR
if (exists("INPUT_SEURAT_SPLITS") &&
    nzchar(INPUT_SEURAT_SPLITS) &&
    file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  seurat_obj_file <- path.expand(INPUT_SEURAT_SPLITS)
} else if (exists("ATAC_INPUT_SPLIT_DIR")) {
  seurat_obj_file <- file.path(path.expand(ATAC_INPUT_SPLIT_DIR),
                               paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))
} else if (exists("OUTPUT_SPLITS_DIR")) {
  seurat_obj_file <- file.path(path.expand(OUTPUT_SPLITS_DIR),
                               paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))
} else {
  stop("Genome-wide ATAC binning requires INPUT_SEURAT_SPLITS or OUTPUT_SPLITS_DIR.")
}
if (!file.exists(seurat_obj_file)) {
  stop(sprintf("Split Seurat object not found: %s", seurat_obj_file))
}

# Settings as typed values; zero-bin filter scope must be train or all
bin_size_bp <- as.integer(ATAC_BIN_SIZE_BP)
process_n <- as.integer(ATAC_BIN_PROCESS_N)
count_all_cells_at_once <- isTRUE(ATAC_BIN_COUNT_ALL_CELLS_AT_ONCE)
validate_fragments <- isTRUE(ATAC_BIN_VALIDATE_FRAGMENTS)
keep_zero_bins <- isTRUE(ATAC_BIN_KEEP_ZERO_BINS)
zero_filter_scope <- tolower(trimws(as.character(ATAC_BIN_ZERO_FILTER_SCOPE)[1]))
standard_only <- isTRUE(ATAC_BIN_STANDARD_CHROMS_ONLY)

if (!zero_filter_scope %in% c("train", "all")) {
  stop("ATAC_BIN_ZERO_FILTER_SCOPE must be one of: 'train', 'all'")
}

# Step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 020b: Genome-wide ATAC binning (dense workflow)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Input Seurat splits:  %s\n", seurat_obj_file))
cat(sprintf("Output dir:           %s\n", ATAC_BIN_GENOME_OUTPUT_DIR))
cat(sprintf("ATAC feature arm:     %s\n", ATAC_BIN_LABEL))
cat(sprintf("Bin size:             %d bp\n", bin_size_bp))
cat(sprintf("Standard chroms only: %s\n", if (standard_only) "TRUE" else "FALSE"))
cat(sprintf("Keep zero bins:       %s\n", if (keep_zero_bins) "TRUE" else "FALSE"))
cat(sprintf("Zero-bin filter:      %s\n",
            if (keep_zero_bins) "disabled"
            else if (zero_filter_scope == "train") "train only"
            else "all splits"))
cat(sprintf("Count all cells once: %s\n", if (count_all_cells_at_once) "TRUE" else "FALSE"))
cat(sprintf("Validate fragments:   %s\n", if (validate_fragments) "TRUE" else "FALSE"))
cat(sprintf("Fragment chunk size:  %d\n\n", process_n))

# Split Seurat object; must have an ATAC assay and split labels
seurat_obj <- readRDS(seurat_obj_file)

if (!"ATAC" %in% names(seurat_obj@assays)) {
  stop("ATAC assay not found in the split Seurat object.")
}
if (!"data_split" %in% colnames(seurat_obj@meta.data)) {
  stop("data_split column not found in the Seurat object metadata.")
}

# Cells of each split; error if a split is empty
split_cells <- list(
  train = colnames(seurat_obj)[seurat_obj$data_split == "train"],
  validation = colnames(seurat_obj)[seurat_obj$data_split == "validation"],
  test = colnames(seurat_obj)[seurat_obj$data_split == "test"]
)

for (split_name in names(split_cells)) {
  n_cells <- length(split_cells[[split_name]])
  cat(sprintf("  %s cells: %d\n", split_name, n_cells))
  if (n_cells == 0) {
    stop(sprintf("No cells found for split: %s", split_name))
  }
}

# Genome of the config; fixed-width bins over its chromosomes
bsgenome <- get_bsgenome_from_config_fallback()
bin_ranges_all <- make_genome_fixed_bins(
  bsgenome = bsgenome,
  bin_size_bp = bin_size_bp,
  standard_only = standard_only
)

if (length(bin_ranges_all) == 0) {
  stop("No genome-wide bins were created for the dense workflow.")
}

cat(sprintf(
  "\nCreated %d genome-wide bins before zero filtering\n",
  length(bin_ranges_all)
))

# Fragment objects for counting (INPUT_FRAGMENTS if set)
fragment_path <- if (exists("INPUT_FRAGMENTS")) INPUT_FRAGMENTS else ""
fragment_objects <- resolve_fragment_objects_for_bins(
  seurat_obj = seurat_obj,
  fragment_path = fragment_path,
  validate_fragments = validate_fragments
)

# Bin counts from fragments: all cells at once, then split by columns
if (count_all_cells_at_once) {
  all_cells <- unname(unlist(split_cells, use.names = FALSE))
  cat(sprintf("\nCounting genome-wide bins from fragments for all cells (%d total)...\n",
              length(all_cells)))

  raw_counts_all <- count_feature_matrix_from_fragments(
    fragment_objects = fragment_objects,
    feature_ranges = bin_ranges_all,
    cells = all_cells,
    process_n = process_n,
    verbose = TRUE
  )
  raw_counts_all <- raw_counts_all[, all_cells, drop = FALSE]

  raw_counts_by_split <- lapply(names(split_cells), function(split_name) {
    cells <- split_cells[[split_name]]
    cat(sprintf("  Materialising split matrix for %s (%d cells)\n",
                split_name, length(cells)))
    raw_counts_all[, cells, drop = FALSE]
  })
  names(raw_counts_by_split) <- names(split_cells)
  rm(raw_counts_all)
  invisible(gc())
} else {
  # Otherwise counted per split
  raw_counts_by_split <- lapply(names(split_cells), function(split_name) {
    cells <- split_cells[[split_name]]
    cat(sprintf("\nCounting genome-wide bins from fragments for %s (%d cells)...\n",
                split_name, length(cells)))
    counts <- count_feature_matrix_from_fragments(
      fragment_objects = fragment_objects,
      feature_ranges = bin_ranges_all,
      cells = cells,
      process_n = process_n,
      verbose = TRUE
    )
    counts[, cells, drop = FALSE]
  })
  names(raw_counts_by_split) <- names(split_cells)
}

# Bins with zero counts dropped: zero in training cells, or zero in all splits
retained_bin_ranges <- bin_ranges_all
if (!keep_zero_bins) {
  if (zero_filter_scope == "train") {
    keep_idx <- which(Matrix::rowSums(raw_counts_by_split$train) > 0)
  } else {
    total_counts <- Reduce(`+`, lapply(raw_counts_by_split, Matrix::rowSums))
    keep_idx <- which(total_counts > 0)
  }

  if (length(keep_idx) == 0) {
    stop(sprintf(
      "All genome-wide bins have zero counts under zero-filter scope '%s'.",
      zero_filter_scope
    ))
  }

  retained_bin_ranges <- bin_ranges_all[keep_idx]
  raw_counts_by_split <- lapply(raw_counts_by_split, function(m) {
    m[keep_idx, , drop = FALSE]
  })

  cat(sprintf("Retained %d non-zero bins after %s filtering\n",
              length(retained_bin_ranges),
              if (zero_filter_scope == "train") "training-only" else "all-split"))
}

# Bin names as row names of each sparse matrix
retained_bin_names <- get_feature_range_names_safe(retained_bin_ranges)
if (is.null(retained_bin_names) || anyNA(retained_bin_names)) {
  stop("Retained genome-wide bins must have non-missing feature names.")
}
raw_counts_by_split <- lapply(raw_counts_by_split, function(m) {
  m <- ensure_dgCMatrix(m)
  set_matrix_rownames_safe(m, retained_bin_names)
})

# Settings, counts and bin ranges of the bundle
bin_metadata <- list(
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  genome = if (exists("GENOME")) GENOME else NA_character_,
  standard_chroms_only = standard_only,
  keep_zero_bins = keep_zero_bins,
  zero_filter_scope = zero_filter_scope,
  process_n = process_n,
  count_all_cells_at_once = count_all_cells_at_once,
  validate_fragments = validate_fragments,
  source_seurat_file = seurat_obj_file,
  n_total_bins_before_filter = length(bin_ranges_all),
  n_retained_bins = length(retained_bin_ranges),
  split_cell_counts = vapply(split_cells, length, integer(1)),
  bin_ranges = retained_bin_ranges,
  created_at = Sys.time()
)

# Bundle saved: genome_bin_metadata.rds and raw_counts_<split>.rds
save_genome_bin_count_bundle(
  output_dir = ATAC_BIN_GENOME_OUTPUT_DIR,
  counts_by_split = raw_counts_by_split,
  metadata = bin_metadata
)

# Files written
cat("\n[OK] Saved genome-wide dense bin bundle\n")
cat(sprintf("  Metadata:          %s\n",
            file.path(ATAC_BIN_GENOME_OUTPUT_DIR, "genome_bin_metadata.rds")))
for (split_name in names(raw_counts_by_split)) {
  cat(sprintf("  Raw counts (%s):   %s\n",
              split_name,
              file.path(ATAC_BIN_GENOME_OUTPUT_DIR,
                        paste0("raw_counts_", split_name, ".rds"))))
}

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Genome-wide ATAC binning complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Saved outputs under: %s\n", ATAC_BIN_GENOME_OUTPUT_DIR))
