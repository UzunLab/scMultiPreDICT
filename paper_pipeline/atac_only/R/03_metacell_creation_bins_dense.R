# ============================================================================
# Step 03: Metacell creation from standalone genome-wide ATAC bins
# ============================================================================
# Purpose: consume the saved genome-wide 500 bp bin counts, fit LSI on the
# training split only, build split-specific kNN smoothing matrices, smooth the
# full genome-wide ATAC matrix per split, and save the metacell state needed
# for downstream gene-specific feature extraction.
# ============================================================================

# Load the packages
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
  library(RANN)
})

# Return the folder of this script, whether sourced or run with Rscript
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

# Use SCMULTIPREDICT_CONFIG if set, else config_template.R next to this script
env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) config_path <- "config_template.R"
}
# Stop if the config file is missing
if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Load the genome annotation packages named in the config
if (exists("load_annotation_packages", inherits = TRUE) &&
    is.function(get("load_annotation_packages", inherits = TRUE))) {
  load_annotation_packages()
}

# Load the shared helpers (gene annotation, LSI, binning)
for (shared_helper in c("gene_annotation_utils.R", "atac_lsi_utils.R", "binning_utils.R")) {
  source(file.path(script_dir, "..", "..", "shared", "R", shared_helper))
}

# Create the output folders defined in the config
if (exists("create_output_directories", inherits = TRUE) &&
    is.function(get("create_output_directories", inherits = TRUE))) {
  create_output_directories()
}

# Defaults for the bin settings when the config does not set them
if (!exists("ATAC_BIN_SIZE_BP")) ATAC_BIN_SIZE_BP <- 500L
if (!exists("ATAC_BIN_LABEL")) {
  ATAC_BIN_LABEL <- sprintf("bins_%dbp_genomewide", as.integer(ATAC_BIN_SIZE_BP))
}
if (!exists("ATAC_BIN_GENE_WINDOW_KB")) {
  ATAC_BIN_GENE_WINDOW_KB <- if (exists("GENE_WINDOW_KB")) GENE_WINDOW_KB else 250L
}
if (!exists("ATAC_BIN_MIN_CUTOFF")) {
  ATAC_BIN_MIN_CUTOFF <- if (exists("ATAC_MIN_PEAK_QUANTILE")) ATAC_MIN_PEAK_QUANTILE else "q5"
}
if (!exists("ATAC_BIN_LSI_DIMS")) {
  ATAC_BIN_LSI_DIMS <- if (exists("ATAC_LSI_DIMS")) ATAC_LSI_DIMS
                       else if (exists("LSI_DIMS")) LSI_DIMS
                       else 30L
}
if (!exists("ATAC_BIN_K_NEIGHBORS")) {
  ATAC_BIN_K_NEIGHBORS <- if (exists("ATAC_K_NEIGHBORS")) ATAC_K_NEIGHBORS
                          else if (exists("K_NEIGHBORS")) K_NEIGHBORS
                          else 20L
}
if (!exists("ATAC_BIN_RANDOM_SEED")) {
  ATAC_BIN_RANDOM_SEED <- if (exists("ATAC_RANDOM_SEED")) ATAC_RANDOM_SEED
                          else if (exists("SEED_METACELL")) SEED_METACELL
                          else 123L
}
# Bins smoothed per chunk, to limit memory
if (!exists("ATAC_BIN_SMOOTH_CHUNK_ROWS")) ATAC_BIN_SMOOTH_CHUNK_ROWS <- 100000L

# Base metacell folder from the config
base_metacell_dir <- if (exists("ATAC_METACELL_OUTPUT_DIR")) {
  ATAC_METACELL_OUTPUT_DIR
} else if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}

# Drop a trailing k<number> folder so bins are shared across k values
resolve_bin_shared_root <- function(dir_path) {
  dir_path <- sub("/+$", "", path.expand(dir_path))
  if (grepl("^k[0-9]+$", basename(dir_path))) dirname(dir_path) else dir_path
}

# Folder of the saved genome-wide bin counts; falls back to an older per-k location
resolve_existing_bin_genome_dir <- function(shared_root, bin_label) {
  shared_candidate <- file.path(shared_root, bin_label, "genome_bins")
  if (dir.exists(shared_candidate)) {
    return(shared_candidate)
  }

  legacy_candidates <- Sys.glob(file.path(shared_root, "k*", bin_label, "genome_bins"))
  legacy_candidates <- sort(unique(legacy_candidates[dir.exists(legacy_candidates)]))
  if (length(legacy_candidates) > 0) {
    return(legacy_candidates[[1]])
  }

  shared_candidate
}

# Shared bin folder, bin count input folder and metacell output folder for this bin arm
shared_bin_root <- resolve_bin_shared_root(base_metacell_dir)
if (!exists("ATAC_BIN_SHARED_DIR")) {
  ATAC_BIN_SHARED_DIR <- file.path(shared_bin_root, ATAC_BIN_LABEL)
}
if (!exists("ATAC_BIN_GENOME_INPUT_DIR")) {
  ATAC_BIN_GENOME_INPUT_DIR <- resolve_existing_bin_genome_dir(shared_bin_root, ATAC_BIN_LABEL)
}
if (!exists("ATAC_BIN_METACELL_OUTPUT_DIR")) {
  ATAC_BIN_METACELL_OUTPUT_DIR <- file.path(base_metacell_dir, ATAC_BIN_LABEL, "metacells")
}

# Expand the paths and create the output folder
ATAC_BIN_GENOME_INPUT_DIR <- path.expand(ATAC_BIN_GENOME_INPUT_DIR)
ATAC_BIN_METACELL_OUTPUT_DIR <- path.expand(ATAC_BIN_METACELL_OUTPUT_DIR)
dir.create(ATAC_BIN_METACELL_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Path of the split Seurat object: INPUT_SEURAT_SPLITS, else the split folder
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
  stop("Dense metacell creation requires INPUT_SEURAT_SPLITS or OUTPUT_SPLITS_DIR.")
}
# Stop if the split object is missing
if (!file.exists(seurat_obj_file)) {
  stop(sprintf("Split Seurat object not found: %s", seurat_obj_file))
}

# Load the saved genome-wide bin counts per split and their genomic ranges
genome_bundle <- load_genome_bin_count_bundle(ATAC_BIN_GENOME_INPUT_DIR)
raw_counts_by_split_all <- genome_bundle$counts
bin_ranges_all <- genome_bundle$metadata$bin_ranges
bin_range_names_all <- get_feature_range_names_safe(bin_ranges_all)

# Step parameters as integers
k_neighbors <- as.integer(ATAC_BIN_K_NEIGHBORS)
lsi_dims <- as.integer(ATAC_BIN_LSI_DIMS)
bin_size_bp <- as.integer(ATAC_BIN_SIZE_BP)
gene_window_kb <- as.integer(ATAC_BIN_GENE_WINDOW_KB)
seed <- as.integer(ATAC_BIN_RANDOM_SEED)
smooth_chunk_rows <- as.integer(ATAC_BIN_SMOOTH_CHUNK_ROWS)
set.seed(seed)

# Print the step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 030b: Metacell creation from genome-wide ATAC bins\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Genome bin input dir: %s\n", ATAC_BIN_GENOME_INPUT_DIR))
cat(sprintf("Metacell output dir:  %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("ATAC feature arm:     %s\n", ATAC_BIN_LABEL))
cat(sprintf("Retained bins:        %d\n", length(bin_ranges_all)))
cat(sprintf("Variable-bin cutoff:  %s\n", ATAC_BIN_MIN_CUTOFF))
cat(sprintf("LSI dims:             %d\n", lsi_dims))
cat(sprintf("k neighbors:          %d\n", k_neighbors))
cat(sprintf("ATAC smooth chunk:    %d bins\n", smooth_chunk_rows))
cat(sprintf("RNA normalisation:    raw counts -> kNN smooth -> CPM -> log1p\n"))
cat(sprintf("ATAC normalisation:   raw counts -> kNN smooth -> CPM -> log1p (genome-wide)\n\n"))

# Read the split Seurat object
seurat_obj <- readRDS(seurat_obj_file)

# Stop if the ATAC or RNA assay or the split column is missing
if (!"ATAC" %in% names(seurat_obj@assays)) {
  stop("ATAC assay not found in the split Seurat object.")
}
if (!"RNA" %in% names(seurat_obj@assays)) {
  stop("RNA assay not found in the split Seurat object.")
}
if (!"data_split" %in% colnames(seurat_obj@meta.data)) {
  stop("data_split column not found in the Seurat object metadata.")
}

# Cell barcodes per split
split_cells <- list(
  train = colnames(seurat_obj)[seurat_obj$data_split == "train"],
  validation = colnames(seurat_obj)[seurat_obj$data_split == "validation"],
  test = colnames(seurat_obj)[seurat_obj$data_split == "test"]
)

# Print cells per split; stop if a split is empty
for (split_name in names(split_cells)) {
  n_cells <- length(split_cells[[split_name]])
  cat(sprintf("  %s cells: %d\n", split_name, n_cells))
  if (n_cells == 0) {
    stop(sprintf("No cells found for split: %s", split_name))
  }
}

# Order the bin count columns as the split cells
for (split_name in names(split_cells)) {
  expected_cells <- split_cells[[split_name]]
  counts_cells <- colnames(raw_counts_by_split_all[[split_name]])
  if (!identical(expected_cells, counts_cells)) {
    raw_counts_by_split_all[[split_name]] <- raw_counts_by_split_all[[split_name]][, expected_cells, drop = FALSE]
  }
}

# Select variable bins on the training cells only
cat("\nSelecting variable bins from training only...\n")
variable_bin_names <- select_variable_bins_from_counts(
  counts_train = raw_counts_by_split_all$train,
  feature_ranges = bin_ranges_all,
  genome = if (exists("GENOME")) GENOME else NULL,
  min_cutoff = ATAC_BIN_MIN_CUTOFF
)
if (length(variable_bin_names) == 0) {
  stop("No variable bins were identified from the training split.")
}

# Genomic ranges of the variable bins
variable_match_idx <- match(variable_bin_names, bin_range_names_all)
if (anyNA(variable_match_idx)) {
  stop("Could not align selected variable bins to genome-wide bin ranges.")
}
variable_bin_ranges <- bin_ranges_all[variable_match_idx]
names(variable_bin_ranges) <- variable_bin_names

# Keep the variable bins for LSI
raw_counts_by_split_lsi <- lapply(raw_counts_by_split_all, function(m) {
  m[variable_bin_names, , drop = FALSE]
})

cat(sprintf("Variable bins retained: %d\n", length(variable_bin_names)))

# Fit TF-IDF + LSI on the training cells
cat("\nFitting training LSI on genome-wide binned ATAC counts...\n")
atac_fit <- build_bin_lsi_fit(
  counts_train = raw_counts_by_split_lsi$train,
  feature_ranges = variable_bin_ranges,
  ncomp = lsi_dims,
  min_cutoff = "q0",
  genome = if (exists("GENOME")) GENOME else NULL
)

# Bins and ranges kept by the LSI fit
training_bin_names <- atac_fit$feature_names
training_bin_ranges <- atac_fit$feature_ranges

# Keep only those bins for projecting the other splits
raw_counts_by_split_lsi <- lapply(raw_counts_by_split_lsi, function(m) {
  m[training_bin_names, , drop = FALSE]
})

cat(sprintf("Bins after LSI fitting: %d\n", length(training_bin_names)))

# Z-score the training LSI scores with training means and SDs
lsi_train <- atac_fit$train_scores
rownames(lsi_train) <- split_cells$train
z_params <- z_fit_cols(lsi_train)
atac_train_z <- z_apply_cols(lsi_train, z_params$mu, z_params$sd)

# k-NN smoothing matrix of the training cells in z-scored LSI space
cat(sprintf("\nBuilding k-NN smoothing matrix (k=%d) for training...\n", k_neighbors))
A_smooth_train <- build_knn_smooth(
  scores = atac_train_z,
  cell_names = split_cells$train,
  k_smooth = k_neighbors,
  seed = seed
)

# Library sizes of the smoothed genome-wide ATAC counts, computed in chunks
train_atac_lib <- smooth_atac_library(
  feature_counts = raw_counts_by_split_all$train[, split_cells$train, drop = FALSE],
  A_smooth = A_smooth_train,
  chunk_rows = smooth_chunk_rows
)

# Smooth the training RNA counts with the same matrix, then CPM and log1p
rna_counts_train <- GetAssayData(seurat_obj[, split_cells$train],
                                 assay = "RNA", layer = "counts")
rna_counts_train <- ensure_dgCMatrix(rna_counts_train)
train_smoothed_rna <- smooth_rna_features(rna_counts_train, A_smooth_train)

# Training quantities reused for projection and feature extraction
train_transforms <- list(
  L = atac_fit$feature_loadings,
  lsi_projection = atac_fit$projection,
  training_bins = training_bin_names,
  training_bin_ranges = training_bin_ranges,
  output_bins = bin_range_names_all,
  output_bin_ranges = bin_ranges_all,
  z_mu = z_params$mu,
  z_sd = z_params$sd,
  lsi_dims = lsi_dims,
  k_neighbors = k_neighbors,
  bin_size_bp = bin_size_bp,
  gene_window_kb = gene_window_kb,
  atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
  rna_normalization = "smooth_cpm_log1p"
)
saveRDS(train_transforms, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "train_transforms.rds"))
cat("[OK] Saved train_transforms.rds\n")

# Training state: ATAC is smoothed later per gene, so only library sizes and the smoothing matrix are stored
train_output <- list(
  atac_log1p = NULL,
  atac_lib = train_atac_lib,
  atac_lsi = lsi_train,
  A_smooth = A_smooth_train,
  rna_log1p = train_smoothed_rna$rna_log1p,
  rna_lib = train_smoothed_rna$rna_lib,
  cells = split_cells$train,
  split_name = "train",
  processing_seed = seed,
  k_smooth = k_neighbors,
  lsi_dims = lsi_dims,
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
  rna_normalization = "smooth_cpm_log1p"
)
saveRDS(train_output, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "smoothed_train.rds"))
cat("[OK] Saved smoothed_train.rds\n")

# Validation and test: project into the training LSI, then smooth within the split
for (split_name in c("validation", "test")) {
  cat(sprintf("\nProjecting and building metacell state for %s bins...\n", split_name))

  # Cells and LSI bin counts of this split
  cells <- split_cells[[split_name]]
  split_counts_lsi <- raw_counts_by_split_lsi[[split_name]][training_bin_names, cells, drop = FALSE]

  # Project into the training LSI and z-score with the training values
  split_lsi <- project_bin_lsi_from_counts(split_counts_lsi, atac_fit)
  rownames(split_lsi) <- cells
  split_lsi_z <- z_apply_cols(split_lsi, z_params$mu, z_params$sd)

  # k-NN smoothing matrix within this split
  A_smooth_split <- build_knn_smooth(
    scores = split_lsi_z,
    cell_names = cells,
    k_smooth = k_neighbors,
    seed = seed
  )

  # Library sizes of the smoothed genome-wide ATAC counts
  split_atac_lib <- smooth_atac_library(
    feature_counts = raw_counts_by_split_all[[split_name]][, cells, drop = FALSE],
    A_smooth = A_smooth_split,
    chunk_rows = smooth_chunk_rows
  )

  # Smooth the RNA counts with the split's matrix
  rna_counts_split <- GetAssayData(seurat_obj[, cells], assay = "RNA", layer = "counts")
  rna_counts_split <- ensure_dgCMatrix(rna_counts_split)
  split_smoothed_rna <- smooth_rna_features(rna_counts_split, A_smooth_split)

  # State of this split, in the same format as training
  split_output <- list(
    atac_log1p = NULL,
    atac_lib = split_atac_lib,
    atac_lsi = split_lsi,
    A_smooth = A_smooth_split,
    rna_log1p = split_smoothed_rna$rna_log1p,
    rna_lib = split_smoothed_rna$rna_lib,
    cells = cells,
    split_name = split_name,
    processing_seed = seed,
    k_smooth = k_neighbors,
    lsi_dims = lsi_dims,
    atac_feature_type = ATAC_BIN_LABEL,
    bin_size_bp = bin_size_bp,
    atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
    rna_normalization = "smooth_cpm_log1p"
  )

  # Save the split state
  saveRDS(
    split_output,
    file.path(ATAC_BIN_METACELL_OUTPUT_DIR, paste0("smoothed_", split_name, ".rds"))
  )
  cat(sprintf("[OK] Saved smoothed_%s.rds\n", split_name))
}

# Bin arm description saved next to the metacells
bin_metadata <- list(
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  gene_window_kb = gene_window_kb,
  min_cutoff = ATAC_BIN_MIN_CUTOFF,
  bin_universe = "genomewide_saved_bin_bundle",
  n_total_bins_before_filter = genome_bundle$metadata$n_total_bins_before_filter,
  n_output_bins = length(bin_ranges_all),
  n_variable_bins = length(training_bin_names),
  bin_ranges = bin_ranges_all,
  source_seurat_file = seurat_obj_file,
  counts_input_dir = ATAC_BIN_GENOME_INPUT_DIR,
  atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
  rna_normalization = "smooth_cpm_log1p",
  created_at = Sys.time()
)
saveRDS(bin_metadata, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "bin_metadata.rds"))
cat("[OK] Saved bin_metadata.rds\n")

# Print the completion banner
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Genome-wide dense metacell creation complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Saved outputs under: %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
