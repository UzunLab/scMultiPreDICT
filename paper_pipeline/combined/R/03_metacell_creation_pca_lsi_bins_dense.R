# ============================================================================
# Step 03: Combined metacell creation from standalone genome-wide ATAC bins
# ============================================================================
# Purpose: keep the RNA branch of the combined pipeline unchanged while
# replacing peak-based ATAC smoothing with a genome-wide bin-native ATAC
# representation. This step consumes the raw genome-wide bin count bundle
# created by 03_genome_binning_bins_dense.R, fits RNA PCA and ATAC LSI on
# training cells only, and builds split-specific kNN smoothing matrices for
# downstream combined feature extraction.
#
# APPROACH
# - Load the saved genome-wide fixed-width ATAC bin count bundle instead of
#   recounting fragments in this script.
# - Select variable bins from TRAINING cells only for ATAC LSI.
# - Fit RNA PCA and bin-based ATAC LSI on TRAIN only.
# - Smooth each modality in its own space: ATAC bins over z-scored bin-LSI neighbours; the RNA target
#   and RNA predictors are read from the peak combined per-modality metacells (RNA-PC neighbours),
#   so they are identical to the peak combined and RNA-only arms.
# - Project validation/test into the training PCA/LSI spaces.
# - Build kNN smoothing matrices within each split, never across splits.
# - Keep the full genome-wide bin universe available for Step 050b, where bins
#   overlapping each target-gene TSS window are extracted on demand.
#
# NORMALIZATION
# - RNA predictors/targets: raw counts -> kNN smooth -> CPM -> log1p.
# - ATAC predictors: raw genome-wide bin counts -> kNN smooth -> CPM -> log1p,
#   computed on demand during feature extraction to avoid storing a full
#   genome-wide normalized bin matrix.
# - TF-IDF is used ONLY inside build_bin_lsi_fit() for the ATAC LSI embedding;
#   it is not used as the final ATAC predictor signal.
#
# OUTPUTS (saved to ATAC_BIN_METACELL_OUTPUT_DIR)
# - train_transforms.rds
# - smoothed_train.rds / smoothed_validation.rds / smoothed_test.rds
# - bin_metadata.rds
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
  library(RANN)
})

# irlba is needed for the RNA PCA
if (!requireNamespace("irlba", quietly = TRUE)) {
  stop("Package 'irlba' is required. Install it before running the combined dense bin metacell script.")
}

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

# Defaults for settings the config does not set (bin size, window, variable-bin cutoff, LSI dims, k, seed, chunk size)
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
                       else if (exists("LSI_DIMS"))  LSI_DIMS
                       else if (exists("PCA_DIMS"))  PCA_DIMS
                       else                          30L
}
if (!exists("ATAC_BIN_K_NEIGHBORS")) {
  ATAC_BIN_K_NEIGHBORS <- if (exists("ATAC_K_NEIGHBORS")) ATAC_K_NEIGHBORS
                          else if (exists("K_NEIGHBORS"))  K_NEIGHBORS
                          else                             20L
}
if (!exists("ATAC_BIN_RANDOM_SEED")) {
  ATAC_BIN_RANDOM_SEED <- if (exists("ATAC_RANDOM_SEED")) ATAC_RANDOM_SEED
                          else if (exists("SEED_METACELL")) SEED_METACELL
                          else                              123L
}
if (!exists("ATAC_BIN_SMOOTH_CHUNK_ROWS")) {
  ATAC_BIN_SMOOTH_CHUNK_ROWS <- 100000L
}

# Metacell folder of the config
base_metacell_dir <- if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}

# Bins are shared across k: the k<k> level is dropped from the metacell folder
resolve_bin_shared_root <- function(dir_path) {
  dir_path <- sub("/+$", "", path.expand(dir_path))
  if (grepl("^k[0-9]+$", basename(dir_path))) dirname(dir_path) else dir_path
}

# Genome-bin folder: shared one, otherwise an older one under a k<k> folder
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

# Shared bin folder, genome-bin input folder and bin metacell output folder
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

ATAC_BIN_GENOME_INPUT_DIR <- path.expand(ATAC_BIN_GENOME_INPUT_DIR)
ATAC_BIN_METACELL_OUTPUT_DIR <- path.expand(ATAC_BIN_METACELL_OUTPUT_DIR)
dir.create(ATAC_BIN_METACELL_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Split Seurat object: INPUT_SEURAT_SPLITS if it exists, otherwise from OUTPUT_SPLITS_DIR
if (exists("INPUT_SEURAT_SPLITS") &&
    nzchar(INPUT_SEURAT_SPLITS) &&
    file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  input_file <- path.expand(INPUT_SEURAT_SPLITS)
} else if (exists("OUTPUT_SPLITS_DIR")) {
  input_file <- file.path(path.expand(OUTPUT_SPLITS_DIR),
                          paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))
} else {
  stop("Combined dense bin metacell creation requires INPUT_SEURAT_SPLITS or OUTPUT_SPLITS_DIR.")
}
if (!file.exists(input_file)) {
  stop(sprintf("Combined split Seurat object not found: %s", input_file))
}

# Saved genome-wide bin counts per split, bin ranges and bin names
genome_bundle <- load_genome_bin_count_bundle(ATAC_BIN_GENOME_INPUT_DIR)
raw_counts_by_split_all <- genome_bundle$counts
bin_ranges_all <- genome_bundle$metadata$bin_ranges
bin_range_names_all <- get_feature_range_names_safe(bin_ranges_all)

# Target gene sets of the run and their files
model_gene_set <- if (exists("MODEL_GENE_SET")) MODEL_GENE_SET else "both"
use_hvg_targets <- model_gene_set %in% c("HVG", "both")
use_random_targets <- model_gene_set %in% c("Random_genes", "both")

resolved_hvg_gene_file <- resolve_target_gene_file_bin(
  "RESOLVED_HVG_GENE_FILE", "HVG_GENE_FILE", "AUTO_HVG_GENE_FILE", use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_bin(
  "RESOLVED_RANDOM_GENE_FILE", "RANDOM_GENE_FILE", "AUTO_RANDOM_GENE_FILE", use_random_targets
)

gene_sets <- resolve_target_gene_sets_bin(
  model_gene_set = model_gene_set,
  resolved_hvg_gene_file = resolved_hvg_gene_file,
  resolved_random_gene_file = resolved_random_gene_file,
  context_label = "combined dense bin metacell creation"
)
target_genes <- unique(unlist(gene_sets, use.names = FALSE))

# Settings as typed values; seed set
pca_dims <- if (exists("PCA_DIMS")) as.integer(PCA_DIMS) else 30L
lsi_dims <- as.integer(ATAC_BIN_LSI_DIMS)
k_neighbors <- as.integer(ATAC_BIN_K_NEIGHBORS)
n_variable_features <- if (exists("N_VARIABLE_FEATURES")) as.integer(N_VARIABLE_FEATURES) else 3000L
bin_size_bp <- as.integer(ATAC_BIN_SIZE_BP)
gene_window_kb <- as.integer(ATAC_BIN_GENE_WINDOW_KB)
seed <- as.integer(ATAC_BIN_RANDOM_SEED)
smooth_chunk_rows <- as.integer(ATAC_BIN_SMOOTH_CHUNK_ROWS)
set.seed(seed)

# Step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 040b: Metacell Creation (Combined genome-wide bins, PCA+LSI)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Input Seurat splits:  %s\n", input_file))
cat(sprintf("Genome bin input dir: %s\n", ATAC_BIN_GENOME_INPUT_DIR))
cat(sprintf("Metacell output dir:  %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("ATAC feature arm:     %s\n", ATAC_BIN_LABEL))
cat(sprintf("Retained bins:        %d\n", length(bin_ranges_all)))
cat(sprintf("Variable-bin cutoff:  %s\n", ATAC_BIN_MIN_CUTOFF))
cat(sprintf("RNA PCA dims:         %d\n", pca_dims))
cat(sprintf("ATAC bin LSI dims:    %d\n", lsi_dims))
cat(sprintf("k neighbors:          %d\n", k_neighbors))
cat(sprintf("ATAC smooth chunk:    %d bins\n", smooth_chunk_rows))
cat(sprintf("RNA normalisation:    raw counts -> kNN smooth -> CPM -> log1p\n"))
cat(sprintf("ATAC normalisation:   raw counts -> kNN smooth -> CPM -> log1p (genome-wide)\n"))
cat(sprintf("Smoothing:            per modality (ATAC: bin-LSI neighbours; RNA: peak combined metacells)\n"))
cat(sprintf("Target gene sets:     %s\n\n", paste(names(gene_sets), collapse = ", ")))

# Split Seurat object; must have RNA and ATAC assays and split labels
seurat_obj <- readRDS(input_file)

if (!"RNA" %in% names(seurat_obj@assays)) {
  stop("RNA assay not found in the split Seurat object.")
}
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

# Bin count columns in the cell order of the Seurat splits
for (split_name in names(split_cells)) {
  expected_cells <- split_cells[[split_name]]
  counts_cells <- colnames(raw_counts_by_split_all[[split_name]])
  if (!identical(expected_cells, counts_cells)) {
    raw_counts_by_split_all[[split_name]] <- raw_counts_by_split_all[[split_name]][, expected_cells, drop = FALSE]
  }
}

# Variable bins from training counts; error if none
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

# Ranges of the variable bins
variable_match_idx <- match(variable_bin_names, bin_range_names_all)
if (anyNA(variable_match_idx)) {
  stop("Could not align selected variable bins to genome-wide bin ranges.")
}
variable_bin_ranges <- bin_ranges_all[variable_match_idx]
names(variable_bin_ranges) <- variable_bin_names

# Variable-bin counts of each split for the LSI
raw_counts_by_split_lsi <- lapply(raw_counts_by_split_all, function(counts_matrix) {
  counts_matrix[variable_bin_names, , drop = FALSE]
})

cat(sprintf("Variable bins retained: %d\n", length(variable_bin_names)))

# Training cells with sparse RNA and ATAC counts
train_cells <- split_cells$train
seurat_train <- seurat_obj[, train_cells]
seurat_train <- ensure_sparse_assay_counts(seurat_train, "RNA")
seurat_train <- ensure_sparse_assay_counts(seurat_train, "ATAC")
DefaultAssay(seurat_train) <- "RNA"

# RNA PCA fit on training cells
cat("\nBuilding RNA PCA from training data...\n")
rna_fit <- build_rna_pca_fit(
  seurat_train,
  pca_dims = pca_dims,
  nfeatures = n_variable_features
)
rna_scores_train <- rna_fit$train_scores
rownames(rna_scores_train) <- train_cells

# Bin LSI fit on training cells (all variable bins kept: cutoff q0)
cat("Building ATAC bin LSI from training data...\n")
atac_fit <- build_bin_lsi_fit(
  counts_train = raw_counts_by_split_lsi$train,
  feature_ranges = variable_bin_ranges,
  ncomp = lsi_dims,
  min_cutoff = "q0",
  genome = if (exists("GENOME")) GENOME else NULL
)

# Bins used by the LSI fit; counts reduced to them
training_bin_names <- atac_fit$feature_names
training_bin_ranges <- atac_fit$feature_ranges
raw_counts_by_split_lsi <- lapply(raw_counts_by_split_lsi, function(counts_matrix) {
  counts_matrix[training_bin_names, , drop = FALSE]
})

cat(sprintf("Bins after LSI fitting: %d\n", length(training_bin_names)))

# Training LSI scores; z-score parameters of both reductions
atac_scores_train <- atac_fit$train_scores
rownames(atac_scores_train) <- train_cells

rna_zs <- z_fit_cols(rna_scores_train)
atac_zs <- z_fit_cols(atac_scores_train)

atac_train_z <- z_apply_cols(atac_scores_train, atac_zs$mu, atac_zs$sd)

# RNA target and RNA predictors from the peak combined per-modality metacells (RNA-PC neighbours, identical to RNA-only)
load_peak_rna_smoothing <- function(split_name, cells) {
  peak_file <- file.path(base_metacell_dir, paste0("smoothed_", split_name, ".rds"))
  if (!file.exists(peak_file)) {
    stop("Peak combined metacells not found; run the peak combined step 03 first: ", peak_file)
  }
  peak <- readRDS(peak_file)
  if (!identical(peak$smoothing, "per_modality")) {
    stop("Peak combined metacells were not smoothed per modality: ", peak_file)
  }
  if (!setequal(peak$cells, cells)) {
    stop("Cells differ between the peak and bin metacells for split: ", split_name)
  }
  list(rna_log1p = peak$rna_log1p[, cells, drop = FALSE], rna_lib = peak$rna_lib[cells])
}

# ATAC bins smoothed over bin-LSI neighbours, as in the ATAC-only bin arm
cat(sprintf("\nBuilding ATAC k-NN smoothing matrix (k=%d) for training...\n", k_neighbors))
A_smooth_train <- build_knn_smooth(
  scores = atac_train_z,
  cell_names = train_cells,
  k_smooth = k_neighbors,
  seed = seed
)

# Library size of the smoothed training bin counts (all bins; smoothed bins are computed later on demand)
train_atac_lib <- smooth_atac_library(
  feature_counts = raw_counts_by_split_all$train[, train_cells, drop = FALSE],
  A_smooth = A_smooth_train,
  chunk_rows = smooth_chunk_rows
)

# RNA of the training cells from the peak combined metacells
train_smoothed_rna <- load_peak_rna_smoothing("train", train_cells)

# Fits and settings saved as train_transforms.rds
train_transforms <- list(
  rna_fit = rna_fit,
  atac_fit = atac_fit,
  L = atac_fit$feature_loadings,
  lsi_projection = atac_fit$projection,
  training_bins = training_bin_names,
  training_bin_ranges = training_bin_ranges,
  output_bins = bin_range_names_all,
  output_bin_ranges = bin_ranges_all,
  rna_zs = rna_zs,
  atac_zs = atac_zs,
  rna_z_mu = rna_zs$mu,
  rna_z_sd = rna_zs$sd,
  atac_z_mu = atac_zs$mu,
  atac_z_sd = atac_zs$sd,
  pca_dims = pca_dims,
  lsi_dims = lsi_dims,
  k_neighbors = k_neighbors,
  n_variable_features = n_variable_features,
  bin_size_bp = bin_size_bp,
  gene_window_kb = gene_window_kb,
  atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
  rna_normalization = "smooth_cpm_log1p"
)
saveRDS(train_transforms, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "train_transforms.rds"))
cat("[OK] Saved train_transforms.rds\n")

# Training output: RNA from the peak metacells, ATAC library size and smoothing matrix (no bin matrix)
train_output <- list(
  rna_log1p = train_smoothed_rna$rna_log1p,
  rna_lib = train_smoothed_rna$rna_lib,
  atac_lib = train_atac_lib,
  atac_log1p = NULL,
  rna_pca = rna_scores_train,
  atac_lsi = atac_scores_train,
  smoothing = "per_modality",
  A_smooth = A_smooth_train,
  cells = train_cells,
  split_name = "train",
  processing_seed = seed,
  k_smooth = k_neighbors,
  pca_dims = pca_dims,
  lsi_dims = lsi_dims,
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
  rna_normalization = "smooth_cpm_log1p"
)
saveRDS(train_output, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "smoothed_train.rds"))
cat("[OK] Saved smoothed_train.rds\n")

for (split_name in c("validation", "test")) {
  cat(sprintf("\nProjecting and smoothing %s bins...\n", split_name))

  # Cells of the split; normalized sparse RNA
  cells <- split_cells[[split_name]]
  seurat_split <- seurat_obj[, cells]
  seurat_split <- ensure_sparse_assay_counts(seurat_split, "RNA")
  DefaultAssay(seurat_split) <- "RNA"
  seurat_split <- Seurat::NormalizeData(seurat_split, verbose = FALSE)

  # RNA PCs and bin LSI scores of the split projected with the training fits; LSI z-scored
  rna_scores_split <- project_rna_pca(seurat_split, rna_fit)
  rownames(rna_scores_split) <- cells

  split_counts_lsi <- raw_counts_by_split_lsi[[split_name]][training_bin_names, cells, drop = FALSE]
  atac_scores_split <- project_bin_lsi_from_counts(split_counts_lsi, atac_fit)
  rownames(atac_scores_split) <- cells

  atac_split_z <- z_apply_cols(atac_scores_split, atac_zs$mu, atac_zs$sd)

  # ATAC bins smoothed over bin-LSI neighbours of this split
  A_smooth_split <- build_knn_smooth(
    scores = atac_split_z,
    cell_names = cells,
    k_smooth = k_neighbors,
    seed = seed
  )

  # Library size of the smoothed bin counts of the split
  split_atac_lib <- smooth_atac_library(
    feature_counts = raw_counts_by_split_all[[split_name]][, cells, drop = FALSE],
    A_smooth = A_smooth_split,
    chunk_rows = smooth_chunk_rows
  )

  # RNA of the split from the peak combined metacells
  split_smoothed_rna <- load_peak_rna_smoothing(split_name, cells)

  # Split output saved as smoothed_<split>.rds
  split_output <- list(
    rna_log1p = split_smoothed_rna$rna_log1p,
    rna_lib = split_smoothed_rna$rna_lib,
    atac_lib = split_atac_lib,
    atac_log1p = NULL,
    rna_pca = rna_scores_split,
    atac_lsi = atac_scores_split,
    smoothing = "per_modality",
    A_smooth = A_smooth_split,
    cells = cells,
    split_name = split_name,
    processing_seed = seed,
    k_smooth = k_neighbors,
    pca_dims = pca_dims,
    lsi_dims = lsi_dims,
    atac_feature_type = ATAC_BIN_LABEL,
    bin_size_bp = bin_size_bp,
    atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
    rna_normalization = "smooth_cpm_log1p"
  )

  saveRDS(
    split_output,
    file.path(ATAC_BIN_METACELL_OUTPUT_DIR, paste0("smoothed_", split_name, ".rds"))
  )
  cat(sprintf("[OK] Saved smoothed_%s.rds\n", split_name))
}

# Bin settings, counts and target genes saved as bin_metadata.rds
bin_metadata <- list(
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  gene_window_kb = gene_window_kb,
  tile_mode = "genomewide_saved",
  min_cutoff = ATAC_BIN_MIN_CUTOFF,
  bin_universe = "genomewide_saved_bin_bundle",
  n_total_bins_before_filter = genome_bundle$metadata$n_total_bins_before_filter,
  n_output_bins = length(bin_ranges_all),
  n_variable_bins = length(training_bin_names),
  bin_ranges = bin_ranges_all,
  target_genes = target_genes,
  gene_sets = gene_sets,
  source_seurat_file = input_file,
  counts_input_dir = ATAC_BIN_GENOME_INPUT_DIR,
  atac_normalization = "smooth_cpm_log1p_genomewide_on_demand",
  rna_normalization = "smooth_cpm_log1p",
  created_at = Sys.time()
)
saveRDS(bin_metadata, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "bin_metadata.rds"))
cat("[OK] Saved bin_metadata.rds\n")

# Completion banner
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Combined genome-wide dense metacell creation complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Saved outputs under: %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
