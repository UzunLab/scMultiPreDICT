# ============================================================================
# Step 04: Combined gene-specific feature extraction using genome-wide ATAC bins
# ============================================================================
# Purpose: build combined predictors where the ATAC modality is represented by
# precomputed genome-wide fixed-width bins. Gene-specific features are extracted
# from bins overlapping each target-gene TSS window, while the RNA HVG branch
# remains the same as in the current combined peak workflow.
#
# INPUTS
# - Genome-wide dense bin metacell outputs from
#   03_metacell_creation_pca_lsi_bins_dense.R
#   RNA is already raw counts -> kNN smooth -> CPM -> log1p.
#   ATAC is either saved as atac_log1p or computed on demand from raw bins,
#   A_smooth, and genome-wide smoothed ATAC library sizes.
#
# PROCESSING PER GENE
# 1. Extract bin-level ATAC log1p signal for bins overlapping the TSS window.
# 2. Align to the common bin set across train / val / test.
# 3. Keep ATAC bin values on the log1p CPM scale; feature scaling is deferred
#    to model training so ATAC bins and RNA HVGs are transformed together.
# 4. Assign positional labels (L1, L2 ... upstream; R1, R2 ... downstream).
# 5. Append RNA HVG predictors from the smoothed RNA matrices.
# 6. Extract RNA targets directly from rna_log1p with no further transform.
#
# OUTPUTS (saved per gene set under ATAC_BIN_FEATURES_OUTPUT_DIR)
# - gene_specific_features.rds
# - gene_features_metadata.csv
# - feature_extraction_params.rds
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
})

# ----------------------------------------------------------------------------
# Load configuration
# ----------------------------------------------------------------------------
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

# ----------------------------------------------------------------------------
# Resolve bin-specific paths and thresholds
# ----------------------------------------------------------------------------
# Defaults for settings the config does not set (bin size, minimum bins per gene, RNA predictor counts)
if (!exists("ATAC_BIN_SIZE_BP")) ATAC_BIN_SIZE_BP <- 500L
if (!exists("ATAC_BIN_LABEL")) {
  ATAC_BIN_LABEL <- sprintf("bins_%dbp_genomewide", as.integer(ATAC_BIN_SIZE_BP))
}
if (!exists("ATAC_FEATURES_MIN_BINS_PER_GENE")) {
  ATAC_FEATURES_MIN_BINS_PER_GENE <-
    if (exists("MIN_BINS_PER_GENE"))                      MIN_BINS_PER_GENE
    else if (exists("ATAC_FEATURES_MIN_PEAKS_PER_GENE")) ATAC_FEATURES_MIN_PEAKS_PER_GENE
    else if (exists("MIN_PEAKS_PER_GENE"))               MIN_PEAKS_PER_GENE
    else                                                 1L
}
if (!exists("ATAC_FEATURES_N_HVG_FEATURES")) {
  ATAC_FEATURES_N_HVG_FEATURES <- if (exists("N_HVG_FEATURES")) N_HVG_FEATURES else 1000L
}
if (!exists("ATAC_FEATURES_HVG_SELECTION_NFEATURES")) {
  ATAC_FEATURES_HVG_SELECTION_NFEATURES <- if (exists("N_VARIABLE_FEATURES")) N_VARIABLE_FEATURES else 3000L
}

# Metacell and feature folders of the config
base_metacell_dir <- if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}
base_features_dir <- if (exists("OUTPUT_FEATURES_DIR")) {
  OUTPUT_FEATURES_DIR
} else {
  file.path(".", "features")
}

# Bin metacell input and bin feature output folders
if (!exists("ATAC_BIN_METACELL_INPUT_DIR")) {
  ATAC_BIN_METACELL_INPUT_DIR <- file.path(base_metacell_dir, ATAC_BIN_LABEL)
}
if (!exists("ATAC_BIN_FEATURES_OUTPUT_DIR")) {
  ATAC_BIN_FEATURES_OUTPUT_DIR <- file.path(base_features_dir, ATAC_BIN_LABEL)
}

ATAC_BIN_METACELL_INPUT_DIR <- path.expand(ATAC_BIN_METACELL_INPUT_DIR)
ATAC_BIN_FEATURES_OUTPUT_DIR <- path.expand(ATAC_BIN_FEATURES_OUTPUT_DIR)
dir.create(ATAC_BIN_FEATURES_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# First value unless NULL
`%||%` <- function(a, b) if (!is.null(a)) a else b

# ----------------------------------------------------------------------------
# Load the combined bin bundle and determine RNA HVG feature predictors
# ----------------------------------------------------------------------------
# Bin metacell outputs of all splits; error if they hold no RNA
bundle <- load_bin_metacell_bundle(ATAC_BIN_METACELL_INPUT_DIR)
if (is.null(bundle$train$rna_log1p)) {
  stop("Dense bin metacell outputs do not contain RNA data. Re-run 03_metacell_creation_pca_lsi_bins_dense.R.")
}

# ATAC values are computed on demand when the bundle stores no bin matrix
needs_on_demand_atac <- any(!vapply(
  bundle[c("train", "validation", "test")],
  function(split_bundle) !is.null(split_bundle$atac_log1p),
  logical(1)
))
raw_counts_by_split_all <- NULL

# Raw genome-wide bin counts for on-demand ATAC values (folder from the bundle or the config)
if (needs_on_demand_atac) {
  counts_input_dir <- normalize_optional_path_bin(bundle$metadata$counts_input_dir %||% "")
  if (!nzchar(counts_input_dir) && exists("ATAC_BIN_GENOME_INPUT_DIR")) {
    counts_input_dir <- path.expand(ATAC_BIN_GENOME_INPUT_DIR)
  }
  if (!nzchar(counts_input_dir) || !dir.exists(counts_input_dir)) {
    stop(
      "This metacell bundle stores ATAC values for on-demand extraction, but the raw genome-wide bin counts could not be found. ",
      "Expected counts_input_dir in bin_metadata.rds or ATAC_BIN_GENOME_INPUT_DIR in the config."
    )
  }

  genome_bundle <- load_genome_bin_count_bundle(counts_input_dir)
  raw_counts_by_split_all <- genome_bundle$counts
  cat(sprintf(
    "ATAC values will be extracted on demand from genome-wide smooth CPM/log1p; raw bin counts loaded from: %s\n",
    counts_input_dir
  ))
}

# Bin ranges, gene sets, window and bin size from the bundle; thresholds from the config
feature_ranges <- bundle$metadata$bin_ranges
gene_sets <- bundle$metadata$gene_sets
gene_window_kb <- as.integer(bundle$metadata$gene_window_kb)
bin_size_bp <- as.integer(bundle$metadata$bin_size_bp)
min_bins_per_gene <- as.integer(ATAC_FEATURES_MIN_BINS_PER_GENE)
n_hvg_features <- as.integer(ATAC_FEATURES_N_HVG_FEATURES)
hvg_selection_nfeatures <- as.integer(ATAC_FEATURES_HVG_SELECTION_NFEATURES)

# Split Seurat object: INPUT_SEURAT_SPLITS if it exists, otherwise from OUTPUT_SPLITS_DIR
if (exists("INPUT_SEURAT_SPLITS") &&
    nzchar(INPUT_SEURAT_SPLITS) &&
    file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  seurat_file <- path.expand(INPUT_SEURAT_SPLITS)
} else if (exists("OUTPUT_SPLITS_DIR")) {
  seurat_file <- file.path(path.expand(OUTPUT_SPLITS_DIR),
                           paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))
} else {
  stop("Combined bin feature extraction requires INPUT_SEURAT_SPLITS or OUTPUT_SPLITS_DIR.")
}
if (!file.exists(seurat_file)) {
  stop(sprintf("Combined split Seurat object not found: %s", seurat_file))
}

# Split Seurat object; must have an RNA assay and split labels
seurat_obj <- readRDS(seurat_file)
if (!"RNA" %in% names(seurat_obj@assays)) {
  stop("RNA assay not found in the split Seurat object.")
}
if (!"data_split" %in% colnames(seurat_obj@meta.data)) {
  stop("data_split column not found in the Seurat object metadata.")
}

# Training cells; error if none
train_cells <- colnames(seurat_obj)[seurat_obj$data_split == "train"]
if (length(train_cells) == 0) {
  stop("No training cells found in the split Seurat object.")
}

# Training HVGs (vst); the top n_hvg_features are the RNA predictors
seurat_train <- seurat_obj[, train_cells]
DefaultAssay(seurat_train) <- "RNA"
seurat_train <- FindVariableFeatures(
  seurat_train,
  selection.method = "vst",
  nfeatures = hvg_selection_nfeatures,
  verbose = FALSE
)
top_hvg_features <- head(
  VariableFeatures(seurat_train),
  min(n_hvg_features, length(VariableFeatures(seurat_train)))
)

# RNA predictor matrix (cells x genes) of one split, target excluded; NULL if none
extract_hvg_features <- function(gene_name, hvg_list, split_bundle) {
  hvg_features <- setdiff(hvg_list, gene_name)
  hvg_features <- intersect(hvg_features, rownames(split_bundle$rna_log1p))
  if (length(hvg_features) == 0) {
    return(NULL)
  }

  hvg_matrix <- split_bundle$rna_log1p[hvg_features, split_bundle$cells, drop = FALSE]
  hvg_matrix <- t(hvg_matrix)
  colnames(hvg_matrix) <- hvg_features
  hvg_matrix
}

# Bin matrix (cells x bins) of one split: stored values, or smoothed CPM/log1p computed from raw counts
extract_atac_features <- function(feature_names, split_name, split_bundle) {
  if (!is.null(split_bundle$atac_log1p)) {
    return(extract_feature_matrix_by_name(feature_names, split_bundle))
  }

  # On-demand mode needs the raw counts, the smoothing matrix and the smoothed library sizes
  if (is.null(raw_counts_by_split_all)) {
    stop("On-demand ATAC extraction requested, but raw genome-wide bin counts were not loaded.")
  }
  if (is.null(split_bundle$A_smooth) || is.null(split_bundle$atac_lib)) {
    stop(sprintf(
      "On-demand ATAC extraction for split '%s' requires A_smooth and atac_lib in the metacell bundle.",
      split_name
    ))
  }

  raw_counts <- raw_counts_by_split_all[[split_name]]
  if (is.null(raw_counts)) {
    stop(sprintf("Raw genome-wide bin counts are missing for split '%s'.", split_name))
  }

  # Bins present in the counts; all split cells must be present
  available <- intersect(feature_names, rownames(raw_counts))
  if (length(available) == 0) return(NULL)

  cells <- split_bundle$cells
  missing_cells <- setdiff(cells, colnames(raw_counts))
  if (length(missing_cells) > 0) {
    stop(sprintf(
      "Raw genome-wide bin counts for split '%s' are missing %d metacell cells.",
      split_name, length(missing_cells)
    ))
  }

  # Smoothed log1p values of the selected bins (library sizes of the whole smoothed matrix)
  counts_subset <- raw_counts[available, cells, drop = FALSE]
  smoothed <- smooth_selected_atac_features(
    feature_counts = counts_subset,
    A_smooth = split_bundle$A_smooth,
    smoothed_lib = split_bundle$atac_lib,
    keep_counts = FALSE
  )

  mat <- t(smoothed$atac_log1p[available, cells, drop = FALSE])
  colnames(mat) <- available
  mat
}

cat("\n=== Extracting gene annotations ===\n")

# Gene annotation from the ATAC assay; otherwise from EnsDb with UCSC chromosome names
gene_annotation <- tryCatch(
  Annotation(seurat_obj[["ATAC"]]),
  error = function(e) NULL
)

if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
  cat(sprintf("Using annotation attached to ATAC assay: %d entries\n", length(gene_annotation)))
} else {
  ensdb <- get_ensdb_from_config_fallback()
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)

  if (SPECIES == "mouse") {
    seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- "UCSC"
  }

  cat(sprintf("Using EnsDb fallback annotation: %d entries\n", length(gene_annotation)))
}

# Annotation and bin ranges on the same chromosome names
harmonized <- harmonize_annotation_to_features(gene_annotation, feature_ranges)
gene_annotation <- harmonized$gene_annotation
feature_ranges <- harmonized$feature_ranges

# Step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 050b: Feature Extraction (Combined genome-wide bins)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Input dir:            %s\n", ATAC_BIN_METACELL_INPUT_DIR))
cat(sprintf("Output dir:           %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))
cat(sprintf("ATAC feature type:    %s\n", bundle$metadata$atac_feature_type))
cat(sprintf("Bin size:             %d bp\n", bin_size_bp))
cat(sprintf("TSS window:           +/- %d kb (symmetric around TSS)\n", gene_window_kb))
cat(sprintf("Minimum bins/gene:    %d\n", min_bins_per_gene))
cat(sprintf("HVG selection pool:   %d\n", hvg_selection_nfeatures))
cat(sprintf("HVG expression feats: %d\n", length(top_hvg_features)))
cat(sprintf("ATAC values:          %s\n", bundle$metadata$atac_normalization %||% "smooth_cpm_log1p"))
cat(sprintf("RNA values:           %s\n",
            bundle$metadata$rna_normalization %||% "smooth_cpm_log1p"))
cat(sprintf("Feature scaling:      None (all scaling deferred to model training)\n"))
cat(sprintf("Positional labels:    L<n> upstream / R<n> downstream of TSS\n\n"))

# ----------------------------------------------------------------------------
# Process each target gene set separately
# ----------------------------------------------------------------------------
for (set_name in names(gene_sets)) {
  cat(sprintf("\n>>> Processing gene set: %s <<<\n", set_name))
  cat(paste(rep("-", 70), collapse = ""), "\n")

  # Targets of the set; output folder
  target_genes <- gene_sets[[set_name]]
  set_output_dir <- file.path(ATAC_BIN_FEATURES_OUTPUT_DIR, set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  # Bins in each target's TSS window
  mapping_info <- build_gene_to_feature_names(
    feature_ranges = feature_ranges,
    gene_annotation = gene_annotation,
    target_genes = target_genes,
    gene_window_kb = gene_window_kb
  )

  # Genes with at least min_bins_per_gene bins kept
  gene_to_bin_names <- mapping_info$gene_to_feature_names
  valid_genes <- names(gene_to_bin_names)[lengths(gene_to_bin_names) >= min_bins_per_gene]
  gene_to_bin_names <- gene_to_bin_names[valid_genes]

  cat(sprintf("Genes with >= %d bins: %d\n", min_bins_per_gene, length(gene_to_bin_names)))

  # Features per gene; progress printed in 20 steps
  gene_features <- list()
  n_genes <- length(gene_to_bin_names)
  progress_interval <- max(1L, floor(max(1L, n_genes) / 20L))

  for (i in seq_along(gene_to_bin_names)) {
    # Bins of this gene
    gene_name <- names(gene_to_bin_names)[i]
    gene_bin_names <- gene_to_bin_names[[i]]

    if (i %% progress_interval == 0 || i == n_genes) {
      cat(sprintf("  [%d/%d] %.1f%% complete\r", i, n_genes, 100 * i / n_genes))
    }

    # Bin and RNA predictor matrices of each split; gene skipped if any is missing
    train_bins <- extract_atac_features(gene_bin_names, "train", bundle$train)
    val_bins <- extract_atac_features(gene_bin_names, "validation", bundle$validation)
    test_bins <- extract_atac_features(gene_bin_names, "test", bundle$test)

    train_hvgs <- extract_hvg_features(gene_name, top_hvg_features, bundle$train)
    val_hvgs <- extract_hvg_features(gene_name, top_hvg_features, bundle$validation)
    test_hvgs <- extract_hvg_features(gene_name, top_hvg_features, bundle$test)

    if (is.null(train_bins) || is.null(val_bins) || is.null(test_bins) ||
        is.null(train_hvgs) || is.null(val_hvgs) || is.null(test_hvgs)) {
      next
    }

    # Bins and predictors present in all splits; gene skipped if too few
    common_bins <- Reduce(intersect, list(colnames(train_bins), colnames(val_bins), colnames(test_bins)))
    common_hvgs <- Reduce(intersect, list(colnames(train_hvgs), colnames(val_hvgs), colnames(test_hvgs)))

    if (length(common_bins) < min_bins_per_gene || length(common_hvgs) == 0) {
      next
    }

    train_bins <- train_bins[, common_bins, drop = FALSE]
    val_bins <- val_bins[, common_bins, drop = FALSE]
    test_bins <- test_bins[, common_bins, drop = FALSE]

    train_hvgs <- train_hvgs[, common_hvgs, drop = FALSE]
    val_hvgs <- val_hvgs[, common_hvgs, drop = FALSE]
    test_hvgs <- test_hvgs[, common_hvgs, drop = FALSE]

    # NOTE: Scaling removed - ATAC bins kept as log1p values to match peak approach
    # Both ATAC bins and RNA HVGs are now scaled together in model training step
    # (05_linear_tree_models.R, 06_neural_network.R)

    # Target position and window for the feature metadata
    target_gene_metadata <- build_target_gene_metadata_from_mapping(
      gene_name = gene_name,
      gene_annotation_set = mapping_info$gene_annotation_set,
      gene_windows = mapping_info$gene_windows,
      gene_window_kb = gene_window_kb
    )

    # Bin labels by position relative to the TSS (L<n> upstream, R<n> downstream)
    pos_labels <- assign_tss_relative_labels(
      bin_names = common_bins,
      gene_name = gene_name,
      gene_annotation = gene_annotation,
      feature_ranges = feature_ranges,
      bin_size_bp = bin_size_bp
    )

    colnames(train_bins) <- pos_labels[common_bins]
    colnames(val_bins) <- pos_labels[common_bins]
    colnames(test_bins) <- pos_labels[common_bins]

    # Positional label to bin name map
    label_map <- data.frame(
      positional_label = pos_labels[common_bins],
      original_bin_name = common_bins,
      row.names = NULL,
      stringsAsFactors = FALSE
    )

    # Genomic metadata of each bin feature
    atac_feature_metadata <- build_atac_bin_feature_metadata(
      exported_feature_names = pos_labels[common_bins],
      original_bin_names = common_bins,
      feature_ranges = feature_ranges,
      target_metadata = target_gene_metadata
    )

    # Features: bins then RNA predictors
    train_X <- cbind(train_bins, train_hvgs)
    val_X <- cbind(val_bins, val_hvgs)
    test_X <- cbind(test_bins, test_hvgs)

    # Target values of each split; gene skipped if missing
    train_y <- extract_gene_expression_from_split(gene_name, bundle$train)
    val_y <- extract_gene_expression_from_split(gene_name, bundle$validation)
    test_y <- extract_gene_expression_from_split(gene_name, bundle$test)

    if (is.null(train_y) || is.null(val_y) || is.null(test_y)) {
      next
    }

    # Features, target values and cells of each split, with feature names and metadata
    gene_features[[gene_name]] <- list(
      gene_name = gene_name,
      atac_feature_type = bundle$metadata$atac_feature_type,
      bin_size_bp = bin_size_bp,
      n_atac_features = length(common_bins),
      n_bins = length(common_bins),
      n_peaks = length(common_bins),
      n_hvg_features = length(common_hvgs),
      n_total_features = ncol(train_X),
      atac_feature_names = pos_labels[common_bins],
      peak_names = pos_labels[common_bins],
      bin_names = common_bins,
      original_bin_names = common_bins,
      bin_label_map = label_map,
      hvg_feature_names = common_hvgs,
      target_gene_metadata = target_gene_metadata,
      atac_feature_metadata = atac_feature_metadata,
      train = list(X = train_X, y = train_y, cells = bundle$train$cells),
      validation = list(X = val_X, y = val_y, cells = bundle$validation$cells),
      test = list(X = test_X, y = test_y, cells = bundle$test$cells)
    )
  }
  cat("\n")

  # Genes that failed dropped
  gene_features <- gene_features[!vapply(gene_features, is.null, logical(1))]

  cat(sprintf("Successfully extracted features for %d genes\n", length(gene_features)))
  # Median and range of bins and total features
  if (length(gene_features) > 0) {
    bins_summary <- vapply(gene_features, function(x) x$n_bins, numeric(1))
    total_summary <- vapply(gene_features, function(x) x$n_total_features, numeric(1))
    cat(sprintf("Median bins per gene: %.0f\n", median(bins_summary)))
    cat(sprintf("Median total features per gene: %.0f\n", median(total_summary)))
    cat(sprintf("Range:                      [%d, %d]\n", min(bins_summary), max(bins_summary)))
  }

  # Features saved as gene_specific_features.rds
  saveRDS(gene_features, file.path(set_output_dir, "gene_specific_features.rds"))
  cat(sprintf("Saved: %s\n", file.path(set_output_dir, "gene_specific_features.rds")))

  if (length(gene_features) > 0) {
    # One row per gene: feature counts and cells per split
    feature_metadata <- data.frame(
      gene_name = names(gene_features),
      n_bins = vapply(gene_features, function(x) x$n_bins, numeric(1)),
      n_hvg_features = vapply(gene_features, function(x) x$n_hvg_features, numeric(1)),
      n_total_features = vapply(gene_features, function(x) x$n_total_features, numeric(1)),
      n_train_cells = vapply(gene_features, function(x) nrow(x$train$X), numeric(1)),
      n_val_cells = vapply(gene_features, function(x) nrow(x$validation$X), numeric(1)),
      n_test_cells = vapply(gene_features, function(x) nrow(x$test$X), numeric(1)),
      stringsAsFactors = FALSE
    )
    write.csv(
      feature_metadata,
      file.path(set_output_dir, "gene_features_metadata.csv"),
      row.names = FALSE
    )
    cat(sprintf("Saved metadata: %s\n", file.path(set_output_dir, "gene_features_metadata.csv")))
  }

  # Settings of this extraction saved as feature_extraction_params.rds
  saveRDS(
    list(
      gene_set = set_name,
      feature_type = "combined_bins",
      atac_feature_type = bundle$metadata$atac_feature_type,
      bin_size_bp = bin_size_bp,
      gene_window_kb = gene_window_kb,
      min_bins_per_gene = min_bins_per_gene,
      n_hvg_features = length(top_hvg_features),
      atac_normalization = bundle$metadata$atac_normalization %||% "smooth_cpm_log1p",
      rna_normalization = bundle$metadata$rna_normalization %||% "smooth_cpm_log1p",
      per_feature_scaling = "none_deferred_to_model_training",
      positional_labels = "L<n>_upstream_R<n>_downstream_of_TSS",
      n_genes_extracted = length(gene_features),
      extraction_date = Sys.time()
    ),
    file.path(set_output_dir, "feature_extraction_params.rds")
  )
  cat(sprintf("Saved parameters: %s\n", file.path(set_output_dir, "feature_extraction_params.rds")))
}

# Completion banner
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Combined genome-wide bin feature extraction complete\n")
cat("=", rep("=", 70), "\n", sep = "")
