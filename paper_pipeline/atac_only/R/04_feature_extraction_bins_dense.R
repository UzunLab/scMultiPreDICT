# ============================================================================
# Step 04: Gene-specific feature extraction from genome-wide ATAC bins
# ============================================================================
# Purpose: subset the saved genome-wide smoothed 500 bp bins to each target
# gene's +/- GENE_WINDOW_KB TSS window and write the dense per-gene feature
# objects used by models.
# ============================================================================

# Load the packages
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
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

# Default bin size and bin arm label
if (!exists("ATAC_BIN_SIZE_BP")) ATAC_BIN_SIZE_BP <- 500L
if (!exists("ATAC_BIN_LABEL")) {
  ATAC_BIN_LABEL <- sprintf("bins_%dbp_genomewide", as.integer(ATAC_BIN_SIZE_BP))
}

# Minimum bins per gene: MIN_BINS_PER_GENE, else the peak minimum, else 1
if (!exists("ATAC_FEATURES_MIN_BINS_PER_GENE")) {
  ATAC_FEATURES_MIN_BINS_PER_GENE <-
    if (exists("MIN_BINS_PER_GENE")) MIN_BINS_PER_GENE
    else if (exists("ATAC_FEATURES_MIN_PEAKS_PER_GENE")) ATAC_FEATURES_MIN_PEAKS_PER_GENE
    else if (exists("MIN_PEAKS_PER_GENE")) MIN_PEAKS_PER_GENE
    else 1L
}

# Base metacell and feature folders from the config
base_metacell_dir <- if (exists("ATAC_METACELL_OUTPUT_DIR")) {
  ATAC_METACELL_OUTPUT_DIR
} else if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}

base_features_dir <- if (exists("ATAC_FEATURES_OUTPUT_DIR")) {
  ATAC_FEATURES_OUTPUT_DIR
} else if (exists("OUTPUT_FEATURES_DIR")) {
  OUTPUT_FEATURES_DIR
} else {
  file.path(".", "features")
}

# Metacell input and feature output folders of this bin arm
if (!exists("ATAC_BIN_METACELL_INPUT_DIR")) {
  ATAC_BIN_METACELL_INPUT_DIR <- file.path(base_metacell_dir, ATAC_BIN_LABEL, "metacells")
}
if (!exists("ATAC_BIN_FEATURES_OUTPUT_DIR")) {
  ATAC_BIN_FEATURES_OUTPUT_DIR <- file.path(base_features_dir, ATAC_BIN_LABEL)
}

# Expand the paths and create the output folder
ATAC_BIN_METACELL_INPUT_DIR <- path.expand(ATAC_BIN_METACELL_INPUT_DIR)
ATAC_BIN_FEATURES_OUTPUT_DIR <- path.expand(ATAC_BIN_FEATURES_OUTPUT_DIR)
dir.create(ATAC_BIN_FEATURES_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Return a unless it is NULL, else b
`%||%` <- function(a, b) if (!is.null(a)) a else b

# Load the bin metacell state of all splits
metacell_bundle <- load_bin_metacell_bundle(ATAC_BIN_METACELL_INPUT_DIR)

# Use the matching RNA-only metacells as the response side so the dense-bin
# workflow stays comparable to the ATAC peak workflow.
if (!exists("RNA_METACELL_DIR")) {
  RNA_METACELL_DIR <- gsub("scATAC_only", "scRNA_only", BASE_OUTPUT_DIR)
}
# Expand the RNA metacell path and build the k folder name
RNA_METACELL_DIR <- normalize_optional_path_bin(RNA_METACELL_DIR)
rna_k_dir <- if (exists("K_NEIGHBORS")) paste0("k", K_NEIGHBORS) else ""

# Candidate RNA metacell folders: the path itself, its k folder, or its pca folder
input_dir_rna_candidates <- unique(Filter(
  nzchar,
  c(
    RNA_METACELL_DIR,
    file.path(RNA_METACELL_DIR, "metacells", SAMPLE_NAME, "pca", rna_k_dir),
    file.path(RNA_METACELL_DIR, "metacells", SAMPLE_NAME, "pca")
  )
))

# Return the first candidate folder that holds smoothed_train.rds
find_existing_rna_metacell_dir <- function(candidate_dirs) {
  for (candidate_dir in candidate_dirs) {
    if (file.exists(file.path(candidate_dir, "smoothed_train.rds"))) {
      return(candidate_dir)
    }
  }
  ""
}

# Stop if no candidate holds the RNA metacells
input_dir_rna <- find_existing_rna_metacell_dir(input_dir_rna_candidates)
if (!nzchar(input_dir_rna)) {
  stop(
    "RNA metacell files not found for dense ATAC-only feature extraction.
",
    "Checked:
  - ",
    paste(input_dir_rna_candidates, collapse = "
  - "),
    "
Set RNA_METACELL_DIR to either the scRNA-only processed root or the exact metacell directory."
  )
}
cat(sprintf("Using RNA metacell directory: %s
", input_dir_rna))

# Keep only the given cells in a split's ATAC state
subset_split_bundle_cells <- function(split_bundle, keep_cells) {
  original_cells <- split_bundle$cells
  keep_idx <- match(keep_cells, original_cells)

  if (!is.null(split_bundle$atac_log1p)) {
    split_bundle$atac_log1p <- split_bundle$atac_log1p[, keep_idx, drop = FALSE]
    colnames(split_bundle$atac_log1p) <- keep_cells
  }
  if (!is.null(split_bundle$atac_lib)) {
    split_bundle$atac_lib <- split_bundle$atac_lib[keep_idx]
    names(split_bundle$atac_lib) <- keep_cells
  }
  if (!is.null(split_bundle$A_smooth)) {
    split_bundle$A_smooth <- split_bundle$A_smooth[keep_idx, keep_idx, drop = FALSE]
    dimnames(split_bundle$A_smooth) <- list(keep_cells, keep_cells)
  }
  if (!is.null(split_bundle$atac_lsi) && nrow(split_bundle$atac_lsi) == length(original_cells)) {
    split_bundle$atac_lsi <- split_bundle$atac_lsi[keep_idx, , drop = FALSE]
    rownames(split_bundle$atac_lsi) <- keep_cells
  }

  split_bundle$cells <- keep_cells
  split_bundle
}

# Add the RNA-only metacell values of a split as the targets
inject_rna_only_targets <- function(split_bundle, split_rna_bundle, split_name) {
  original_cells <- split_bundle$cells
  # Cells present in both
  keep_cells <- original_cells[original_cells %in% split_rna_bundle$cells]

  if (length(keep_cells) == 0) {
    stop(sprintf(
      "No overlapping cells found between dense ATAC metacells and RNA-only metacells for split '%s'.",
      split_name
    ))
  }

  # Drop ATAC cells without RNA values
  if (length(keep_cells) != length(original_cells)) {
    cat(sprintf(
      "WARNING: %s - using %d/%d overlapping cells with RNA-only metacells
",
      split_name, length(keep_cells), length(original_cells)
    ))
    split_bundle <- subset_split_bundle_cells(split_bundle, keep_cells)
  }

  # RNA targets in the ATAC cell order
  split_bundle$rna_log1p <- split_rna_bundle$rna_log1p[, split_bundle$cells, drop = FALSE]
  if (!is.null(split_rna_bundle$rna_lib)) {
    rna_idx <- match(split_bundle$cells, split_rna_bundle$cells)
    split_bundle$rna_lib <- split_rna_bundle$rna_lib[rna_idx]
    names(split_bundle$rna_lib) <- split_bundle$cells
  }

  # Check the cell order
  stopifnot(
    identical(colnames(split_bundle$rna_log1p), split_bundle$cells),
    length(split_bundle$cells) == ncol(split_bundle$rna_log1p)
  )
  split_bundle
}

cat("Loading smoothed RNA data...
")
# Read the RNA-only metacells of each split
smoothed_train_rna <- readRDS(file.path(input_dir_rna, "smoothed_train.rds"))
smoothed_val_rna <- readRDS(file.path(input_dir_rna, "smoothed_validation.rds"))
smoothed_test_rna <- readRDS(file.path(input_dir_rna, "smoothed_test.rds"))
cat(sprintf("Train: %d cells
", length(smoothed_train_rna$cells)))
cat(sprintf("Validation: %d cells
", length(smoothed_val_rna$cells)))
cat(sprintf("Test: %d cells
", length(smoothed_test_rna$cells)))

# Add the RNA targets to each split
metacell_bundle$train <- inject_rna_only_targets(metacell_bundle$train, smoothed_train_rna, "train")
metacell_bundle$validation <- inject_rna_only_targets(metacell_bundle$validation, smoothed_val_rna, "validation")
metacell_bundle$test <- inject_rna_only_targets(metacell_bundle$test, smoothed_test_rna, "test")
metacell_bundle$metadata$rna_normalization <- "smooth_cpm_log1p (RNA-only metacells)"
metacell_bundle$metadata$rna_metacell_dir <- input_dir_rna

# TRUE when ATAC values were not stored and must be smoothed per gene
needs_on_demand_atac <- any(!vapply(
  metacell_bundle[c("train", "validation", "test")],
  function(split_bundle) !is.null(split_bundle$atac_log1p),
  logical(1)
))
raw_counts_by_split_all <- NULL

# Load the raw genome-wide bin counts for per-gene smoothing
if (needs_on_demand_atac) {
  counts_input_dir <- normalize_optional_path_bin(metacell_bundle$metadata$counts_input_dir %||% "")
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

# Bin ranges and settings saved with the metacells
feature_ranges <- metacell_bundle$metadata$bin_ranges
gene_window_kb <- as.integer(metacell_bundle$metadata$gene_window_kb)
bin_size_bp <- as.integer(metacell_bundle$metadata$bin_size_bp)
min_bins_per_gene <- as.integer(ATAC_FEATURES_MIN_BINS_PER_GENE)

# Target gene sets to build: HVG, Random_genes or both
model_gene_set <- if (exists("MODEL_GENE_SET")) MODEL_GENE_SET else "both"
use_hvg_targets <- model_gene_set %in% c("HVG", "both")
use_random_targets <- model_gene_set %in% c("Random_genes", "both")

# Paths of the HVG and random target gene files
resolved_hvg_gene_file <- resolve_target_gene_file_bin(
  "RESOLVED_HVG_GENE_FILE", "HVG_GENE_FILE", "AUTO_HVG_GENE_FILE", use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_bin(
  "RESOLVED_RANDOM_GENE_FILE", "RANDOM_GENE_FILE", "AUTO_RANDOM_GENE_FILE", use_random_targets
)

# Read the target gene sets
gene_sets <- resolve_target_gene_sets_bin(
  model_gene_set = model_gene_set,
  resolved_hvg_gene_file = resolved_hvg_gene_file,
  resolved_random_gene_file = resolved_random_gene_file,
  context_label = "dense ATAC-only feature extraction"
)

cat("\n=== Extracting gene annotations ===\n")

# Gene annotation attached to the ATAC assay of the split object, if any
gene_annotation <- NULL
if (exists("INPUT_SEURAT_SPLITS") &&
    nzchar(INPUT_SEURAT_SPLITS) &&
    file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  split_seurat_file <- path.expand(INPUT_SEURAT_SPLITS)
  split_seurat_obj <- readRDS(split_seurat_file)
  gene_annotation <- tryCatch(
    Annotation(split_seurat_obj[["ATAC"]]),
    error = function(e) NULL
  )
}

if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
  cat(sprintf("Using annotation attached to ATAC assay: %d entries\n", length(gene_annotation)))
} else {
  # Otherwise build it from EnsDb with UCSC chromosome names
  ensdb <- get_ensdb_from_config_fallback()
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)

  if (SPECIES == "mouse") {
    seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- "UCSC"
  }

  cat(sprintf("Using EnsDb fallback annotation: %d entries\n", length(gene_annotation)))
}

# Match the chromosome names of the annotation and the bins
harmonized <- harmonize_annotation_to_features(gene_annotation, feature_ranges)
gene_annotation <- harmonized$gene_annotation
feature_ranges <- harmonized$feature_ranges

# Print the step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 040b: Feature extraction from genome-wide ATAC bins\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Metacell input dir:   %s\n", ATAC_BIN_METACELL_INPUT_DIR))
cat(sprintf("Output dir:           %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))
cat(sprintf("ATAC feature type:    %s\n", metacell_bundle$metadata$atac_feature_type))
cat(sprintf("Bin size:             %d bp\n", bin_size_bp))
cat(sprintf("TSS window:           +/- %d kb (symmetric around TSS)\n", gene_window_kb))
cat(sprintf("Minimum bins/gene:    %d\n", min_bins_per_gene))
cat(sprintf("ATAC values:          %s\n",
            metacell_bundle$metadata$atac_normalization %||%
              "smooth_cpm_log1p_genomewide_on_demand"))
cat(sprintf("RNA values:           %s\n",
            metacell_bundle$metadata$rna_normalization %||% "smooth_cpm_log1p"))
cat(sprintf("Feature scaling:      None (all scaling deferred to model training)\n"))
cat(sprintf("Positional labels:    L<n> upstream / R<n> downstream of TSS\n\n"))

# Cells x bins matrix of smoothed log1p ATAC for the given bins of a split
extract_atac_features <- function(feature_names, split_name, split_bundle) {
  # Use the stored ATAC values when present
  if (!is.null(split_bundle$atac_log1p)) {
    return(extract_feature_matrix_by_name(feature_names, split_bundle))
  }

  # Otherwise check what per-gene smoothing needs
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

  # Bins present in the counts; NULL if none
  available <- intersect(feature_names, rownames(raw_counts))
  if (length(available) == 0) return(NULL)

  # Stop if any split cell is missing from the counts
  cells <- split_bundle$cells
  missing_cells <- setdiff(cells, colnames(raw_counts))
  if (length(missing_cells) > 0) {
    stop(sprintf(
      "Raw genome-wide bin counts for split '%s' are missing %d metacell cells.",
      split_name, length(missing_cells)
    ))
  }

  # Smooth the selected bins with the split's matrix and library sizes
  counts_subset <- raw_counts[available, cells, drop = FALSE]
  smoothed <- smooth_selected_atac_features(
    feature_counts = counts_subset,
    A_smooth = split_bundle$A_smooth,
    smoothed_lib = split_bundle$atac_lib,
    keep_counts = FALSE
  )

  # Cells x bins matrix
  mat <- t(smoothed$atac_log1p[available, cells, drop = FALSE])
  colnames(mat) <- available
  mat
}

for (set_name in names(gene_sets)) {
  cat(sprintf("\n>>> Processing gene set: %s <<<\n", set_name))
  cat(paste(rep("-", 70), collapse = ""), "\n")

  # Target genes and output folder of this set
  target_genes <- gene_sets[[set_name]]
  set_output_dir <- file.path(ATAC_BIN_FEATURES_OUTPUT_DIR, set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  # Bins in each target gene's TSS window
  mapping_info <- build_gene_to_feature_names(
    feature_ranges = feature_ranges,
    gene_annotation = gene_annotation,
    target_genes = target_genes,
    gene_window_kb = gene_window_kb
  )

  # Keep genes with enough bins
  gene_to_bin_names <- mapping_info$gene_to_feature_names
  valid_genes <- names(gene_to_bin_names)[lengths(gene_to_bin_names) >= min_bins_per_gene]
  gene_to_bin_names <- gene_to_bin_names[valid_genes]

  cat(sprintf("Genes with >= %d bins: %d\n", min_bins_per_gene, length(gene_to_bin_names)))

  # Features per gene, with progress printed every 5%
  gene_features <- list()
  n_genes <- length(gene_to_bin_names)
  progress_interval <- max(1L, floor(max(1L, n_genes) / 20L))

  for (i in seq_along(gene_to_bin_names)) {
    gene_name <- names(gene_to_bin_names)[i]
    gene_bin_names <- gene_to_bin_names[[i]]

    if (i %% progress_interval == 0 || i == n_genes) {
      cat(sprintf("  [%d/%d] %.1f%% complete\r", i, n_genes, 100 * i / n_genes))
    }

    # Smoothed bins of this gene per split; skip the gene if any split has none
    train_bins <- extract_atac_features(gene_bin_names, "train", metacell_bundle$train)
    val_bins <- extract_atac_features(gene_bin_names, "validation", metacell_bundle$validation)
    test_bins <- extract_atac_features(gene_bin_names, "test", metacell_bundle$test)

    if (is.null(train_bins) || is.null(val_bins) || is.null(test_bins)) next

    # Keep the bins present in all splits
    common_bins <- Reduce(intersect, list(
      colnames(train_bins), colnames(val_bins), colnames(test_bins)
    ))
    if (length(common_bins) < min_bins_per_gene) next

    train_bins <- train_bins[, common_bins, drop = FALSE]
    val_bins <- val_bins[, common_bins, drop = FALSE]
    test_bins <- test_bins[, common_bins, drop = FALSE]

    # NOTE: Scaling removed - features kept as log1p values to match peak approach
    # All scaling now happens in model training step (05_linear_tree_models.R, 06_neural_network.R)

    # Target gene coordinates and window, for the exports
    target_gene_metadata <- build_target_gene_metadata_from_mapping(
      gene_name = gene_name,
      gene_annotation_set = mapping_info$gene_annotation_set,
      gene_windows = mapping_info$gene_windows,
      gene_window_kb = gene_window_kb
    )

    # Name bins by position relative to the TSS (L<n> upstream, R<n> downstream)
    pos_labels <- assign_tss_relative_labels(
      bin_names = common_bins,
      gene_name = gene_name,
      gene_annotation = gene_annotation,
      feature_ranges = feature_ranges,
      bin_size_bp = bin_size_bp
    )

    # Use the positional names as column names
    colnames(train_bins) <- pos_labels[common_bins]
    colnames(val_bins) <- pos_labels[common_bins]
    colnames(test_bins) <- pos_labels[common_bins]

    # Map from positional names to bin names
    label_map <- data.frame(
      positional_label = pos_labels[common_bins],
      original_bin_name = common_bins,
      row.names = NULL,
      stringsAsFactors = FALSE
    )

    # Per-bin genomic metadata for the exports
    atac_feature_metadata <- build_atac_bin_feature_metadata(
      exported_feature_names = pos_labels[common_bins],
      original_bin_names = common_bins,
      feature_ranges = feature_ranges,
      target_metadata = target_gene_metadata
    )

    # Smoothed RNA target per split; skip the gene if missing
    train_y <- extract_gene_expression_from_split(gene_name, metacell_bundle$train)
    val_y <- extract_gene_expression_from_split(gene_name, metacell_bundle$validation)
    test_y <- extract_gene_expression_from_split(gene_name, metacell_bundle$test)

    if (is.null(train_y) || is.null(val_y) || is.null(test_y)) next

    # Store the features, targets and metadata of this gene
    gene_features[[gene_name]] <- list(
      gene_name = gene_name,
      atac_feature_type = metacell_bundle$metadata$atac_feature_type,
      bin_size_bp = bin_size_bp,
      n_bins = length(common_bins),
      n_atac_features = length(common_bins),
      n_total_features = length(common_bins),
      atac_feature_names = pos_labels[common_bins],
      bin_names = common_bins,
      original_bin_names = common_bins,
      bin_label_map = label_map,
      target_gene_metadata = target_gene_metadata,
      atac_feature_metadata = atac_feature_metadata,
      train = list(X = train_bins, y = train_y, cells = metacell_bundle$train$cells),
      validation = list(X = val_bins, y = val_y, cells = metacell_bundle$validation$cells),
      test = list(X = test_bins, y = test_y, cells = metacell_bundle$test$cells)
    )
  }
  cat("\n")

  # Drop empty entries and print the count
  gene_features <- gene_features[!vapply(gene_features, is.null, logical(1))]
  cat(sprintf("Successfully extracted features for %d genes\n", length(gene_features)))

  # Print the median and range of bins per gene
  if (length(gene_features) > 0) {
    bins_summary <- vapply(gene_features, function(x) x$n_bins, numeric(1))
    cat(sprintf("Median bins per gene: %.0f\n", median(bins_summary)))
    cat(sprintf("Range:               [%d, %d]\n", min(bins_summary), max(bins_summary)))
  }

  # Save the features of this set
  saveRDS(gene_features, file.path(set_output_dir, "gene_specific_features.rds"))
  cat(sprintf("Saved: %s\n", file.path(set_output_dir, "gene_specific_features.rds")))

  # One row per gene: bin count and cells per split
  if (length(gene_features) > 0) {
    feature_metadata <- data.frame(
      gene_name = names(gene_features),
      n_bins = vapply(gene_features, function(x) x$n_bins, numeric(1)),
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
    cat(sprintf("Saved metadata: %s\n",
                file.path(set_output_dir, "gene_features_metadata.csv")))
  }

  # Save the extraction parameters
  saveRDS(
    list(
      gene_set = set_name,
      feature_type = "ATAC_only_genomewide_bins",
      atac_feature_type = metacell_bundle$metadata$atac_feature_type,
      bin_size_bp = bin_size_bp,
      gene_window_kb = gene_window_kb,
      min_bins_per_gene = min_bins_per_gene,
      atac_normalization = metacell_bundle$metadata$atac_normalization %||%
        "smooth_cpm_log1p_genomewide_on_demand",
      rna_normalization = "smooth_cpm_log1p",
      per_feature_scaling = "none_deferred_to_model_training",
      positional_labels = "L<n>_upstream_R<n>_downstream_of_TSS",
      n_genes_extracted = length(gene_features),
      extraction_date = Sys.time()
    ),
    file.path(set_output_dir, "feature_extraction_params.rds")
  )
  cat(sprintf("Saved parameters: %s\n",
              file.path(set_output_dir, "feature_extraction_params.rds")))
}

# Print the completion banner
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Genome-wide ATAC bin feature extraction complete\n")
cat("=", rep("=", 70), "\n", sep = "")
