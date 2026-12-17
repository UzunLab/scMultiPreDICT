# ============================================================================
# Step 04: Gene-Specific Feature Extraction
# ============================================================================
# This script extracts ATAC peaks within gene windows and adds HVGs as features for prediction.
# It reads configuration from config.R.
#
# APPROACH:
# - For each target gene (HVG), define a genomic window (e.g., ±250kb from TSS)
# - Extract all ATAC peaks that fall within this window
# - Create feature matrices (cells × peaks × HVGs) for train/validation/test splits
# - Save organized feature data for efficient model training
#
# Input: Smoothed data from Step_030
# Output: Gene-specific feature matrices for model training
#
# Usage:
#   1. Ensure config.R is properly configured
#   2. Run: Rscript 04_feature_extraction.R
# ============================================================================

# Get the directory of this script to source config.R
# Use commandArgs() which works reliably with Rscript
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  # Fallback for interactive use or source()
  return(".")
}
script_dir <- get_script_dir()

# Source configuration file
# Priority: 1) SCMULTIPREDICT_CONFIG env var  2) config_template.R next to this script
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

# Metacell folder to read (COMBINED_FEATURES_INPUT_DIR, default OUTPUT_METACELLS_DIR); target-specific mode flag
if (!exists("COMBINED_FEATURES_INPUT_DIR") && exists("OUTPUT_METACELLS_DIR")) {
  COMBINED_FEATURES_INPUT_DIR <- OUTPUT_METACELLS_DIR
}
COMBINED_FEATURES_INPUT_DIR <- path.expand(COMBINED_FEATURES_INPUT_DIR)
target_specific_metacells <- exists("TARGET_SPECIFIC_METACELLS", inherits = TRUE) &&
  isTRUE(TARGET_SPECIFIC_METACELLS)

# ============================================================================
# LOAD REQUIRED LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(dplyr)
  library(Matrix)
  library(ggplot2)
  library(cowplot)
  library(reshape2)
  library(viridis)
})

# Load species-specific annotation packages
load_annotation_packages()

# ============================================================================
# PLOTTING THEME
# ============================================================================
theme_pub <- function(base_size = 12, base_family = "sans") {
  theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Title and subtitle
      plot.title = element_text(size = base_size * 1.2, face = "bold",
                                hjust = 0.5, margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size * 0.9, hjust = 0.5,
                                   color = "grey30", margin = margin(b = 10)),
      plot.caption = element_text(size = base_size * 0.7, hjust = 1,
                                  color = "grey50"),

      # Axis
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(size = base_size * 0.9, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.3),

      # Panel
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.background = element_rect(fill = "white"),

      # Legend
      legend.title = element_text(size = base_size * 0.9, face = "bold"),
      legend.text = element_text(size = base_size * 0.8),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      legend.position = "right",

      # Facets
      strip.text = element_text(size = base_size * 0.9, face = "bold"),
      strip.background = element_rect(fill = "grey95", color = "grey80"),

      # Margins
      plot.margin = margin(15, 15, 15, 15)
    )
}

# Colorblind-friendly palette (Wong 2011)
colorblind_palette <- c(
  "#E69F00",  # orange
  "#56B4E9",  # sky blue
  "#009E73",  # bluish green
  "#F0E442",  # yellow
  "#0072B2",  # blue
  "#D55E00",  # vermillion
  "#CC79A7",  # reddish purple
  "#999999"   # grey
)

# Colors for data splits
split_colors_pub <- c(
  "train" = "#0072B2",       # blue
  "validation" = "#E69F00", # orange
  "test" = "#009E73"        # green
)

# Helper function to save plots in both PNG and PDF.
# Plot files are diagnostic only; feature extraction should not fail just because
# an HPC node lacks a requested font/device. Use generic fonts and warn instead
# of stopping if one graphics device is unavailable.
# PNG and PDF file names
save_plot <- function(plot, filename, width = 8, height = 6, dpi = 600) {
  png_file <- paste0(filename, ".png")
  pdf_file <- paste0(filename, ".pdf")

  # PNG; a failure only warns
  tryCatch({
    ggsave(png_file, plot, width = width, height = height, dpi = dpi,
           bg = "white", device = "png")
  }, error = function(e) {
    warning(sprintf("Could not save PNG plot %s: %s", png_file, conditionMessage(e)),
            immediate. = TRUE)
  })

  # PDF with pdf(); a failure only warns
  pdf_saved <- tryCatch({
    ggsave(pdf_file, plot, width = width, height = height, bg = "white",
           device = grDevices::pdf, family = "sans", useDingbats = FALSE)
    TRUE
  }, error = function(e) {
    warning(sprintf("Could not save PDF plot %s with pdf(): %s", pdf_file, conditionMessage(e)),
            immediate. = TRUE)
    FALSE
  })

  # cairo_pdf() when pdf() failed
  if (!pdf_saved) {
    device_open <- FALSE
    tryCatch({
      grDevices::cairo_pdf(pdf_file, width = width, height = height, family = "sans")
      device_open <- TRUE
      print(plot)
      grDevices::dev.off()
      device_open <- FALSE
    }, error = function(e) {
      if (device_open && grDevices::dev.cur() > 1) {
        try(grDevices::dev.off(), silent = TRUE)
      }
      warning(sprintf("Could not save PDF plot %s with cairo_pdf(): %s", pdf_file, conditionMessage(e)),
              immediate. = TRUE)
    })
  }

  invisible(NULL)
}

# Create output directories
create_output_directories()

# Set parameters from config
# Window, minimum peaks per gene, HVG target and predictor counts, target gene file
gene_window_kb <- GENE_WINDOW_KB
min_peaks_per_gene <- MIN_PEAKS_PER_GENE
# N_HVG_GENES is a legacy target-selection parameter. Cancer mode supplies
# explicit targets through CANCER_TARGET_GENE_FILE instead, so do not require
# the legacy variable just to report/enter feature extraction.
n_hvg_genes <- if (exists("N_HVG_GENES", inherits = TRUE)) {
  as.integer(N_HVG_GENES)
} else {
  0L
}
n_hvg_features <- N_HVG_FEATURES
target_gene_file <- if (exists("TARGET_GENE_FILE", inherits = TRUE)) {
  TARGET_GENE_FILE
} else {
  ""
}
# SEED_FEATURES is a legacy feature-extraction parameter. Cancer configs may
# only define the shared model seed, so use it as a reproducible fallback.
seed <- if (exists("SEED_FEATURES", inherits = TRUE)) {
  as.integer(SEED_FEATURES)
} else if (exists("SEED_MODEL", inherits = TRUE)) {
  as.integer(SEED_MODEL)
} else {
  123L
}
# Gene sets to model
model_gene_set <- if (exists("MODEL_GENE_SET")) MODEL_GENE_SET else "both"

# First element of a path setting, trimmed and expanded; "" when missing or empty
normalize_optional_path_local <- function(path_value) {
  if (is.null(path_value) || length(path_value) == 0) {
    return("")
  }

  path_value <- trimws(as.character(path_value[[1]]))
  if (!nzchar(path_value)) {
    return("")
  }

  path.expand(path_value)
}

# Target gene file: resolved setting, else the user file, else the auto-generated file (if the set is used or the file exists)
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

# Gene sets used; cancer mode flag; target gene files resolved
use_hvg_targets <- model_gene_set %in% c("HVG", "both")
use_random_targets <- model_gene_set %in% c("Random_genes", "both")
cancer_mode <- exists("ANALYSIS_MODE", inherits = TRUE) && identical(ANALYSIS_MODE, "cancer")

resolved_hvg_gene_file <- resolve_target_gene_file_local(
  "RESOLVED_HVG_GENE_FILE", "HVG_GENE_FILE", "AUTO_HVG_GENE_FILE", use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_local(
  "RESOLVED_RANDOM_GENE_FILE", "RANDOM_GENE_FILE", "AUTO_RANDOM_GENE_FILE", use_random_targets
)

set.seed(seed)

# Step banner and settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 060: Feature Extraction\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Parameters:\n")
cat(sprintf("  Gene window: ±%d kb from TSS\n", gene_window_kb))
cat(sprintf("  Min peaks per gene: %d\n", min_peaks_per_gene))
cat(sprintf("  HVG target genes: %d\n", n_hvg_genes))
cat(sprintf("  HVG features: %d\n", n_hvg_features))
cat(sprintf("  Random seed: %d\n", seed))
cat(sprintf("  Model gene set: %s\n", model_gene_set))
cat(sprintf("  Target-specific metacells: %s\n", target_specific_metacells))
cat(sprintf("  HVG target file: %s\n", if (nzchar(resolved_hvg_gene_file)) resolved_hvg_gene_file else "<none>"))
cat(sprintf("  Random target file: %s\n\n", if (nzchar(resolved_random_gene_file)) resolved_random_gene_file else "<none>"))

# ============================================================================
# LOAD PREPROCESSED DATA
# ============================================================================
cat("=== Loading preprocessed data ===\n\n")

# Load original Seurat object (for annotations)
# Split Seurat object from Step 02 (for annotations and splits)
seurat_file <- file.path(
  OUTPUT_SPLITS_DIR,
  paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds")
)

if (!file.exists(seurat_file)) {
  stop(sprintf("ERROR: Seurat file not found: %s\nPlease run Step_040 first.", seurat_file))
}

cat(sprintf("Loading Seurat object: %s\n", seurat_file))
seurat_obj <- readRDS(seurat_file)
cat(sprintf("  Loaded: %d cells, %d genes, %d peaks\n\n",
            ncol(seurat_obj), nrow(seurat_obj[["RNA"]]), nrow(seurat_obj[["ATAC"]])))

# Cells per split
split_cell_counts <- table(factor(
  seurat_obj$data_split,
  levels = c("train", "validation", "test")
))

# Load smoothed data for all splits
cat("Loading smoothed data...\n")
cat(sprintf("  Metacell input dir: %s\n", COMBINED_FEATURES_INPUT_DIR))
# Target-specific mode: smoothed files are read per target; otherwise the three smoothed splits are read now
if (target_specific_metacells) {
  cat("  Target-specific mode enabled; per-target smoothed files will be loaded during extraction.\n")
  smoothed_train <- NULL
  smoothed_val <- NULL
  smoothed_test <- NULL
} else {
  smoothed_train <- readRDS(file.path(COMBINED_FEATURES_INPUT_DIR, "smoothed_train.rds"))
  smoothed_val <- readRDS(file.path(COMBINED_FEATURES_INPUT_DIR, "smoothed_validation.rds"))
  smoothed_test <- readRDS(file.path(COMBINED_FEATURES_INPUT_DIR, "smoothed_test.rds"))

  cat(sprintf("  Train: %d cells\n", length(smoothed_train$cells)))
  cat(sprintf("  Validation: %d cells\n", length(smoothed_val$cells)))
  cat(sprintf("  Test: %d cells\n", length(smoothed_test$cells)))
}

# ============================================================================
# GET GENE ANNOTATIONS
# ============================================================================
cat("
=== Extracting gene annotations ===

")

# Gene annotation from the ATAC assay; otherwise from EnsDb
gene_annotation <- tryCatch(
  Annotation(seurat_obj[["ATAC"]]),
  error = function(e) NULL
)

if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
  cat(sprintf("Using annotation attached to ATAC assay: %d entries
", length(gene_annotation)))
} else {
  ensdb <- get_ensdb()
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)

  # Convert to UCSC chromosome naming
  if (SPECIES == "mouse") {
    seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- "UCSC"
  }

  cat(sprintf("Using EnsDb fallback annotation: %d entries
", length(gene_annotation)))
}

# ============================================================================
# FIND HIGHLY VARIABLE GENES (FROM TRAINING ONLY)
# ============================================================================
cat("\n=== Finding highly variable genes from TRAINING data only ===\n\n")

# Training cells only
train_cells_for_hvg <- colnames(seurat_obj)[seurat_obj$data_split == "train"]
seurat_train_subset <- seurat_obj[, train_cells_for_hvg]

cat(sprintf("Using %d training cells (excluding %d val + %d test cells)\n",
            length(train_cells_for_hvg),
            sum(seurat_obj$data_split == "validation"),
            sum(seurat_obj$data_split == "test")))

DefaultAssay(seurat_train_subset) <- "RNA"

cat("Computing highly variable genes from training data...\n")
seurat_train_subset <- FindVariableFeatures(
  seurat_train_subset,
  selection.method = "vst",
  nfeatures = N_VARIABLE_FEATURES,
  verbose = FALSE
)

all_hvgs <- VariableFeatures(seurat_train_subset)
cat(sprintf("✓ Computed %d highly variable genes (HVGs) from training data only\n", length(all_hvgs)))
cat("✓ No data leakage: validation/test data NOT used in HVG selection\n")

# ============================================================================
# FIND VARIABLE ATAC PEAKS (FROM TRAINING ONLY)
# ============================================================================
cat("\n=== Finding variable ATAC peaks from TRAINING data only ===\n\n")

DefaultAssay(seurat_train_subset) <- "ATAC"

# Target-specific mode: all peaks; otherwise training top peaks (q5)
if (target_specific_metacells) {
  cat("Target-specific mode: using full ATAC peak universe to match baseline and stored target windows...\n")
  peak_ranges_for_universe <- granges(seurat_obj[["ATAC"]])
  variable_peaks <- names(peak_ranges_for_universe)
  if (is.null(variable_peaks)) {
    variable_peaks <- rownames(seurat_obj[["ATAC"]])
  }
  variable_peaks <- unique(variable_peaks[nzchar(variable_peaks)])
  cat(sprintf("✓ Using %d ATAC peaks without extra target-specific peak filtering\n", length(variable_peaks)))
} else {
  cat("Computing top variable ATAC peaks from training data...\n")
  seurat_train_subset <- FindTopFeatures(
    seurat_train_subset,
    assay = "ATAC",
    min.cutoff = "q5",
    verbose = FALSE
  )

  variable_peaks <- VariableFeatures(seurat_train_subset)
  cat(sprintf("✓ Computed %d variable ATAC peaks from training data only\n", length(variable_peaks)))

  # Fallback if no variable peaks found
  if (length(variable_peaks) == 0) {
    cat("WARNING: FindTopFeatures returned 0 peaks. Trying alternative approach...\n")
    seurat_train_subset <- FindTopFeatures(seurat_train_subset, assay = "ATAC", min.cutoff = "q0", verbose = FALSE)
    variable_peaks <- VariableFeatures(seurat_train_subset)
    cat(sprintf("After retry: %d variable ATAC peaks\n", length(variable_peaks)))
  }

  cat("✓ No data leakage: validation/test data NOT used in peak selection\n")
}

# ============================================================================
# DEFINE RNA PREDICTOR VOCABULARY (TRAINING ONLY)
# ============================================================================
cat("\n=== Defining training-only RNA predictor vocabulary ===\n\n")

# RNA predictor and gene-annotation helpers
predictor_utils <- file.path(REPO_DIR, "shared", "R", "rna_predictor_utils.R")
if (!file.exists(predictor_utils)) stop("RNA predictor utility not found: ", predictor_utils)
source(predictor_utils)
source(file.path(REPO_DIR, "shared", "R", "gene_annotation_utils.R"))

# Training RNA for the predictor choice: smoothed training RNA, or normalized training RNA in target-specific mode
predictor_training_rna <- if (!is.null(smoothed_train)) {
  smoothed_train$rna_log1p
} else {
  # Target-specific metacell mode has no shared smoothed bundle. Use the
  # training-only RNA data solely to define the common predictor vocabulary.
  # Log-normalised training RNA, filling the data layer from counts
  seurat_train_norm <- Seurat::NormalizeData(seurat_train_subset, assay = "RNA", verbose = FALSE)
  tryCatch(
    Seurat::GetAssayData(seurat_train_norm, assay = "RNA", layer = "data"),
    error = function(e) Seurat::GetAssayData(seurat_train_norm, assay = "RNA", slot = "data")
  )
}

# RNA predictor genes per RNA_PREDICTOR_MODE and its filters
predictor_mode <- if (exists("RNA_PREDICTOR_MODE", inherits = TRUE)) RNA_PREDICTOR_MODE else "hvg"
predictor_result <- resolve_rna_predictor_vocabulary(
  seurat_train = seurat_train_subset,
  smoothed_train_rna = predictor_training_rna,
  hvg_ranked = all_hvgs,
  mode = predictor_mode,
  n_hvg = n_hvg_features,
  provided_file = if (exists("RNA_PREDICTOR_GENE_FILE", inherits = TRUE)) RNA_PREDICTOR_GENE_FILE else "",
  min_detection = if (exists("RNA_PREDICTOR_MIN_DETECTION", inherits = TRUE)) RNA_PREDICTOR_MIN_DETECTION else 0.10,
  min_mean = if (exists("RNA_PREDICTOR_MIN_MEAN", inherits = TRUE)) RNA_PREDICTOR_MIN_MEAN else 0,
  min_variance = if (exists("RNA_PREDICTOR_MIN_VARIANCE", inherits = TRUE)) RNA_PREDICTOR_MIN_VARIANCE else 0,
  max_genes = if (exists("RNA_PREDICTOR_MAX_GENES", inherits = TRUE)) RNA_PREDICTOR_MAX_GENES else Inf,
  exclude_patterns = if (exists("RNA_PREDICTOR_EXCLUDE_PATTERNS", inherits = TRUE)) RNA_PREDICTOR_EXCLUDE_PATTERNS else character()
)
# Predictors used; their list and filtering summary saved
top_hvg_features <- predictor_result$genes
predictor_mode <- predictor_result$mode
n_hvg_features <- length(top_hvg_features)
cat(sprintf("Selected %d RNA predictors using mode '%s'\n", n_hvg_features, predictor_mode))
cat("First 10 RNA predictors:", paste(head(top_hvg_features, 10), collapse = ", "), "\n")
vocab_file <- file.path(OUTPUT_FEATURES_DIR, "rna_predictor_vocabulary_ordered.txt")
writeLines(top_hvg_features, vocab_file)
write.csv(predictor_result$metrics,
          file.path(OUTPUT_FEATURES_DIR, "rna_predictor_filtering_summary.csv"),
          row.names = FALSE)

# ============================================================================
# DEFINE TARGET GENE SETS
# ============================================================================
cat("\n=== Defining target gene sets ===\n\n")

# ============================================================================
# DEFINE TARGET GENE SETS
# ============================================================================
cat("\n=== Defining target gene sets ===\n\n")

# Gene Set 1: Use all genes from HVG_GENE_FILE only
# HVG targets from their file; error if the file is needed but missing
hvg_genes <- NULL
if (use_hvg_targets && nzchar(resolved_hvg_gene_file) && file.exists(resolved_hvg_gene_file)) {
  hvg_genes <- readLines(resolved_hvg_gene_file)
  hvg_genes <- hvg_genes[nchar(hvg_genes) > 0]
  cat(sprintf("Loaded %d HVG genes from resolved file: %s\n", length(hvg_genes), resolved_hvg_gene_file))
  cat("First 10 HVG genes:", paste(head(hvg_genes, 10), collapse = ", "), "\n")
} else if (use_hvg_targets && nzchar(resolved_hvg_gene_file)) {
  stop(sprintf("Resolved HVG gene file does not exist: %s", resolved_hvg_gene_file))
} else if (use_hvg_targets) {
  stop("No HVG target gene file available. Provide HVG_GENE_FILE or let Step 02 auto-generate it before feature extraction.")
}

# Gene Set 2: Use all genes from RANDOM_GENE_FILE only (do not fall back)
# Random targets from their file; error if the file is needed but missing
random_genes <- NULL
if (use_random_targets && nzchar(resolved_random_gene_file) && file.exists(resolved_random_gene_file)) {
  random_genes <- readLines(resolved_random_gene_file)
  random_genes <- random_genes[nchar(random_genes) > 0]
  cat(sprintf("Loaded %d random genes from resolved file: %s\n", length(random_genes), resolved_random_gene_file))
  cat("First 10 random genes:", paste(head(random_genes, 10), collapse = ", "), "\n")
} else if (use_random_targets && nzchar(resolved_random_gene_file)) {
  stop(sprintf("Resolved random gene file does not exist: %s", resolved_random_gene_file))
} else if (use_random_targets) {
  stop("No random target gene file available. Provide RANDOM_GENE_FILE or let Step 02 auto-generate it before feature extraction.")
}

# Create list of gene sets to process
# Gene sets to process
gene_sets <- list()
if (!is.null(hvg_genes) && length(hvg_genes) > 0) {
  gene_sets$HVG <- hvg_genes
}
if (!is.null(random_genes) && length(random_genes) > 0) {
  gene_sets$Random_genes <- random_genes
}
# Cancer mode: one gene set per target file of the config (comment lines skipped)
if (cancer_mode) {
  gene_sets <- lapply(ACTIVE_TARGET_GENE_FILES, function(path) {
    genes <- trimws(readLines(path.expand(path), warn = FALSE))
    unique(genes[nzchar(genes) & !startsWith(genes, "#")])
  })
}

# Optional cap on targets per set in target-specific mode
if (target_specific_metacells && exists("TARGET_SPECIFIC_MAX_TARGETS", inherits = TRUE)) {
  max_targets <- suppressWarnings(as.integer(TARGET_SPECIFIC_MAX_TARGETS))
  if (is.finite(max_targets) && max_targets > 0) {
    gene_sets <- lapply(gene_sets, head, n = max_targets)
    cat(sprintf("Target-specific max-target test limit applied in Step 04: %d per gene set\n",
                max_targets))
  }
}

# Genes per set; error if no set
cat(sprintf("\nTotal gene sets to process: %d\n", length(gene_sets)))
for (set_name in names(gene_sets)) {
  cat(sprintf("  - %s: %d genes\n", set_name, length(gene_sets[[set_name]])))
}

if (length(gene_sets) == 0) {
  stop("No target gene sets resolved for feature extraction. Check MODEL_GENE_SET and the configured target gene files.")
}

# ============================================================================
# GET PEAK ANNOTATIONS
# ============================================================================
cat("\n=== Extracting peak annotations ===\n\n")

# Peak ranges of the ATAC assay
DefaultAssay(seurat_obj) <- "ATAC"
peak_ranges <- granges(seurat_obj[["ATAC"]])

cat(sprintf("Total ATAC peaks: %d\n", length(peak_ranges)))
cat("\nFirst 5 peaks:\n")
print(head(peak_ranges, 5))

# ============================================================================
# HELPER FUNCTIONS FOR FEATURE EXTRACTION
# ============================================================================

# Extract peak features for a specific gene
# Peak rows of the gene (all stored rows in target-specific mode)
extract_gene_peak_features <- function(gene_name, peak_indices, smoothed_data) {
  all_peak_names <- rownames(smoothed_data$atac_log1p)
  if (exists("target_specific_metacells", inherits = TRUE) &&
      isTRUE(target_specific_metacells)) {
    # Target-specific metacell bundles store only this target's already-filtered
    # ATAC window peaks, so their rows are not indexed against the full ATAC
    # matrix. In that mode, use the stored rows directly.
    gene_peaks <- all_peak_names
  } else {
    gene_peaks <- all_peak_names[peak_indices]
  }
  # No peaks: NULL with a warning
  if (length(gene_peaks) == 0) {
    warning(sprintf("No ATAC peak features available for gene %s", gene_name))
    return(NULL)
  }
  feature_matrix <- smoothed_data$atac_log1p[gene_peaks, , drop = FALSE]
  t(feature_matrix)  # Return cells × peaks
}

# Extract HVG expression features (excluding target gene)
extract_hvg_features <- function(gene_name, hvg_list, smoothed_data) {
  # Predictor genes without the target, present in the smoothed RNA
  hvg_features <- setdiff(hvg_list, gene_name)
  all_gene_names <- rownames(smoothed_data$rna_log1p)
  hvg_features <- intersect(hvg_features, all_gene_names)

  # None: NULL with a warning
  if (length(hvg_features) == 0) {
    warning(sprintf("No HVG features available for gene %s", gene_name))
    return(NULL)
  }

  hvg_matrix <- smoothed_data$rna_log1p[hvg_features, , drop = FALSE]
  t(hvg_matrix)  # Return cells × genes
}

# Extract target gene expression
extract_gene_expression <- function(gene_name, smoothed_data) {
  # RNA-space target matrix when the predictors were smoothed jointly, otherwise the predictor RNA matrix
  target_matrix <- if (!is.null(smoothed_data$target_rna_log1p)) smoothed_data$target_rna_log1p else smoothed_data$rna_log1p
  all_gene_names <- rownames(target_matrix)

  # Target missing from the RNA data: NULL with a warning
  if (!gene_name %in% all_gene_names) {
    warning(sprintf("Gene %s not found in RNA data", gene_name))
    return(NULL)
  }
  as.numeric(target_matrix[gene_name, ])
}

# Value made safe for a folder name (only letters, digits, _ . -)
sanitize_path_component <- function(x) {
  safe <- gsub("[^A-Za-z0-9_.-]", "_", x)
  safe <- gsub("_+", "_", safe)
  safe <- gsub("^_+|_+$", "", safe)
  if (!nzchar(safe)) {
    stop("Cannot create a safe path component for empty value")
  }
  safe
}

# Smoothed train, validation and test files of one target; error if any is missing
load_target_specific_smoothed <- function(gene_set, gene_name) {
  safe_gene <- sanitize_path_component(gene_name)
  target_dir <- file.path(COMBINED_FEATURES_INPUT_DIR, "target_specific", gene_set, safe_gene)
  files <- file.path(
    target_dir,
    c("smoothed_train.rds", "smoothed_validation.rds", "smoothed_test.rds")
  )
  if (any(!file.exists(files))) {
    missing_files <- files[!file.exists(files)]
    stop("Missing target-specific combined smoothed file(s) for ", gene_name, ":\n  ",
         paste(missing_files, collapse = "\n  "))
  }

  list(
    train = readRDS(files[[1]]),
    validation = readRDS(files[[2]]),
    test = readRDS(files[[3]])
  )
}


# Build per-target genomic metadata used by the PyTorch exports
# (feature_metadata.csv). TSS is strand-aware: start for +/unknown, end for -.
build_target_gene_metadata <- function(gene_name, gene_annotation_set, gene_windows, gene_window_kb) {
  # Annotation row of the gene; all values NA when missing
  gene_idx <- match(gene_name, gene_annotation_set$gene_name)
  if (is.na(gene_idx)) {
    warning(sprintf("No target gene annotation row found for %s", gene_name))
    return(list(
      target_gene = gene_name, target_chr = NA_character_, target_start = NA_real_,
      target_end = NA_real_, target_strand = NA_character_, target_tss = NA_real_,
      gene_window_start = NA_real_, gene_window_end = NA_real_,
      gene_window_kb = gene_window_kb
    ))
  }
  # Gene row and its window
  gene_row <- gene_annotation_set[gene_idx]
  window_idx <- match(gene_name, names(gene_windows))
  gene_window <- if (!is.na(window_idx)) gene_windows[window_idx] else gene_windows[0]

  # TSS: end on the minus strand, otherwise start
  target_strand <- as.character(strand(gene_row))[1]
  target_tss <- if (identical(target_strand, "-")) end(gene_row)[1] else start(gene_row)[1]

  # Position, strand, TSS and window of the target
  list(
    target_gene = gene_name,
    target_chr = as.character(seqnames(gene_row))[1],
    target_start = as.numeric(start(gene_row)[1]),
    target_end = as.numeric(end(gene_row)[1]),
    target_strand = target_strand,
    target_tss = as.numeric(target_tss),
    gene_window_start = if (length(gene_window) > 0) as.numeric(start(gene_window)[1]) else NA_real_,
    gene_window_end = if (length(gene_window) > 0) as.numeric(end(gene_window)[1]) else NA_real_,
    gene_window_kb = gene_window_kb
  )
}

# ============================================================================
# PROCESS EACH GENE SET
# ============================================================================
cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("=== PROCESSING GENE SETS ===\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

for (set_name in names(gene_sets)) {
  cat(sprintf("\n\n>>> Processing gene set: %s (%d genes) <<<\n",
              set_name, length(gene_sets[[set_name]])))
  cat(paste(rep("-", 70), collapse = ""), "\n")

  # Targets of the set
  target_genes <- gene_sets[[set_name]]

  # Create output directory for this gene set
  set_output_dir <- file.path(OUTPUT_FEATURES_DIR, set_name)
  if (!dir.exists(set_output_dir)) {
    dir.create(set_output_dir, recursive = TRUE)
    cat(sprintf("Created output directory: %s\n", set_output_dir))
  }

  # Filter gene annotations to target genes
  cat(sprintf("\nFiltering gene annotations to target genes...\n"))
  # Annotation of the targets
  target_gene_idx <- which(gene_annotation$gene_name %in% target_genes)
  gene_annotation_set <- gene_annotation[target_gene_idx]

  cat(sprintf("  Target genes in this set: %d\n", length(target_genes)))
  cat(sprintf("  Matched: %d annotation entries\n", length(gene_annotation_set)))

  # Collapse annotation records to one gene-level range per gene
  cat("  Collapsing annotation records to gene ranges...\n")
  gene_annotation_set <- collapse_to_gene_ranges(gene_annotation_set)

  cat(sprintf("  Target genes with annotations: %d\n", length(gene_annotation_set)))

  # Check for missing genes
  # Targets without annotation reported (first 10)
  missing_genes <- setdiff(target_genes, gene_annotation_set$gene_name)
  if (length(missing_genes) > 0) {
    cat(sprintf("  Warning: %d target genes lack annotations:\n", length(missing_genes)))
    cat("    ", paste(head(missing_genes, 10), collapse = ", "), "\n")
    if (length(missing_genes) > 10) cat("    ... and", length(missing_genes) - 10, "more\n")
  }

  # No annotated targets: set skipped
  if (length(gene_annotation_set) == 0) {
    cat(sprintf("ERROR: No genes in %s set have annotations. Skipping.\n", set_name))
    next
  }

  # ===== Define gene windows and extract peaks =====
  cat(sprintf("\n=== Defining gene windows (±%dkb from TSS) ===\n", gene_window_kb))

  window_bp <- gene_window_kb * 1000
  # Strand-aware windows centred on each gene's TSS
  gene_windows <- promoters(gene_annotation_set, upstream = window_bp, downstream = window_bp)
  # Windows named by gene
  gene_windows$gene_name <- gene_annotation_set$gene_name
  names(gene_windows) <- gene_annotation_set$gene_name

  cat(sprintf("Created genomic windows for %d genes\n", length(gene_windows)))

  # Filter to variable peaks
  cat("\nFiltering peaks to variable features only...\n")
  # Peak names from the assay row names when the ranges are unnamed; indices of the variable peaks
  peak_names <- names(peak_ranges)
  if (is.null(peak_names)) {
    peak_names <- rownames(seurat_obj[["ATAC"]])
    names(peak_ranges) <- peak_names
  }
  variable_peak_indices <- which(peak_names %in% variable_peaks)

  # No variable peaks: all peaks used
  if (length(variable_peak_indices) == 0) {
    cat("  WARNING: No variable peaks found! Using all peaks instead.\n")
    peak_ranges_variable <- peak_ranges
    variable_peak_indices <- seq_along(peak_ranges)
  } else {
    peak_ranges_variable <- peak_ranges[variable_peak_indices]
  }

  # Peaks used
  cat(sprintf("  Total peaks: %d\n", length(peak_ranges)))
  cat(sprintf("  Variable peaks used: %d (%.1f%%)\n",
              length(peak_ranges_variable),
              100 * length(peak_ranges_variable) / length(peak_ranges)))

  # Find overlaps between peaks and gene windows
  cat("\nFinding variable peaks within gene windows...\n")
  overlaps <- findOverlaps(peak_ranges_variable, gene_windows)
  if (length(overlaps) == 0) {
    cat("  WARNING: No variable peaks overlapped this gene set's windows. Skipping.\n")
    next
  }

  # Peak indices per gene (from the window overlaps)
  gene_to_peaks <- split(variable_peak_indices[queryHits(overlaps)], subjectHits(overlaps))
  names(gene_to_peaks) <- gene_windows$gene_name[as.integer(names(gene_to_peaks))]

  # Filter genes with too few peaks
  peaks_per_gene <- sapply(gene_to_peaks, length)

  cat(sprintf("\nPeaks per gene statistics:\n"))
  cat(sprintf("  Median: %.0f\n", median(peaks_per_gene)))
  cat(sprintf("  Min: %d\n", min(peaks_per_gene)))
  cat(sprintf("  Max: %d\n", max(peaks_per_gene)))

  # Genes with at least min_peaks_per_gene peaks kept
  valid_genes <- names(gene_to_peaks)[peaks_per_gene >= min_peaks_per_gene]
  gene_to_peaks <- gene_to_peaks[valid_genes]

  cat(sprintf("\nGenes with ≥%d peaks: %d (%.1f%% of annotated targets)\n",
              min_peaks_per_gene, length(gene_to_peaks),
              100 * length(gene_to_peaks) / length(gene_annotation_set)))

  # ===== Extract features for each gene =====
  cat("\n=== Extracting peak features for each gene ===\n")
  cat("This may take a few minutes...\n\n")

  # Features per gene; progress printed in 20 steps
  gene_features <- list()
  n_genes <- length(gene_to_peaks)
  progress_interval <- max(1, floor(n_genes / 20))

  for (i in seq_along(gene_to_peaks)) {
    # Peaks of this gene
    gene_name <- names(gene_to_peaks)[i]
    peak_indices <- gene_to_peaks[[i]]

    # Progress
    if (i %% progress_interval == 0 || i == n_genes) {
      cat(sprintf("  [%d/%d] %.1f%% complete\r", i, n_genes, 100 * i / n_genes))
    }

    # Target position and window for the feature metadata
    target_gene_metadata <- build_target_gene_metadata(
      gene_name = gene_name,
      gene_annotation_set = gene_annotation_set,
      gene_windows = gene_windows,
      gene_window_kb = gene_window_kb
    )

    # Errors skip the gene with a warning
    tryCatch({
      # Smoothed data: the target's own files in target-specific mode, otherwise the shared splits
      if (target_specific_metacells) {
        target_smoothed <- load_target_specific_smoothed(set_name, gene_name)
        smoothed_train_gene <- target_smoothed$train
        smoothed_val_gene <- target_smoothed$validation
        smoothed_test_gene <- target_smoothed$test
      } else {
        smoothed_train_gene <- smoothed_train
        smoothed_val_gene <- smoothed_val
        smoothed_test_gene <- smoothed_test
      }

      # Extract gene-specific peak features
      train_peaks <- extract_gene_peak_features(gene_name, peak_indices, smoothed_train_gene)
      val_peaks <- extract_gene_peak_features(gene_name, peak_indices, smoothed_val_gene)
      test_peaks <- extract_gene_peak_features(gene_name, peak_indices, smoothed_test_gene)

      # Extract HVG expression features
      train_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_train_gene)
      val_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_val_gene)
      test_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_test_gene)

      if (is.null(train_peaks) || is.null(val_peaks) || is.null(test_peaks) ||
          is.null(train_hvgs) || is.null(val_hvgs) || is.null(test_hvgs)) {
        stop("One or more feature blocks were empty")
      }

      # Combine features
      train_X <- cbind(train_peaks, train_hvgs)
      val_X <- cbind(val_peaks, val_hvgs)
      test_X <- cbind(test_peaks, test_hvgs)

      # Extract target gene expression
      train_y <- extract_gene_expression(gene_name, smoothed_train_gene)
      val_y <- extract_gene_expression(gene_name, smoothed_val_gene)
      test_y <- extract_gene_expression(gene_name, smoothed_test_gene)

      if (is.null(train_y) || is.null(val_y) || is.null(test_y)) {
        stop("Target expression was missing after smoothing")
      }

      # The target must not be a predictor
      if (any(colnames(train_hvgs) == gene_name)) {
        stop("Target gene found in HVG predictor matrix after extraction")
      }

      # Store in organized structure
      # Features, target values and cells of each split, with feature names and target metadata
      gene_features[[gene_name]] <- list(
        gene_name = gene_name,
        n_peaks = ncol(train_peaks),
        n_hvg_features = ncol(train_hvgs),
        n_total_features = ncol(train_X),
        peak_names = colnames(train_peaks),
        hvg_feature_names = colnames(train_hvgs),
        target_specific_metacells = target_specific_metacells,
        target_gene_metadata = target_gene_metadata,

        train = list(X = train_X, y = train_y, cells = smoothed_train_gene$cells),
        validation = list(X = val_X, y = val_y, cells = smoothed_val_gene$cells),
        test = list(X = test_X, y = test_y, cells = smoothed_test_gene$cells)
      )
    }, error = function(e) {
      cat(sprintf("\nWarning: Failed to extract features for gene %s: %s\n", gene_name, e$message))
    })
  }

  cat("\n")

  # ===== Quality control and summary =====
  cat("\n=== Feature Extraction Summary for", set_name, "===\n")

  # Genes that failed dropped
  gene_features <- gene_features[!sapply(gene_features, is.null)]

  cat(sprintf("Successfully extracted features for %d genes\n", length(gene_features)))

  # Peaks, RNA predictors and total features per gene
  if (length(gene_features) > 0) {
    n_peaks_per_gene <- sapply(gene_features, function(x) x$n_peaks)
    n_hvg_per_gene <- sapply(gene_features, function(x) x$n_hvg_features)
    n_total_per_gene <- sapply(gene_features, function(x) x$n_total_features)

    cat(sprintf("\nPeaks per gene:\n"))
    cat(sprintf("  Median: %.0f, Range: [%d, %d]\n",
                median(n_peaks_per_gene),
                min(n_peaks_per_gene), max(n_peaks_per_gene)))

    cat(sprintf("\nTotal features per gene:\n"))
    cat(sprintf("  Median: %.0f, Range: [%d, %d]\n",
                median(n_total_per_gene),
                min(n_total_per_gene), max(n_total_per_gene)))

    # Example output
    # Sizes of the first gene as an example
    first_gene <- gene_features[[1]]
    cat(sprintf("\nExample: Gene '%s'\n", first_gene$gene_name))
    cat(sprintf("  Peak features: %d, HVG features: %d, Total: %d\n",
                first_gene$n_peaks, first_gene$n_hvg_features, first_gene$n_total_features))
    cat(sprintf("  Train: %d × %d, Val: %d × %d, Test: %d × %d\n",
                nrow(first_gene$train$X), ncol(first_gene$train$X),
                nrow(first_gene$validation$X), ncol(first_gene$validation$X),
                nrow(first_gene$test$X), ncol(first_gene$test$X)))
  }

  # ===== Save outputs =====
  cat("\n=== Saving extracted features ===\n")

  # Save complete feature list
  output_file <- file.path(set_output_dir, "gene_specific_features.rds")
  saveRDS(gene_features, output_file)
  cat(sprintf("Saved: %s\n", output_file))

  # Save metadata
  if (length(gene_features) > 0) {
    # One row per gene: feature counts and cells per split
    feature_metadata <- data.frame(
      gene_name = names(gene_features),
      n_peaks = sapply(gene_features, function(x) x$n_peaks),
      n_hvg_features = sapply(gene_features, function(x) x$n_hvg_features),
      n_total_features = sapply(gene_features, function(x) x$n_total_features),
      n_train_cells = sapply(gene_features, function(x) nrow(x$train$X)),
      n_val_cells = sapply(gene_features, function(x) nrow(x$validation$X)),
      n_test_cells = sapply(gene_features, function(x) nrow(x$test$X)),
      stringsAsFactors = FALSE
    )

    metadata_file <- file.path(set_output_dir, "gene_features_metadata.csv")
    write.csv(feature_metadata, metadata_file, row.names = FALSE)
    cat(sprintf("Saved metadata: %s\n", metadata_file))
  }

  # Save parameters
  # Settings of this extraction
  params <- list(
    gene_set = set_name,
    sample_name = SAMPLE_NAME,
    gene_window_kb = gene_window_kb,
    min_peaks_per_gene = min_peaks_per_gene,
    n_hvg_features = n_hvg_features,
    rna_predictor_mode = predictor_mode,
    rna_predictor_vocabulary = vocab_file,
    n_genes_extracted = length(gene_features),
    seed = seed,
    extraction_date = Sys.time(),
    target_specific_metacells = target_specific_metacells
  )

  # Saved as feature_extraction_params.rds
  params_file <- file.path(set_output_dir, "feature_extraction_params.rds")
  saveRDS(params, params_file)
  cat(sprintf("Saved parameters: %s\n", params_file))

  cat(sprintf("\n>>> Completed %s gene set <<<\n", set_name))
  cat(paste(rep("-", 70), collapse = ""), "\n")
}

# ============================================================================
# DIAGNOSTIC PLOTS
# ============================================================================
cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("=== GENERATING DIAGNOSTIC PLOTS ===\n")
cat(paste(rep("=", 70), collapse = ""), "\n\n")

# Create plots directory
# Plots folder (created if missing)
plots_dir <- file.path(OUTPUT_FEATURES_DIR, "plots")
if (!dir.exists(plots_dir)) {
  dir.create(plots_dir, recursive = TRUE)
}
cat("Plots directory:", plots_dir, "\n\n")

# Load all gene sets for comparison
# Saved features of every gene set, read back for the plots
all_gene_features <- list()
for (set_name in names(gene_sets)) {
  set_dir <- file.path(OUTPUT_FEATURES_DIR, set_name)
  feature_file <- file.path(set_dir, "gene_specific_features.rds")
  if (file.exists(feature_file)) {
    all_gene_features[[set_name]] <- readRDS(feature_file)
    cat(sprintf("Loaded %s gene set: %d genes\n", set_name, length(all_gene_features[[set_name]])))
  }
}

# Use primary gene set for detailed plots
# First gene set used for the single-set plots
main_set <- names(gene_sets)[1]
gene_features <- all_gene_features[[main_set]]

cat("\nGenerating plots based on all", length(all_gene_features), "gene sets\n")
cat("Primary gene set for detailed plots:", main_set, "(", length(gene_features), "genes)\n\n")

# ----------------------------------------------------------------------------
# PLOT 1: Distribution of peaks per target gene (ALL GENE SETS)
# ----------------------------------------------------------------------------
cat("Creating Plot 1: Peaks per target gene distribution (all gene sets)...\n")

# Combine data from all gene sets
# Peaks per gene, all sets
peaks_all_sets <- lapply(names(all_gene_features), function(set_name) {
  gf <- all_gene_features[[set_name]]
  data.frame(
    gene = names(gf),
    n_peaks = sapply(gf, function(x) x$n_peaks),
    gene_set = set_name
  )
})
peaks_all_df <- do.call(rbind, peaks_all_sets)

# Color palette for gene sets
# One color per gene set
set_colors <- colorblind_palette[1:length(all_gene_features)]
names(set_colors) <- names(all_gene_features)

# Histogram and density of peaks per gene by set
p1 <- ggplot(peaks_all_df, aes(x = n_peaks, fill = gene_set)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 alpha = 0.6, color = "white", position = "identity") +
  geom_density(aes(color = gene_set), linewidth = 1.2, fill = NA) +
  scale_fill_manual(values = set_colors, name = "Gene Set") +
  scale_color_manual(values = set_colors, name = "Gene Set") +
  labs(
    title = sprintf("Distribution of ATAC Peaks per Target Gene (±%d kb)", gene_window_kb),
    subtitle = sprintf("Comparing %d gene sets | Min peaks/gene ≥ %d",
                       length(all_gene_features), min_peaks_per_gene),
    x = "Number of ATAC peaks within gene window",
    y = "Density"
  ) +
  theme_pub() +
  theme(legend.position = c(0.85, 0.85)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))

# Saved as PNG and PDF
save_plot(p1, file.path(plots_dir, "01_peaks_per_gene_distribution"),
                      width = 9, height = 6)
cat("  ✓ Saved peaks per gene distribution (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 2: Total features distribution (ALL GENE SETS) - NEW PLOT
# ----------------------------------------------------------------------------
cat("Creating Plot 2: Total features per gene distribution (all gene sets)...\n")

# Combine total features from all gene sets
# Total, peak and RNA predictor counts per gene, all sets
features_all_sets <- lapply(names(all_gene_features), function(set_name) {
  gf <- all_gene_features[[set_name]]
  data.frame(
    gene = names(gf),
    n_total = sapply(gf, function(x) x$n_total_features),
    n_peaks = sapply(gf, function(x) x$n_peaks),
    n_hvg = sapply(gf, function(x) x$n_hvg_features),
    gene_set = set_name
  )
})
features_all_df <- do.call(rbind, features_all_sets)

# Histogram and density of total features by set, medians dashed
p2 <- ggplot(features_all_df, aes(x = n_total, fill = gene_set)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 alpha = 0.6, color = "white", position = "identity") +
  geom_density(aes(color = gene_set), linewidth = 1.2, fill = NA) +
  scale_fill_manual(values = set_colors, name = "Gene Set") +
  scale_color_manual(values = set_colors, name = "Gene Set") +
  geom_vline(data = aggregate(n_total ~ gene_set, features_all_df, median),
             aes(xintercept = n_total, color = gene_set),
             linetype = "dashed", linewidth = 1) +
  labs(
    title = "Distribution of Total Features per Target Gene",
    subtitle = sprintf("Peak features + %d HVG expression features | All gene sets", n_hvg_features),
    x = "Total number of features (peaks + HVG)",
    y = "Density"
  ) +
  theme_pub() +
  theme(legend.position = c(0.85, 0.85)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))

save_plot(p2, file.path(plots_dir, "02_total_features_distribution_comparison"),
                      width = 9, height = 6)
cat("  ✓ Saved total features comparison (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 2a-2n: Individual total features distribution for EACH gene set
# ----------------------------------------------------------------------------
cat("Creating individual total features plots for each gene set...\n")

individual_feature_plots <- list()
# Rows of this set; panel letter
for (i in seq_along(names(all_gene_features))) {
  set_name <- names(all_gene_features)[i]
  set_data <- features_all_df[features_all_df$gene_set == set_name, ]

  plot_letter <- letters[i]  # a, b, c, ...

  # Histogram and density with median and range
  p_individual <- ggplot(set_data, aes(x = n_total)) +
    geom_histogram(aes(y = after_stat(density)), bins = 50,
                   fill = set_colors[set_name], color = "white", alpha = 0.8) +
    geom_density(color = "black", linewidth = 1.2) +
    geom_vline(xintercept = median(set_data$n_total),
               linetype = "dashed", color = colorblind_palette[6], linewidth = 1) +
    annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 2,
             label = sprintf("n = %d genes\nMedian: %.0f\nMin: %d\nMax: %d",
                             nrow(set_data),
                             median(set_data$n_total),
                             min(set_data$n_total),
                             max(set_data$n_total)),
             size = 3.5, fontface = "bold", color = "grey30") +
    labs(
      title = sprintf("Total Features per Gene: %s", set_name),
      subtitle = sprintf("Peak features (var) + %d HVG expression features", n_hvg_features),
      x = "Total number of features (peaks + HVG)",
      y = "Density"
    ) +
    theme_pub() +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

  individual_feature_plots[[set_name]] <- p_individual

  # Saved as PNG and PDF
  save_plot(p_individual,
            file.path(plots_dir, sprintf("02%s_total_features_%s", plot_letter, set_name)),
            width = 8, height = 6)
  cat(sprintf("  ✓ Saved total features for %s (PNG + PDF)\n", set_name))
}

# ----------------------------------------------------------------------------
# PLOT 3: Feature breakdown boxplot (ALL GENE SETS)
# ----------------------------------------------------------------------------
cat("Creating Plot 3: Feature breakdown by gene set...\n")

# Long format: peak and RNA predictor counts per gene
feature_breakdown <- reshape2::melt(features_all_df,
                                     id.vars = c("gene", "gene_set"),
                                     measure.vars = c("n_peaks", "n_hvg"),
                                     variable.name = "feature_type",
                                     value.name = "count")
feature_breakdown$feature_type <- factor(feature_breakdown$feature_type,
                                          levels = c("n_peaks", "n_hvg"),
                                          labels = c("ATAC Peaks", "HVG Features"))

# Box per set and feature type
p3 <- ggplot(feature_breakdown, aes(x = gene_set, y = count, fill = feature_type)) +
  geom_boxplot(alpha = 0.8, outlier.alpha = 0.3, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("ATAC Peaks" = colorblind_palette[5],
                                "HVG Features" = colorblind_palette[3]),
                    name = "Feature Type") +
  labs(
    title = "Feature Breakdown by Gene Set",
    subtitle = "Comparing peak features and HVG expression features",
    x = "Gene Set",
    y = "Number of Features"
  ) +
  theme_pub() +
  theme(legend.position = "top")

save_plot(p3, file.path(plots_dir, "03_feature_breakdown_by_set"),
          width = 8, height = 6)
cat("  ✓ Saved feature breakdown (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 4: Cumulative distribution of peaks per gene (ALL GENE SETS)
# ----------------------------------------------------------------------------
cat("Creating Plot 4: Cumulative peaks distribution...\n")

# Cumulative share of genes by number of peaks, per set
peaks_cumulative <- lapply(names(all_gene_features), function(set_name) {
  df <- peaks_all_df[peaks_all_df$gene_set == set_name, ]
  df <- df[order(df$n_peaks), ]
  df$cumulative <- seq_len(nrow(df)) / nrow(df)
  df
})
peaks_cumulative_df <- do.call(rbind, peaks_cumulative)

# Cumulative curve per set with the 50% line
p4 <- ggplot(peaks_cumulative_df, aes(x = n_peaks, y = cumulative, color = gene_set)) +
  geom_line(linewidth = 1.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = set_colors, name = "Gene Set") +
  labs(
    title = "Cumulative Distribution of Peaks per Gene",
    subtitle = "All gene sets compared",
    x = "Number of ATAC peaks",
    y = "Cumulative proportion of genes"
  ) +
  theme_pub() +
  theme(legend.position = c(0.85, 0.25)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1))

save_plot(p4, file.path(plots_dir, "04_peaks_cumulative_distribution"),
          width = 8, height = 6)
cat("  ✓ Saved cumulative distribution (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 5: Distance from peaks to gene TSS (PRIMARY SET)
# ----------------------------------------------------------------------------
cat("Creating Plot 5: Peak distance to TSS...\n")

# Calculate distances for a sample of genes
set.seed(seed)
# Up to 100 genes of the main set
sample_genes <- sample(names(gene_features), min(100, length(gene_features)))

distance_data <- lapply(sample_genes, function(gene_name) {
  # Peak names of the gene
  gf <- gene_features[[gene_name]]
  peak_names <- gf$peak_names

  # Gene TSS used to define this gene's feature window
  tss <- gf$target_gene_metadata$target_tss
  gene_chr <- gf$target_gene_metadata$target_chr
  if (is.null(tss) || is.na(tss)) return(NULL)

  # Parse peak positions
  # Peak midpoint minus TSS for peaks on the gene's chromosome (peak names chr-start-end)
  distances <- sapply(peak_names, function(pn) {
    parts <- strsplit(pn, "-")[[1]]
    if (length(parts) >= 3) {
      peak_chr <- parts[1]
      peak_start <- as.numeric(parts[2])
      peak_end <- as.numeric(parts[3])
      peak_mid <- (peak_start + peak_end) / 2

      if (peak_chr == gene_chr) {
        return(peak_mid - tss)
      }
    }
    return(NA)
  })

  # Distances in kb
  data.frame(gene = gene_name, distance_kb = distances / 1000)
})

distance_df <- do.call(rbind, distance_data)
# Peaks on other chromosomes dropped
distance_df <- distance_df[!is.na(distance_df$distance_kb), ]

# Histogram of distances with the TSS marked
p5 <- ggplot(distance_df, aes(x = distance_kb)) +
  geom_histogram(aes(y = after_stat(density)), bins = 100,
                 fill = colorblind_palette[2], color = "white", alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "solid", color = colorblind_palette[6], linewidth = 1) +
  annotate("text", x = 0, y = Inf, vjust = 2, hjust = -0.1,
           label = "TSS", color = colorblind_palette[6], fontface = "bold", size = 4) +
  labs(
    title = "Distance from ATAC Peaks to Gene TSS",
    subtitle = sprintf("Window: ±%d kb | Sample of %d genes, %d peaks",
                       gene_window_kb, length(sample_genes), nrow(distance_df)),
    x = "Distance to TSS (kb)",
    y = "Density"
  ) +
  theme_pub() +
  scale_x_continuous(limits = c(-gene_window_kb - 10, gene_window_kb + 10))

save_plot(p5, file.path(plots_dir, "05_peak_distance_to_TSS"),
          width = 8, height = 6)
cat("  ✓ Saved peak distance to TSS (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 6: Gene expression distribution by split
# ----------------------------------------------------------------------------
cat("Creating Plot 6: Target gene expression distribution...\n")

# Sample gene expression values
# Target values of the sampled genes by split
expr_data <- lapply(sample_genes, function(gene_name) {
  gf <- gene_features[[gene_name]]
  data.frame(
    gene = gene_name,
    expression = c(gf$train$y, gf$validation$y, gf$test$y),
    split = c(rep("train", length(gf$train$y)),
              rep("validation", length(gf$validation$y)),
              rep("test", length(gf$test$y)))
  )
})
expr_df <- do.call(rbind, expr_data)

# Density per split
p6 <- ggplot(expr_df, aes(x = expression, fill = split)) +
  geom_density(alpha = 0.6, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = split_colors_pub, name = "Data Split") +
  labs(
    title = "Distribution of Target Gene Expression by Data Split",
    subtitle = sprintf("Smoothed log1p expression | %d sampled genes", length(sample_genes)),
    x = "log1p(Expression)",
    y = "Density"
  ) +
  theme_pub() +
  theme(legend.position = c(0.85, 0.85))

save_plot(p6, file.path(plots_dir, "06_expression_distribution_by_split"),
          width = 8, height = 6)
cat("  ✓ Saved expression distribution by split (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 7: Peak accessibility distribution
# ----------------------------------------------------------------------------
cat("Creating Plot 7: Peak accessibility distribution...\n")

# Get peak accessibility for sample genes
# Training accessibility of up to 50 peaks of up to 20 genes
peak_data <- lapply(sample_genes[1:min(20, length(sample_genes))], function(gene_name) {
  gf <- gene_features[[gene_name]]
  peak_vals <- as.vector(gf$train$X[, 1:min(gf$n_peaks, 50)])
  data.frame(gene = gene_name, accessibility = peak_vals)
})
peak_df <- do.call(rbind, peak_data)

# Histogram and density
p7 <- ggplot(peak_df, aes(x = accessibility)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = colorblind_palette[3], color = "white", alpha = 0.8) +
  geom_density(color = colorblind_palette[6], linewidth = 1.2) +
  labs(
    title = "Distribution of ATAC Peak Accessibility (Features)",
    subtitle = "Smoothed log1p accessibility from training data",
    x = "log1p(Accessibility)",
    y = "Density"
  ) +
  theme_pub()

save_plot(p7, file.path(plots_dir, "07_peak_accessibility_distribution"),
          width = 8, height = 6)
cat("  ✓ Saved peak accessibility distribution (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 8: Feature composition per gene
# ----------------------------------------------------------------------------
cat("Creating Plot 8: Feature composition per gene...\n")

# Peak and RNA predictor counts per gene, long format
feature_comp <- data.frame(
  gene = names(gene_features),
  peaks = sapply(gene_features, function(x) x$n_peaks),
  hvg = sapply(gene_features, function(x) x$n_hvg_features)
)

feature_comp_long <- reshape2::melt(feature_comp, id.vars = "gene",
                                     variable.name = "feature_type",
                                     value.name = "count")
feature_comp_long$feature_type <- factor(feature_comp_long$feature_type,
                                          levels = c("peaks", "hvg"),
                                          labels = c("ATAC Peaks", "HVG Expression"))

# Order genes by total features
# Genes ordered by total features; the 15 lowest and 15 highest shown
gene_order <- feature_comp$gene[order(feature_comp$peaks + feature_comp$hvg)]
feature_comp_long$gene <- factor(feature_comp_long$gene, levels = gene_order)

# Show only top and bottom genes
n_show <- min(30, length(gene_features))
genes_to_show <- c(head(gene_order, n_show/2), tail(gene_order, n_show/2))
feature_comp_subset <- feature_comp_long[feature_comp_long$gene %in% genes_to_show, ]

# Stacked bar per gene
p8 <- ggplot(feature_comp_subset, aes(x = gene, y = count, fill = feature_type)) +
  geom_bar(stat = "identity", alpha = 0.9) +
  scale_fill_manual(values = c("ATAC Peaks" = colorblind_palette[5],
                                "HVG Expression" = colorblind_palette[1]),
                    name = "Feature Type") +
  labs(
    title = "Feature Composition per Target Gene",
    subtitle = sprintf("Showing %d genes with lowest and highest feature counts", n_show),
    x = "Target Gene",
    y = "Number of Features"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        legend.position = "top")

save_plot(p8, file.path(plots_dir, "08_feature_composition_per_gene"),
          width = 10, height = 6)
cat("  ✓ Saved feature composition (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 9: Peak-Expression correlation for sample genes
# ----------------------------------------------------------------------------
cat("Creating Plot 9: Peak-expression correlation...\n")

# Calculate correlation between peaks and expression for sample genes
cor_data <- lapply(sample_genes[1:min(50, length(sample_genes))], function(gene_name) {
  # Training correlation of each of the first 20 peaks with the target, up to 50 genes
  gf <- gene_features[[gene_name]]
  n_peaks_use <- min(gf$n_peaks, 20)

  cors <- sapply(1:n_peaks_use, function(i) {
    cor(gf$train$X[, i], gf$train$y, use = "complete.obs")
  })

  data.frame(
    gene = gene_name,
    peak_idx = 1:n_peaks_use,
    correlation = cors
  )
})
# Missing correlations dropped
cor_df <- do.call(rbind, cor_data)
cor_df <- cor_df[!is.na(cor_df$correlation), ]

# Histogram and density with zero and the median marked
p9 <- ggplot(cor_df, aes(x = correlation)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = colorblind_palette[7], color = "white", alpha = 0.8) +
  geom_density(color = "black", linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = median(cor_df$correlation),
             linetype = "solid", color = colorblind_palette[6], linewidth = 1) +
  annotate("text", x = median(cor_df$correlation), y = Inf, vjust = 2, hjust = -0.1,
           label = sprintf("Median: %.3f", median(cor_df$correlation)),
           color = colorblind_palette[6], fontface = "bold", size = 4) +
  labs(
    title = "Correlation Between Peak Accessibility and Gene Expression",
    subtitle = sprintf("Training data | %d genes, %d peak-gene pairs",
                       length(unique(cor_df$gene)), nrow(cor_df)),
    x = "Pearson Correlation",
    y = "Density"
  ) +
  theme_pub() +
  scale_x_continuous(limits = c(-0.5, 0.5))

save_plot(p9, file.path(plots_dir, "09_peak_expression_correlation"),
          width = 8, height = 6)
cat("  ✓ Saved peak-expression correlation (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 10: Cells per split bar chart
# ----------------------------------------------------------------------------
cat("Creating Plot 10: Cells per split...\n")

# Cells per split
split_counts <- data.frame(
  split = c("train", "validation", "test"),
  cells = as.integer(split_cell_counts[c("train", "validation", "test")])
)
split_counts$split <- factor(split_counts$split, levels = c("train", "validation", "test"))

# Bar per split labeled with the count
p10 <- ggplot(split_counts, aes(x = split, y = cells, fill = split)) +
  geom_col(alpha = 0.9, color = "black", linewidth = 0.5) +
  geom_text(aes(label = format(cells, big.mark = ",")),
            vjust = -0.5, fontface = "bold", size = 4) +
  scale_fill_manual(values = split_colors_pub) +
  labs(
    title = "Number of Cells per Data Split",
    subtitle = sprintf("Total: %s cells",
                       format(sum(split_counts$cells), big.mark = ",")),
    x = "Data Split",
    y = "Number of Cells"
  ) +
  theme_pub() +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)))

save_plot(p10, file.path(plots_dir, "10_cells_per_split"),
          width = 6, height = 6)
cat("  ✓ Saved cells per split (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 11: Feature dimensions boxplot (all gene sets)
# ----------------------------------------------------------------------------
cat("Creating Plot 11: Feature dimensions summary (all gene sets)...\n")

# Peak, RNA predictor and total counts per gene, all sets
feature_dims_all <- lapply(names(all_gene_features), function(set_name) {
  gf <- all_gene_features[[set_name]]
  data.frame(
    gene_set = set_name,
    type = rep(c("Peak Features", "HVG Features", "Total Features"),
               each = length(gf)),
    count = c(
      sapply(gf, function(x) x$n_peaks),
      sapply(gf, function(x) x$n_hvg_features),
      sapply(gf, function(x) x$n_total_features)
    )
  )
})
feature_dims_df <- do.call(rbind, feature_dims_all)
feature_dims_df$type <- factor(feature_dims_df$type,
                                levels = c("Peak Features", "HVG Features", "Total Features"))

# Box per feature type and set
p11 <- ggplot(feature_dims_df, aes(x = type, y = count, fill = gene_set)) +
  geom_boxplot(alpha = 0.8, outlier.alpha = 0.3, position = position_dodge(0.8)) +
  scale_fill_manual(values = set_colors, name = "Gene Set") +
  labs(
    title = "Distribution of Feature Dimensions by Gene Set",
    subtitle = sprintf("Comparing %d gene sets", length(all_gene_features)),
    x = "Feature Type",
    y = "Number of Features"
  ) +
  theme_pub() +
  theme(legend.position = "top")

save_plot(p11, file.path(plots_dir, "11_feature_dimensions_by_set"),
          width = 9, height = 6)
cat("  ✓ Saved feature dimensions boxplot (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 12: Top peaks per gene heatmap (for a few genes)
# ----------------------------------------------------------------------------
cat("Creating Plot 12: Peak accessibility heatmap...\n")

# Select top 8 genes with most peaks
# 8 genes with the most peaks; mean training accessibility of their first 15 peaks
top_genes <- names(sort(sapply(gene_features, function(x) x$n_peaks), decreasing = TRUE)[1:min(8, length(gene_features))])

# Create heatmap data
heatmap_data <- lapply(top_genes, function(gene_name) {
  gf <- gene_features[[gene_name]]
  n_peaks_use <- min(gf$n_peaks, 15)  # Limit to 15 peaks per gene

  mean_access <- colMeans(gf$train$X[, 1:n_peaks_use, drop = FALSE])
  data.frame(
    gene = gene_name,
    peak = paste0("Peak_", 1:n_peaks_use),
    accessibility = mean_access
  )
})
heatmap_df <- do.call(rbind, heatmap_data)

# Tiles per gene and peak
p12 <- ggplot(heatmap_df, aes(x = peak, y = gene, fill = accessibility)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_viridis(option = "plasma", name = "Mean\nAccessibility") +
  labs(
    title = "Mean Peak Accessibility for Top Target Genes",
    subtitle = "Training data | Top 8 genes by peak count (up to 15 peaks each)",
    x = "Peak Index (ordered by position)",
    y = "Target Gene"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 9))

save_plot(p12, file.path(plots_dir, "12_peak_accessibility_heatmap"),
          width = 10, height = 6)
cat("  ✓ Saved peak accessibility heatmap (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 13: Gene set comparison summary
# ----------------------------------------------------------------------------
cat("Creating Plot 13: Gene set comparison...\n")

# Genes, median peaks and median total features per set
set_summary <- data.frame(
  gene_set = names(all_gene_features),
  n_genes = sapply(all_gene_features, length),
  median_peaks = sapply(all_gene_features, function(gf) median(sapply(gf, function(x) x$n_peaks))),
  median_total = sapply(all_gene_features, function(gf) median(sapply(gf, function(x) x$n_total_features)))
)

# Long format with display labels
set_summary_long <- reshape2::melt(set_summary, id.vars = "gene_set",
                                    variable.name = "metric",
                                    value.name = "value")
set_summary_long$metric <- factor(set_summary_long$metric,
                                   levels = c("n_genes", "median_peaks", "median_total"),
                                   labels = c("Number of Genes", "Median Peaks/Gene", "Median Total Features"))

# Bar per set and metric
p13 <- ggplot(set_summary_long, aes(x = gene_set, y = value, fill = gene_set)) +
  geom_col(alpha = 0.9, color = "black", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.0f", value)),
            vjust = -0.3, fontface = "bold", size = 3.5) +
  facet_wrap(~ metric, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = set_colors) +
  labs(
    title = "Gene Set Comparison Summary",
    subtitle = "Key metrics for each target gene set",
    x = "Gene Set",
    y = "Value"
  ) +
  theme_pub() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)))

save_plot(p13, file.path(plots_dir, "13_gene_set_comparison"),
          width = 10, height = 5)
cat("  ✓ Saved gene set comparison (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 14: Summary statistics panel
# ----------------------------------------------------------------------------
cat("Creating Plot 14: Summary panel...\n")

# Build summary for all gene sets
# One line per set: genes and median peaks
set_summary_text <- paste(sapply(names(all_gene_features), function(set_name) {
  gf <- all_gene_features[[set_name]]
  sprintf("  %s: %d genes, median %.0f peaks/gene",
          set_name, length(gf), median(sapply(gf, function(x) x$n_peaks)))
}), collapse = "\n")

# Text of the summary panel
summary_text <- paste0(
  "FEATURE EXTRACTION SUMMARY\n\n",
  sprintf("Sample: %s\n\n", SAMPLE_NAME),
  "Parameters:\n",
  sprintf("  Gene window: ±%d kb from TSS\n", gene_window_kb),
  sprintf("  Min peaks/gene: %d\n", min_peaks_per_gene),
  sprintf("  HVG features: %d\n\n", n_hvg_features),
  "Gene Sets:\n",
  set_summary_text, "\n\n",
  "Data Dimensions:\n",
  sprintf("  Train cells: %d\n", as.integer(split_cell_counts[["train"]])),
  sprintf("  Validation cells: %d\n", as.integer(split_cell_counts[["validation"]])),
  sprintf("  Test cells: %d\n\n", as.integer(split_cell_counts[["test"]])),
  sprintf("Primary Set (%s) Statistics:\n", main_set),
  sprintf("  Median peaks/gene: %.0f\n", median(sapply(gene_features, function(x) x$n_peaks))),
  sprintf("  Median total features/gene: %.0f\n", median(sapply(gene_features, function(x) x$n_total_features)))
)

# Text-only plot of the summary
p14 <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = summary_text,
           hjust = 0.5, vjust = 0.5, size = 3.5, family = "mono") +
  theme_void() +
  theme(plot.margin = margin(20, 20, 20, 20),
        plot.background = element_rect(fill = "white", color = NA))

save_plot(p14, file.path(plots_dir, "14_summary_panel"),
                      width = 7, height = 7)
cat("  ✓ Saved summary panel (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# COMBINED PDF REPORT
# ----------------------------------------------------------------------------
cat("\nCreating combined PDF report...\n")

# All plots in one PDF report; a device error only warns
report_file <- file.path(plots_dir, "Step_040_Feature_Extraction_Report.pdf")
report_saved <- FALSE
report_device_open <- FALSE
tryCatch({
  grDevices::pdf(report_file, width = 10, height = 8,
                 family = "sans", useDingbats = FALSE)
  report_device_open <- TRUE

  # Title page
  plot.new()
  text(0.5, 0.6, "Step 040: Feature Extraction Report", cex = 2, font = 2)
  text(0.5, 0.45, sprintf("Sample: %s", SAMPLE_NAME), cex = 1.4)
  text(0.5, 0.35, sprintf("Date: %s", Sys.Date()), cex = 1.2)
  text(0.5, 0.25, "Figures", cex = 1, font = 3)
  text(0.5, 0.15, sprintf("Gene Sets: %s", paste(names(all_gene_features), collapse = ", ")), cex = 1)

  # Print all plots
  # One page per plot
  print(p1)
  print(p2)
  # Print individual feature plots for each gene set
  for (set_name in names(individual_feature_plots)) {
    print(individual_feature_plots[[set_name]])
  }
  print(p3)
  print(p4)
  print(p5)
  print(p6)
  print(p7)
  print(p8)
  print(p9)
  print(p10)
  print(p11)
  print(p12)
  print(p13)
  print(p14)

  grDevices::dev.off()
  report_device_open <- FALSE
  report_saved <- TRUE
}, error = function(e) {
  if (report_device_open && grDevices::dev.cur() > 1) {
    try(grDevices::dev.off(), silent = TRUE)
  }
  warning(sprintf("Could not save combined PDF report %s: %s", report_file, conditionMessage(e)),
          immediate. = TRUE)
})

# Report status
if (report_saved) {
  cat("  ✓ Saved combined PDF report (vector graphics)\n")
} else {
  cat("  ⚠ Combined PDF report skipped due to graphics device error\n")
}

cat("\n")
# Plot folder and formats
cat(" plots saved to:", plots_dir, "\n")
cat("  - Each plot attempted as both .png (600 dpi) and .pdf (vector)\n")
cat("  - Combined report: Step_040_Feature_Extraction_Report.pdf\n")

# ============================================================================
# COMPLETION MESSAGE
# ============================================================================
cat("\n")
# Completion banner
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 040 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Gene-specific ATAC peak features extracted successfully\n\n")

cat("Summary by gene set:\n")
# Genes saved per set
for (set_name in names(gene_sets)) {
  set_output_dir <- file.path(OUTPUT_FEATURES_DIR, set_name)
  feature_file <- file.path(set_output_dir, "gene_specific_features.rds")

  if (file.exists(feature_file)) {
    features <- readRDS(feature_file)
    cat(sprintf("  %s: %d genes processed\n", set_name, length(features)))
  }
}

cat("\nKey parameters:\n")
# Settings and cells per split
cat(sprintf("  - Sample: %s\n", SAMPLE_NAME))
cat(sprintf("  - Gene window: ±%d kb from TSS\n", gene_window_kb))
cat(sprintf("  - Min peaks per gene: %d\n", min_peaks_per_gene))
cat(sprintf("  - RNA predictor mode: %s\n", predictor_mode))
cat(sprintf("  - RNA predictors: %d\n", n_hvg_features))
cat(sprintf("  - Target-specific metacells: %s\n", target_specific_metacells))
cat(sprintf("  - Train cells: %d\n", as.integer(split_cell_counts[["train"]])))
cat(sprintf("  - Validation cells: %d\n", as.integer(split_cell_counts[["validation"]])))
cat(sprintf("  - Test cells: %d\n", as.integer(split_cell_counts[["test"]])))

# Leakage checks applied
cat("\nData leakage prevention:\n")
cat("  ✓ RNA predictor vocabulary computed from TRAINING data only\n")
cat("  ✓ Variable ATAC peaks computed from TRAINING data only\n")
cat("  ✓ Target gene excluded from RNA predictors\n")
if (target_specific_metacells) {
  cat("  ✓ Target gene excluded from target-specific RNA PCA/kNN graph\n")
}
cat("  ✓ Feature selection does NOT use validation/test information\n")

cat("\nPublication-ready plots (in plots/ subdirectory, PNG + PDF formats):\n")
# Plot list
cat("  01 - Peaks per gene distribution (all gene sets comparison)\n")
cat("  02 - Total features per gene distribution (all gene sets comparison)\n")
# List individual gene set plots
for (i in seq_along(names(all_gene_features))) {
  set_name <- names(all_gene_features)[i]
  cat(sprintf("  02%s - Total features distribution: %s (individual)\n", letters[i], set_name))
}
cat("  03 - Feature breakdown by gene set (boxplot)\n")
cat("  04 - Cumulative distribution of peaks per gene\n")
cat("  05 - Distance from ATAC peaks to gene TSS\n")
cat("  06 - Target gene expression distribution by split\n")
cat("  07 - Peak accessibility distribution\n")
cat("  08 - Feature composition per gene (peaks vs HVG)\n")
cat("  09 - Peak-expression correlation distribution\n")
cat("  10 - Cells per data split\n")
cat("  11 - Feature dimensions by gene set (boxplot)\n")
cat("  12 - Peak accessibility heatmap (top genes)\n")
cat("  13 - Gene set comparison summary\n")
cat("  14 - Summary statistics panel\n")
cat("  + Combined PDF report (vector graphics)\n")

cat("\nOutput directory:", OUTPUT_FEATURES_DIR, "\n\n")

cat("Next step: Run model training scripts\n")
