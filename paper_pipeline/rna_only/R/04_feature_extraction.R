# ============================================================================
# Step 04: Gene-Specific Feature Extraction (scRNA-only)
# ============================================================================
# This script extracts HVG expression features for predicting target gene
# expression. Uses RNA data only (no ATAC peaks).
#
# Input: Smoothed metacell data from Step_030 (k-NN smoothing)
# Output: Gene-specific feature matrices for train/val/test splits
#
# Features:
#   - HVG expression as predictor features
#   - Target gene excluded from its own features (prevents leakage)
#   - HVGs computed from TRAINING data only
#   - Publication-ready diagnostic plots
#
# Usage:
#   export SCMULTIPREDICT_CONFIG=/path/to/your/config.R
#   Rscript 04_feature_extraction.R
# ============================================================================

# Get the directory of this script to source config.R
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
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

# Metacell folder to read the smoothed splits from
if (!exists("RNA_FEATURES_INPUT_DIR") && exists("OUTPUT_METACELLS_DIR")) {
  RNA_FEATURES_INPUT_DIR <- OUTPUT_METACELLS_DIR
}
RNA_FEATURES_INPUT_DIR <- path.expand(RNA_FEATURES_INPUT_DIR)

# Define a fallback when the config has no print_output_directories()
if (!exists("print_output_directories") || !is.function(print_output_directories)) {
  print_output_directories <- function() {
    cat("[INFO] Output directory summary not available in this config file.\n")
  }
}

# ============================================================================
# LOAD REQUIRED LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(Cairo)
  library(viridis)
})

# If publication helpers are not available, define safe fallbacks here.
if (!exists("theme_pub") || !is.function(theme_pub)) {
  theme_pub <- function(base_size = 12) {
    theme_minimal(base_size = base_size) +
      theme(
        plot.title = element_text(face = "bold", size = base_size + 2),
        plot.subtitle = element_text(size = base_size),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "right"
      )
  }
}

if (!exists("save_plot") || !is.function(save_plot)) {
  save_plot <- function(plot, filename, width = 7, height = 5, dpi = 600) {
    # Output file names
    pdf_file <- paste0(filename, ".pdf")
    png_file <- paste0(filename, ".png")
    # Try to save PDF via Cairo where available
    try({
      cairo_pdf(pdf_file, width = width, height = height)
      print(plot)
      dev.off()
    }, silent = TRUE)
    # Fallback to ggsave PNG
    try({
      ggsave(png_file, plot = plot, width = width, height = height, dpi = dpi)
    }, silent = TRUE)
    # Print the saved files
    cat(sprintf("Saved: %s, %s\n", pdf_file, png_file))
  }
}

# ============================================================================
# PLOTTING SETUP
# ============================================================================

# Colorblind-friendly palette (Wong 2011)
colorblind_palette <- c(
  "#E69F00",  # Orange
  "#56B4E9",  # Sky blue
  "#009E73",  # Bluish green
  "#F0E442",  # Yellow
  "#0072B2",  # Blue
  "#D55E00",  # Vermillion
  "#CC79A7",  # Reddish purple
  "#999999"   # Gray
)

# Gene set variables and loading logic are handled later after data is loaded.

# ============================================================================
# PRINT CONFIGURATION
# ============================================================================
print_config()
print_output_directories()

# Create output directories
create_output_directories()

# Create plots directory
plots_dir <- file.path(OUTPUT_FEATURES_DIR, "plots")
if (!dir.exists(plots_dir)) {
  dir.create(plots_dir, recursive = TRUE)
}

# Print the step banner, method and output folder
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 060: Feature Extraction (scRNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat(sprintf("Dimensionality Reduction Method: %s\n", DIM_REDUCTION_METHOD))
cat(sprintf("Output directory: %s\n\n", OUTPUT_FEATURES_DIR))

# Seed: SEED_FEATURES, else SEED_MODEL, else 123
feature_seed <- if (exists("SEED_FEATURES", inherits = TRUE)) {
  as.integer(SEED_FEATURES)
} else if (exists("SEED_MODEL", inherits = TRUE)) {
  as.integer(SEED_MODEL)
} else {
  123L
}
set.seed(feature_seed)

# ============================================================================
# LOAD INPUT DATA
# ============================================================================
cat("=== Loading preprocessed data ===\n\n")

# Load the original Seurat object (for HVG selection)
seurat_obj <- readRDS(path.expand(INPUT_SEURAT_SPLITS))
cat(sprintf("Loaded Seurat object: %d cells, %d genes\n",
            ncol(seurat_obj), nrow(seurat_obj[["RNA"]])))

# Load smoothed RNA data for all splits
cat("\nLoading smoothed RNA data from metacell creation...\n")
cat(sprintf("Metacell input directory: %s\n", RNA_FEATURES_INPUT_DIR))
smoothed_train <- readRDS(file.path(RNA_FEATURES_INPUT_DIR, "smoothed_train.rds"))
smoothed_val <- readRDS(file.path(RNA_FEATURES_INPUT_DIR, "smoothed_validation.rds"))
smoothed_test <- readRDS(file.path(RNA_FEATURES_INPUT_DIR, "smoothed_test.rds"))

# Print the cells per split
cat(sprintf("Train: %d cells\n", length(smoothed_train$cells)))
cat(sprintf("Validation: %d cells\n", length(smoothed_val$cells)))
cat(sprintf("Test: %d cells\n", length(smoothed_test$cells)))

# ============================================================================

# Extract training cells only (always needed for fallback HVG computation)
train_cells_for_hvg <- colnames(seurat_obj)[seurat_obj$data_split == "train"]
seurat_train_subset <- seurat_obj[, train_cells_for_hvg]
# Target gene sets to build: HVG, Random_genes or both
model_gene_set <- if (exists("MODEL_GENE_SET")) MODEL_GENE_SET else "both"

# Return an expanded path, or "" when the value is empty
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

# Target gene file: a resolved path if set, else the user file, else the auto-generated file
resolve_target_gene_file_local <- function(resolved_var, user_var, auto_var, use_gene_set) {
  # Use the path already resolved by the config
  if (exists(resolved_var, inherits = TRUE)) {
    return(normalize_optional_path_local(get(resolved_var, inherits = TRUE)))
  }

  # User-supplied and auto-generated file paths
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

  # The user file wins; the auto file is used when its set is requested or the file exists
  if (nzchar(user_path)) {
    return(user_path)
  }
  if (use_gene_set || (nzchar(auto_path) && file.exists(auto_path))) {
    return(auto_path)
  }

  ""
}

# Print the number of training cells used
cat(sprintf("Using %d training cells (excluding %d val + %d test cells)\n",
            length(train_cells_for_hvg),
            sum(seurat_obj$data_split == "validation"),
            sum(seurat_obj$data_split == "test")))

# Empty placeholders for the gene lists
all_hvgs <- NULL
top_hvg_features <- NULL
hvg_genes <- NULL
random_genes <- NULL

# Interpret user-provided lists as TARGET gene lists. Predictor features (top HVGs)
# are computed from TRAINING data (no leakage) using FindVariableFeatures.
use_hvg_targets <- model_gene_set %in% c("HVG", "both")
use_random_targets <- model_gene_set %in% c("Random_genes", "both")
# Cancer mode reads its own target gene files
cancer_mode <- exists("ANALYSIS_MODE", inherits = TRUE) && identical(ANALYSIS_MODE, "cancer")

# Paths of the HVG and random target gene files
resolved_hvg_gene_file <- resolve_target_gene_file_local(
  "RESOLVED_HVG_GENE_FILE", "HVG_GENE_FILE", "AUTO_HVG_GENE_FILE", use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_local(
  "RESOLVED_RANDOM_GENE_FILE", "RANDOM_GENE_FILE", "AUTO_RANDOM_GENE_FILE", use_random_targets
)

# A set is used only when requested and its file exists
hvg_present <- use_hvg_targets && nzchar(resolved_hvg_gene_file) && file.exists(resolved_hvg_gene_file)
rand_present <- use_random_targets && nzchar(resolved_random_gene_file) && file.exists(resolved_random_gene_file)

# Stop if no target list is available
if (!hvg_present && !rand_present && !cancer_mode) {
  stop("No target gene list resolved. Provide HVG_GENE_FILE and/or RANDOM_GENE_FILE, or point INPUT_TARGET_GENES_DIR to combined pipeline outputs that contain the generated target-gene files.")
}

# Build the RNA predictor vocabulary from training data only.
DefaultAssay(seurat_train_subset) <- "RNA"
cat("Computing training-only RNA predictor vocabulary (no leakage)...\n")
seurat_train_subset <- FindVariableFeatures(
  seurat_train_subset,
  selection.method = "vst",
  nfeatures = N_VARIABLE_FEATURES,
  verbose = FALSE
)
all_hvgs <- VariableFeatures(seurat_train_subset)

# Locate shared/R from REPO_DIR when the config sets it, otherwise relative to this script
# Candidate shared/R folders
shared_r_dir <- if (exists("REPO_DIR", inherits = TRUE)) file.path(REPO_DIR, "shared", "R") else character(0)
shared_r_dir <- c(shared_r_dir, normalizePath(file.path(script_dir, c("../../shared/R", "../shared/R")), mustWork = FALSE))
# First one that holds rna_predictor_utils.R
predictor_utils <- file.path(shared_r_dir, "rna_predictor_utils.R")
predictor_utils <- predictor_utils[file.exists(predictor_utils)][1]
if (is.na(predictor_utils)) stop("RNA predictor utility not found under: ", paste(shared_r_dir, collapse = ", "))
source(predictor_utils)

# Predictor mode from the config, default "hvg"
predictor_mode <- if (exists("RNA_PREDICTOR_MODE", inherits = TRUE)) RNA_PREDICTOR_MODE else "hvg"
# Pick the RNA predictor genes on the training cells with the configured filters
predictor_result <- resolve_rna_predictor_vocabulary(
  seurat_train = seurat_train_subset,
  smoothed_train_rna = smoothed_train$rna_log1p,
  hvg_ranked = all_hvgs,
  mode = predictor_mode,
  n_hvg = N_HVG_FEATURES,
  provided_file = if (exists("RNA_PREDICTOR_GENE_FILE", inherits = TRUE)) RNA_PREDICTOR_GENE_FILE else "",
  min_detection = if (exists("RNA_PREDICTOR_MIN_DETECTION", inherits = TRUE)) RNA_PREDICTOR_MIN_DETECTION else 0.10,
  min_mean = if (exists("RNA_PREDICTOR_MIN_MEAN", inherits = TRUE)) RNA_PREDICTOR_MIN_MEAN else 0,
  min_variance = if (exists("RNA_PREDICTOR_MIN_VARIANCE", inherits = TRUE)) RNA_PREDICTOR_MIN_VARIANCE else 0,
  max_genes = if (exists("RNA_PREDICTOR_MAX_GENES", inherits = TRUE)) RNA_PREDICTOR_MAX_GENES else Inf,
  exclude_patterns = if (exists("RNA_PREDICTOR_EXCLUDE_PATTERNS", inherits = TRUE)) RNA_PREDICTOR_EXCLUDE_PATTERNS else character()
)
# Final predictor genes and the mode used
top_hvg_features <- predictor_result$genes
predictor_mode <- predictor_result$mode
cat(sprintf("✓ Selected %d RNA predictors using mode '%s'\n", length(top_hvg_features), predictor_mode))

# Save the ordered predictor vocabulary so the Python masked-model tokenizer
# has a fixed, checkable slot-to-gene mapping instead of depending on
# FindVariableFeatures() re-deriving the identical ranking every run.
vocab_file <- file.path(OUTPUT_FEATURES_DIR, "rna_predictor_vocabulary_ordered.txt")
writeLines(top_hvg_features, vocab_file)
cat(sprintf("✓ Saved ordered predictor vocabulary (%d genes): %s\n", length(top_hvg_features), vocab_file))
# Save the predictor filtering summary
write.csv(predictor_result$metrics,
          file.path(OUTPUT_FEATURES_DIR, "rna_predictor_filtering_summary.csv"),
          row.names = FALSE)

# Load target gene lists (user-supplied)
# Read the HVG target genes; stop if the resolved file is missing
if (hvg_present) {
  tgt <- readLines(resolved_hvg_gene_file)
  tgt <- tgt[nchar(tgt) > 0]
  hvg_genes <- unique(tgt)
  cat(sprintf("Loaded %d target genes from resolved HVG file (treated as targets): %s\n", length(hvg_genes), basename(resolved_hvg_gene_file)))
} else if (use_hvg_targets && nzchar(resolved_hvg_gene_file)) {
  stop(sprintf("Resolved HVG gene file does not exist: %s", resolved_hvg_gene_file))
}

# Read the random target genes; stop if the resolved file is missing
if (rand_present) {
  random_genes <- readLines(resolved_random_gene_file)
  random_genes <- unique(random_genes[nchar(random_genes) > 0])
  cat(sprintf("Loaded %d target genes from resolved random file: %s\n", length(random_genes), basename(resolved_random_gene_file)))
} else if (use_random_targets && nzchar(resolved_random_gene_file)) {
  stop(sprintf("Resolved random gene file does not exist: %s", resolved_random_gene_file))
}

# Create list of gene sets to process (these are TARGET sets)
# One entry per target set
gene_sets <- list()
if (!is.null(random_genes) && length(random_genes) > 0) gene_sets$Random_genes <- random_genes
if (!is.null(hvg_genes) && length(hvg_genes) > 0) gene_sets$HVG <- hvg_genes
# Cancer mode replaces them with one set per cancer target file, skipping comment lines
if (cancer_mode) {
  gene_sets <- lapply(ACTIVE_TARGET_GENE_FILES, function(path) {
    genes <- trimws(readLines(path.expand(path), warn = FALSE))
    unique(genes[nzchar(genes) & !startsWith(genes, "#")])
  })
}

# Print the size of each set
cat(sprintf("\nTotal gene sets to process: %d\n", length(gene_sets)))
for (set_name in names(gene_sets)) {
  cat(sprintf("  - %s: %d genes\n", set_name, length(gene_sets[[set_name]])))
}

# Assign colors for each gene set for plotting
geneset_colors <- setNames(colorblind_palette[seq_len(length(gene_sets))], names(gene_sets))

# ============================================================================
# FEATURE EXTRACTION FUNCTIONS
# ============================================================================

# Extract HVG expression features (excluding target gene)
extract_hvg_features <- function(gene_name, hvg_list, smoothed_data) {
  # Predictors: the RNA predictor genes minus the target itself, present in the data
  hvg_features <- setdiff(hvg_list, gene_name)
  all_gene_names <- rownames(smoothed_data$rna_log1p)
  hvg_features <- intersect(hvg_features, all_gene_names)
  
  if (length(hvg_features) == 0) {
    warning(sprintf("No HVG features available for gene %s", gene_name))
    return(NULL)
  }
  
  # Cells x genes matrix of smoothed log1p values
  hvg_matrix <- smoothed_data$rna_log1p[hvg_features, , drop = FALSE]
  hvg_matrix <- t(hvg_matrix)  # cells × genes
  return(hvg_matrix)
}

# Extract target gene expression
extract_gene_expression <- function(gene_name, smoothed_data) {
  # Return NULL if the gene is absent
  all_gene_names <- rownames(smoothed_data$rna_log1p)
  
  if (!gene_name %in% all_gene_names) {
    warning(sprintf("Gene %s not found in RNA data", gene_name))
    return(NULL)
  }
  
  # Smoothed log1p values of the target gene
  expression <- smoothed_data$rna_log1p[gene_name, ]
  as.numeric(expression)
}

# ============================================================================
# PROCESS EACH GENE SET
# ============================================================================
# Print the gene set banner
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("PROCESSING GENE SETS (RNA-ONLY)\n")
cat("=", rep("=", 70), "\n", sep = "")

# Storage for summary across gene sets
all_gene_sets_summary <- list()

for (set_name in names(gene_sets)) {
  cat(sprintf("\n\n>>> Processing gene set: %s (%d genes) <<<\n", 
              set_name, length(gene_sets[[set_name]])))
  cat(paste(rep("-", 70), collapse = ""), "\n")
  
  # Target genes of this set
  target_genes <- gene_sets[[set_name]]
  
  # Create output directory for this gene set
  set_output_dir <- file.path(OUTPUT_FEATURES_DIR, set_name)
  if (!dir.exists(set_output_dir)) {
    dir.create(set_output_dir, recursive = TRUE)
    cat(sprintf("Created output directory: %s\n", set_output_dir))
  }
  
  # Check which target genes exist in the RNA data
  all_gene_names <- rownames(smoothed_train$rna_log1p)
  valid_target_genes <- intersect(target_genes, all_gene_names)
  missing_genes <- setdiff(target_genes, all_gene_names)
  
  if (length(missing_genes) > 0) {
    cat(sprintf("\nWarning: %d target genes not found in RNA data:\n", length(missing_genes)))
    cat(paste(head(missing_genes, 10), collapse = ", "), "\n")
    if (length(missing_genes) > 10) cat("... and", length(missing_genes) - 10, "more\n")
  }
  
  # Skip the set if no target is present
  if (length(valid_target_genes) == 0) {
    cat(sprintf("ERROR: No genes in %s set found in RNA data. Skipping.\n", set_name))
    next
  }
  
  cat(sprintf("\nTarget genes found in RNA data: %d\n", length(valid_target_genes)))
  
  # Extract features for all genes
  cat("\n=== Extracting HVG features for each gene ===\n")
  
  # Features per gene, with progress printed every 5%
  gene_features <- list()
  n_genes <- length(valid_target_genes)
  progress_interval <- max(1, floor(n_genes / 20))
  
  for (i in seq_along(valid_target_genes)) {
    gene_name <- valid_target_genes[i]
    
    if (i %% progress_interval == 0 || i == n_genes) {
      cat(sprintf("  [%d/%d] %.1f%% complete\r", i, n_genes, 100 * i / n_genes))
    }
    
    tryCatch({
      # Extract features
      train_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_train)
      val_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_val)
      test_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_test)
      
      # Extract targets
      train_y <- extract_gene_expression(gene_name, smoothed_train)
      val_y <- extract_gene_expression(gene_name, smoothed_val)
      test_y <- extract_gene_expression(gene_name, smoothed_test)
      
      # Store X, y and cells per split for this gene
      gene_features[[gene_name]] <- list(
        gene_name = gene_name,
        n_hvg_features = ncol(train_hvgs),
        n_total_features = ncol(train_hvgs),
        hvg_feature_names = colnames(train_hvgs),
        
        train = list(
          X = train_hvgs,
          y = train_y,
          cells = smoothed_train$cells
        ),
        validation = list(
          X = val_hvgs,
          y = val_y,
          cells = smoothed_val$cells
        ),
        test = list(
          X = test_hvgs,
          y = test_y,
          cells = smoothed_test$cells
        )
      )
    # Report a failed gene and continue
    }, error = function(e) {
      cat(sprintf("\nWarning: Failed for gene %s: %s\n", gene_name, e$message))
    })
  }
  
  cat("\n")
  
  # Remove any failed genes
  gene_features <- gene_features[!sapply(gene_features, is.null)]
  
  # Summary
  cat(sprintf("\n=== Feature Extraction Summary for %s ===\n", set_name))
  cat(sprintf("Successfully extracted features for %d genes\n", length(gene_features)))
  
  if (length(gene_features) > 0) {
    # Print the median and range of the feature count
    n_hvg_features_vec <- sapply(gene_features, function(x) x$n_hvg_features)
    
    cat(sprintf("\nHVG features per gene:\n"))
    cat(sprintf("  Median: %.0f\n", median(n_hvg_features_vec)))
    cat(sprintf("  Range: [%d, %d]\n", min(n_hvg_features_vec), max(n_hvg_features_vec)))
    
    # Example
    first_gene <- gene_features[[1]]
    cat(sprintf("\nExample: Gene '%s'\n", first_gene$gene_name))
    cat(sprintf("  Train: %d cells × %d features\n", 
                nrow(first_gene$train$X), ncol(first_gene$train$X)))
  }
  
  # Save features
  cat("\n=== Saving extracted features ===\n")
  
  output_file <- file.path(set_output_dir, "gene_specific_features.rds")
  saveRDS(gene_features, output_file)
  cat(sprintf("Saved: %s\n", output_file))
  
  # Save metadata
  if (length(gene_features) > 0) {
    # One row per gene: feature count, cells per split, training mean and variance of y
    feature_metadata <- data.frame(
      gene_name = names(gene_features),
      n_hvg_features = sapply(gene_features, function(x) x$n_hvg_features),
      n_total_features = sapply(gene_features, function(x) x$n_total_features),
      n_train_cells = sapply(gene_features, function(x) nrow(x$train$X)),
      n_val_cells = sapply(gene_features, function(x) nrow(x$validation$X)),
      n_test_cells = sapply(gene_features, function(x) nrow(x$test$X)),
      mean_train_expr = sapply(gene_features, function(x) mean(x$train$y)),
      var_train_expr = sapply(gene_features, function(x) var(x$train$y)),
      stringsAsFactors = FALSE
    )
    
    metadata_file <- file.path(set_output_dir, "gene_features_metadata.csv")
    write.csv(feature_metadata, metadata_file, row.names = FALSE)
    cat(sprintf("Saved metadata: %s\n", metadata_file))
    
    # Keep for the plots
    all_gene_sets_summary[[set_name]] <- feature_metadata
  }
  
  # Save parameters
  params <- list(
    gene_set = set_name,
    feature_type = "RNA_only",
    n_hvg_features = length(top_hvg_features),
    rna_predictor_mode = predictor_mode,
    rna_predictor_vocabulary = vocab_file,
    n_genes_extracted = length(gene_features),
    seed = feature_seed,
    extraction_date = Sys.time(),
    dim_reduction_method = DIM_REDUCTION_METHOD
  )
  
  params_file <- file.path(set_output_dir, "feature_extraction_params.rds")
  saveRDS(params, params_file)
  cat(sprintf("Saved parameters: %s\n", params_file))
  
  cat(sprintf("\n>>> Completed %s gene set <<<\n", set_name))
}

# ============================================================================
# GENERATE PLOTS
# ============================================================================
cat("\n=== Generating plots ===\n\n")

# Combine all gene set summaries
if (length(all_gene_sets_summary) > 0) {
  
  combined_summary <- do.call(rbind, lapply(names(all_gene_sets_summary), function(set) {
    df <- all_gene_sets_summary[[set]]
    df$gene_set <- set
    df
  }))
  
  # ----------------------------------------------------------------------------
  # 1. TARGET GENE EXPRESSION DISTRIBUTION
  # ----------------------------------------------------------------------------
  # Histogram of training mean expression of the targets, per set
  p_expr_dist <- ggplot(combined_summary, aes(x = mean_train_expr, fill = gene_set)) +
    geom_histogram(bins = 30, alpha = 0.7, color = "black", position = "identity") +
    scale_fill_manual(values = geneset_colors, name = "Gene Set") +
    labs(
      x = "Mean Expression (log1p CPM)",
      y = "Number of Genes",
      title = "Target Gene Expression Distribution",
      subtitle = sprintf("%s | Training data", SAMPLE_NAME)
    ) +
    theme_pub() +
    facet_wrap(~ gene_set, ncol = 2)
  
  save_plot(p_expr_dist, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_target_expression_distribution")),
            width = 12, height = 5)
  
  # ----------------------------------------------------------------------------
  # 2. EXPRESSION VARIANCE DISTRIBUTION
  # ----------------------------------------------------------------------------
  # Histogram of training variance of the targets, per set
  p_var_dist <- ggplot(combined_summary, aes(x = log10(var_train_expr + 0.01), fill = gene_set)) +
    geom_histogram(bins = 30, alpha = 0.7, color = "black", position = "identity") +
    scale_fill_manual(values = geneset_colors, name = "Gene Set") +
    labs(
      x = "Log10 Expression Variance",
      y = "Number of Genes",
      title = "Target Gene Variance Distribution",
      subtitle = sprintf("%s | Training data", SAMPLE_NAME)
    ) +
    theme_pub() +
    facet_wrap(~ gene_set, ncol = 2)
  
  save_plot(p_var_dist, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_target_variance_distribution")),
            width = 12, height = 5)
  
  # ----------------------------------------------------------------------------
  # 3. MEAN VS VARIANCE SCATTER
  # ----------------------------------------------------------------------------
  # Mean vs variance of the targets
  p_mean_var <- ggplot(combined_summary, aes(x = mean_train_expr, y = log10(var_train_expr + 0.01), 
                                             color = gene_set)) +
    geom_point(alpha = 0.6, size = 2) +
    scale_color_manual(values = geneset_colors, name = "Gene Set") +
    labs(
      x = "Mean Expression (log1p CPM)",
      y = "Log10 Expression Variance",
      title = "Target Gene Mean vs Variance",
      subtitle = sprintf("%s | Training data", SAMPLE_NAME)
    ) +
    theme_pub()
  
  save_plot(p_mean_var, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_target_mean_vs_variance")),
            width = 10, height = 8)
  
  # ----------------------------------------------------------------------------
  # 4. FEATURE COUNT SUMMARY
  # ----------------------------------------------------------------------------
  # Number of targets and feature counts per set
  feature_summary <- combined_summary %>%
    group_by(gene_set) %>%
    summarise(
      n_genes = n(),
      mean_features = mean(n_hvg_features),
      min_features = min(n_hvg_features),
      max_features = max(n_hvg_features),
      .groups = "drop"
    )
  
  # Bar plot of targets per set
  p_feature_count <- ggplot(feature_summary, aes(x = gene_set, y = n_genes, fill = gene_set)) +
    geom_col(color = "black", alpha = 0.8, width = 0.6) +
    geom_text(aes(label = n_genes), vjust = -0.5, size = 5, fontface = "bold") +
    scale_fill_manual(values = geneset_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(
      x = "Gene Set",
      y = "Number of Target Genes",
      title = "Target Genes per Gene Set",
      subtitle = sprintf("%s | HVG features: %d", SAMPLE_NAME, N_HVG_FEATURES)
    ) +
    theme_pub() +
    theme(legend.position = "none")
  
  save_plot(p_feature_count, 
            file.path(plots_dir, paste0(SAMPLE_NAME, "_target_genes_per_set")),
            width = 8, height = 6)
  
  # ----------------------------------------------------------------------------
  # 5. SAMPLE FEATURE MATRIX HEATMAP (first 20 genes, first 50 cells)
  # ----------------------------------------------------------------------------
  # Get first gene set's features
  first_set <- names(all_gene_sets_summary)[1]
  features_file <- file.path(OUTPUT_FEATURES_DIR, first_set, "gene_specific_features.rds")
  
  if (file.exists(features_file)) {
    sample_features <- readRDS(features_file)
    
    if (length(sample_features) > 0) {
      # Get first gene's feature matrix
      first_gene <- sample_features[[1]]
      # First 50 cells and first 20 features of the first gene
      sample_X <- first_gene$train$X[1:min(50, nrow(first_gene$train$X)), 
                                     1:min(20, ncol(first_gene$train$X))]
      
      # Convert to long format for heatmap
      heatmap_df <- as.data.frame(sample_X) %>%
        mutate(cell = row_number()) %>%
        tidyr::pivot_longer(-cell, names_to = "feature", values_to = "expression")
      
      # Heatmap of the sample feature matrix
      p_heatmap <- ggplot(heatmap_df, aes(x = feature, y = cell, fill = expression)) +
        geom_tile() +
        scale_fill_viridis_c(option = "viridis", name = "Expression") +
        labs(
          x = "HVG Feature",
          y = "Cell",
          title = sprintf("Sample Feature Matrix: %s", first_gene$gene_name),
          subtitle = sprintf("First 50 cells × 20 HVG features")
        ) +
        theme_pub() +
        theme(
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()
        )
      
      save_plot(p_heatmap, 
                file.path(plots_dir, paste0(SAMPLE_NAME, "_sample_feature_matrix")),
                width = 12, height = 8)
    }
  }
}

# ============================================================================
# FINAL SUMMARY
# ============================================================================
# Print the completion banner
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 040 COMPLETE (scRNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Gene-specific RNA expression features extracted successfully\n\n")

# Print the genes processed per set
cat("Summary by gene set:\n")
for (set_name in names(gene_sets)) {
  set_output_dir <- file.path(OUTPUT_FEATURES_DIR, set_name)
  feature_file <- file.path(set_output_dir, "gene_specific_features.rds")
  
  if (file.exists(feature_file)) {
    features <- readRDS(feature_file)
    cat(sprintf("  %s: %d genes processed\n", set_name, length(features)))
  }
}

# Print the key parameters
cat("\nKey parameters:\n")
cat(sprintf("  - Feature type: RNA expression only\n"))
cat(sprintf("  - RNA predictor mode: %s\n", predictor_mode))
cat(sprintf("  - RNA predictors before per-target exclusion: %d\n", length(top_hvg_features)))
cat(sprintf("  - Dimensionality reduction: %s\n", DIMRED_METHOD_SUFFIX))
cat(sprintf("  - Random seed: %d\n", feature_seed))
cat(sprintf("  - Total train cells: %d\n", length(smoothed_train$cells)))
cat(sprintf("  - Total validation cells: %d\n", length(smoothed_val$cells)))
cat(sprintf("  - Total test cells: %d\n", length(smoothed_test$cells)))

# Print the output files per set
cat("\nOutput structure:\n")
for (set_name in names(gene_sets)) {
  cat(sprintf("  %s/\n", set_name))
  cat("    - gene_specific_features.rds\n")
  cat("    - gene_features_metadata.csv\n")
  cat("    - feature_extraction_params.rds\n")
}

# Print the saved plots
cat("\nPublication-ready plots saved:\n")
cat(sprintf("  - %s_target_expression_distribution.pdf/png\n", SAMPLE_NAME))
cat(sprintf("  - %s_target_variance_distribution.pdf/png\n", SAMPLE_NAME))
cat(sprintf("  - %s_target_mean_vs_variance.pdf/png\n", SAMPLE_NAME))
cat(sprintf("  - %s_target_genes_per_set.pdf/png\n", SAMPLE_NAME))
cat(sprintf("  - %s_sample_feature_matrix.pdf/png\n", SAMPLE_NAME))

# Print how leakage is avoided
cat("\nIMPORTANT NOTES:\n")
cat("  ✓ Target gene is EXCLUDED from HVG features to prevent data leakage\n")
cat("  ✓ HVGs computed from TRAINING data only\n")
cat("  ✓ All feature matrices are in (cells × features) format\n")

# Point to the next step
cat("\nNext: Run 05_linear_tree_models.R\n")
