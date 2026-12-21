# ============================================================================
# Step 02: Data Splitting for Gene Prediction
# ============================================================================
# This script splits preprocessed data into train/validation/test sets.
# It reads configuration from config.R.
#
# Input: Preprocessed Seurat object from Step_01
# Output: Seurat object with split labels + split indices
#
# Usage:
#   1. Ensure config.R is properly configured
#   2. Run: Rscript 02_data_splitting.R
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

# TRUE when Step 02b must run: RUN_TARGET_GENE_SELECTION if set, otherwise when a needed target gene file is not given
should_run_target_gene_selection <- function() {
  # Explicit setting in the config wins
  if (exists("RUN_TARGET_GENE_SELECTION", inherits = TRUE)) {
    return(isTRUE(get("RUN_TARGET_GENE_SELECTION", inherits = TRUE)))
  }

  # First element of a path setting, trimmed; "" when missing or empty
  normalize_optional_path_local <- function(path_value) {
    if (is.null(path_value) || length(path_value) == 0) {
      return("")
    }

    path_value <- trimws(as.character(path_value[[1]]))
    if (!nzchar(path_value)) {
      return("")
    }

    path_value
  }

  # Gene sets to model and the target gene files of the config
  model_gene_set <- if (exists("MODEL_GENE_SET", inherits = TRUE)) MODEL_GENE_SET else "both"
  hvg_path <- if (exists("HVG_GENE_FILE", inherits = TRUE)) HVG_GENE_FILE else ""
  random_path <- if (exists("RANDOM_GENE_FILE", inherits = TRUE)) RANDOM_GENE_FILE else ""

  # A gene set needs selection when it is modeled and has no file
  need_hvg <- model_gene_set %in% c("HVG", "both") &&
    !nzchar(normalize_optional_path_local(hvg_path))
  need_random <- model_gene_set %in% c("Random_genes", "both") &&
    !nzchar(normalize_optional_path_local(random_path))

  need_hvg || need_random
}

# Path of 02b_select_target_genes.R: next to this script, in R/, or in the repository's combined/R
resolve_target_gene_script <- function() {
  candidate_paths <- c(
    file.path(script_dir, "02b_select_target_genes.R"),
    file.path(script_dir, "R", "02b_select_target_genes.R")
  )

  if (exists("REPO_DIR", inherits = TRUE) && nzchar(REPO_DIR)) {
    candidate_paths <- c(
      candidate_paths,
      file.path(REPO_DIR, "combined", "R", "02b_select_target_genes.R")
    )
  }

  # First existing candidate; error listing the paths checked
  existing_paths <- candidate_paths[file.exists(candidate_paths)]
  if (length(existing_paths) == 0) {
    stop(
      "Could not locate 02b_select_target_genes.R.\n",
      "Checked:\n  - ",
      paste(candidate_paths, collapse = "\n  - ")
    )
  }

  normalizePath(existing_paths[[1]], mustWork = TRUE)
}

# ============================================================================
# LOAD REQUIRED LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

# Create output directories
# Output folders of the config
create_output_directories()

cat("\n")
# Step banner
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 02: Data Splitting\n")
cat("=", rep("=", 70), "\n\n", sep = "")

# ============================================================================
# LOAD PREPROCESSED DATA
# ============================================================================
cat("=== Loading preprocessed data ===\n\n")

# Input file from Step 01
input_file <- file.path(
  OUTPUT_SEURAT_DIR, 
  paste0(SAMPLE_NAME, "_seurat_multiome_processed.rds")
)

if (!file.exists(input_file)) {
  stop(sprintf("ERROR: Input file not found: %s\nPlease run Step 01 first.", input_file))
}

cat(sprintf("Loading: %s\n", input_file))
seurat_obj <- readRDS(input_file)

cat(sprintf("Loaded object: %d cells, %d genes, %d peaks\n\n", 
            ncol(seurat_obj), 
            nrow(seurat_obj[["RNA"]]),
            nrow(seurat_obj[["ATAC"]])))

# ============================================================================
# DEFINE DATA SPLITS
# ============================================================================
cat("=== Creating train/validation/test splits ===\n\n")

# Get all cell barcodes
all_cells <- colnames(seurat_obj)
n_cells <- length(all_cells)

# Split file from another context, if set in the config
split_from_file <- if (exists("SPLIT_FROM_FILE", inherits = TRUE)) SPLIT_FROM_FILE else ""
if (nzchar(split_from_file)) {
  # Split labels of each cell from another context's cell_data_splits.csv (e.g. its whole tissue)
  inherited <- read.csv(split_from_file, stringsAsFactors = FALSE)
  inherited_split <- inherited$data_split[match(all_cells, inherited$cell_barcode)]
  if (anyNA(inherited_split)) stop(sum(is.na(inherited_split)), " cells are not in ", split_from_file)
  cat(sprintf("Split labels from: %s\n\n", split_from_file))
  train_idx <- which(inherited_split == "train")
  val_idx <- which(inherited_split == "validation")
  test_idx <- which(inherited_split == "test")
} else {
  # Set seed for reproducibility
  set.seed(SEED_SPLIT)

  # Calculate number of cells for each split
  n_train <- floor(SPLIT_TRAIN * n_cells)
  n_val <- floor(SPLIT_VAL * n_cells)
  n_test <- n_cells - n_train - n_val  # Remainder goes to test

  # Shuffle and split
  shuffled_idx <- sample(1:n_cells, size = n_cells, replace = FALSE)

  # seq_len gives an empty index for a split with 0 cells (e.g. SPLIT_VAL = 0)
  train_idx <- shuffled_idx[seq_len(n_train)]
  val_idx <- shuffled_idx[n_train + seq_len(n_val)]
  test_idx <- shuffled_idx[n_train + n_val + seq_len(n_test)]
}

# Add split labels to Seurat object metadata
seurat_obj$data_split <- NA
seurat_obj$data_split[train_idx] <- "train"
seurat_obj$data_split[val_idx] <- "validation"
seurat_obj$data_split[test_idx] <- "test"

# ============================================================================
# PRINT SPLIT SUMMARY
# ============================================================================
cat("Split configuration:\n")
cat(sprintf("  Target: Train=%.0f%%, Validation=%.0f%%, Test=%.0f%%\n",
            SPLIT_TRAIN * 100, SPLIT_VAL * 100, SPLIT_TEST * 100))
cat(sprintf("  Random seed: %d\n\n", SEED_SPLIT))

cat("Split results:\n")
cat(sprintf("  Train:       %5d cells (%5.1f%%)\n", 
            length(train_idx), 100 * length(train_idx) / n_cells))
cat(sprintf("  Validation:  %5d cells (%5.1f%%)\n", 
            length(val_idx), 100 * length(val_idx) / n_cells))
cat(sprintf("  Test:        %5d cells (%5.1f%%)\n", 
            length(test_idx), 100 * length(test_idx) / n_cells))
cat(sprintf("  Total:       %5d cells\n", n_cells))

# Verify no overlap
all_split_idx <- c(train_idx, val_idx, test_idx)
if (length(unique(all_split_idx)) != n_cells) {
  stop("ERROR: Split indices have overlap or missing cells!")
}
cat("\nVerification: ✓ No overlap between splits\n")

# ============================================================================
# SAVE OUTPUTS
# ============================================================================
cat("\n=== Saving split information ===\n\n")

# 1. Save updated Seurat object with split labels
seurat_output_file <- file.path(
  OUTPUT_SPLITS_DIR, 
  paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds")
)
saveRDS(seurat_obj, seurat_output_file)
cat(sprintf("Saved: %s\n", seurat_output_file))

# 2. Save split indices as CSV for easy access
split_df <- data.frame(
  cell_barcode = colnames(seurat_obj),
  data_split = seurat_obj$data_split,
  stringsAsFactors = FALSE
)
csv_file <- file.path(OUTPUT_SPLITS_DIR, "cell_data_splits.csv")
write.csv(split_df, csv_file, row.names = FALSE)
cat(sprintf("Saved: %s\n", csv_file))

# 3. Save split indices as RDS for faster loading in R
split_list <- list(
  train = train_idx,
  validation = val_idx,
  test = test_idx,
  config = list(
    sample_name = SAMPLE_NAME,
    split_train = SPLIT_TRAIN,
    split_val = SPLIT_VAL,
    split_test = SPLIT_TEST,
    seed = SEED_SPLIT,
    n_cells = n_cells
  )
)
indices_file <- file.path(OUTPUT_SPLITS_DIR, "split_indices.rds")
saveRDS(split_list, indices_file)
cat(sprintf("Saved: %s\n", indices_file))

# 4. Save split summary as CSV
summary_df <- data.frame(
  split = c("train", "validation", "test", "total"),
  n_cells = c(length(train_idx), length(val_idx), length(test_idx), n_cells),
  percentage = c(
    100 * length(train_idx) / n_cells,
    100 * length(val_idx) / n_cells,
    100 * length(test_idx) / n_cells,
    100
  ),
  stringsAsFactors = FALSE
)
summary_file <- file.path(OUTPUT_SPLITS_DIR, "split_summary.csv")
write.csv(summary_df, summary_file, row.names = FALSE)
cat(sprintf("Saved: %s\n", summary_file))

# ============================================================================
# OPTIONAL TARGET GENE GENERATION
# ============================================================================
if (should_run_target_gene_selection()) {
  target_gene_script <- resolve_target_gene_script()
  cat("\n")
  cat("=", rep("=", 70), "\n", sep = "")
  cat("AUTO TARGET GENE SELECTION\n")
  cat("=", rep("=", 70), "\n\n", sep = "")
  cat("Required target gene file(s) are missing from config.R.\n")
  cat("Running 02b_select_target_genes.R automatically using the newly created splits.\n\n")
  cat("Resolved target gene script:", target_gene_script, "\n\n")
  source(target_gene_script, local = new.env())
} else {
  cat("\n[INFO] Using provided target gene list(s); automatic Step 02b generation skipped.\n")
}

# ============================================================================
# COMPLETION MESSAGE
# ============================================================================
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 02 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Output files:\n")
cat(sprintf("  - %s (Seurat object with split labels)\n", basename(seurat_output_file)))
cat(sprintf("  - %s (cell barcode to split mapping)\n", basename(csv_file)))
cat(sprintf("  - %s (train/val/test indices)\n", basename(indices_file)))
cat(sprintf("  - %s (split statistics)\n", basename(summary_file)))

cat("\nNext step: Run 03_metacell_creation_pca_lsi.R\n")
