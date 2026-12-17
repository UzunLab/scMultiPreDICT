# ============================================================================
# Step 11: Export Gene-Specific Features for Native Python/PyTorch Models
# ============================================================================
# Standalone addition (new script, nothing else edited), same convention as
# 10_xgboost_model.R. Bridge step for the MLP and ResNet models:
# they're native PyTorch scripts (not reticulate) and can't read the .rds
# files Step_040 produces, so this dumps each gene's feature matrices to
# plain CSV.
#
# This arm has no genomic-position concept (RNA-only: every feature is
# another gene's expression, per rna_only/R/04_feature_extraction.R's actual
# field names — n_hvg_features/hvg_feature_names, no peaks at all), so
# feature_metadata.csv here is simpler than combined's/atac_only's: every
# feature is Feature_Type = "hvg" with no genomic coordinates. Exported for
# consistency (the same file shape in every arm)
# even though there's nothing to parse here.
#
# Input:  Gene-specific features from Step_040 (same feature files 05/10 read)
# Output: features_extracted_pytorch/<sample>/... — one folder per gene:
#           train.csv, val.csv, test.csv   (cell_id, y, then feature columns)
#           feature_metadata.csv           (per-feature type; NA coordinates)
#           export_metadata.csv            (gene-level counts, one row)
#
# Usage:
#   export SCMULTIPREDICT_CONFIG=/path/to/your/config.R
#   Rscript rna_only/R/11_export_features_for_pytorch.R
# ============================================================================

# ----------------------------------------------------------------------------
# Locate + source config.R (identical boilerplate to every other step script)
# ----------------------------------------------------------------------------
# Folder of this script, taken from the --file= argument ("." if not run with Rscript)
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  return(".")
}
script_dir <- get_script_dir()

# Path given in SCMULTIPREDICT_CONFIG (empty if not set)
env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
# Use the external config if one was given, else the config next to this script
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) {
    config_path <- "config_template.R"
  }
}

# Stop if no config file was found
if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

# Load the config settings
cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Make the output folders defined in the config
create_output_directories()

# Gene set from SCMULTIPREDICT_GENE_SET, else the config
GENE_SET <- trimws(Sys.getenv("SCMULTIPREDICT_GENE_SET", unset = as.character(MODEL_GENE_SET)))

# Print the run settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 110: Export Features for PyTorch (MLP/ResNet, RNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Sample: %s | Gene set to process: %s\n", SAMPLE_NAME, GENE_SET))

# ============================================================================
# HELPERS
# ============================================================================
# Per-feature metadata: every feature is an HVG with NA coordinates
build_feature_metadata <- function(feature_names) {
  data.frame(
    Feature = feature_names, Feature_Type = "hvg",
    Chr = NA_character_, Start = NA_real_, End = NA_real_, Midpoint = NA_real_,
    stringsAsFactors = FALSE
  )
}

write_split_csv <- function(split_data, out_path) {
  # Cell ID, target and feature columns
  df <- data.frame(cell_id = split_data$cells, y = split_data$y,
                    as.data.frame(as.matrix(split_data$X), check.names = FALSE),
                    check.names = FALSE)
  utils::write.csv(df, out_path, row.names = FALSE)
}

# Check the splits and drop the target gene from the predictors
remove_target_predictor <- function(gene_data, gene_name) {
  # Stop if training feature names are missing or duplicated
  feature_names <- colnames(gene_data$train$X)
  if (is.null(feature_names) || anyDuplicated(feature_names)) {
    stop(sprintf("Predictors for %s must have unique, non-missing column names.", gene_name), call. = FALSE)
  }
  # Stop if any split is empty, has different columns, mismatched lengths or non-finite values
  for (split_name in c("train", "validation", "test")) {
    split_data <- gene_data[[split_name]]
    if (nrow(split_data$X) == 0L || ncol(split_data$X) == 0L) {
      stop(sprintf("%s predictors are empty for %s.", split_name, gene_name), call. = FALSE)
    }
    if (!identical(colnames(split_data$X), feature_names)) {
      stop(sprintf("%s feature columns/order do not match training data for %s.", split_name, gene_name), call. = FALSE)
    }
    if (length(split_data$y) != nrow(split_data$X) || length(split_data$cells) != nrow(split_data$X)) {
      stop(sprintf("%s X/y/cell lengths do not match for %s.", split_name, gene_name), call. = FALSE)
    }
    if (!all(is.finite(as.matrix(split_data$X))) || !all(is.finite(split_data$y))) {
      stop(sprintf("%s predictors or outcomes contain non-finite values for %s.", split_name, gene_name), call. = FALSE)
    }
  }
  # Drop the target gene column from every split
  keep <- feature_names != gene_name
  if (any(!keep)) {
    cat(sprintf("  Removing target gene '%s' from exported predictors\n", gene_name))
    for (split_name in c("train", "validation", "test")) {
      gene_data[[split_name]]$X <- gene_data[[split_name]]$X[, keep, drop = FALSE]
    }
  }
  # Stop if no predictor is left
  if (ncol(gene_data$train$X) == 0L) {
    stop(sprintf("No predictor features remain after removing target gene '%s'.", gene_name), call. = FALSE)
  }
  gene_data
}

# Write train/val/test CSVs and metadata for one gene
export_one_gene <- function(gene_data, gene_name, gene_output_dir) {
  # Drop the target gene and make the gene folder
  gene_data <- remove_target_predictor(gene_data, gene_name)
  dir.create(gene_output_dir, showWarnings = FALSE, recursive = TRUE)

  # One CSV per split
  write_split_csv(gene_data$train, file.path(gene_output_dir, "train.csv"))
  write_split_csv(gene_data$validation, file.path(gene_output_dir, "val.csv"))
  write_split_csv(gene_data$test, file.path(gene_output_dir, "test.csv"))

  # Per-feature type (all HVG)
  feature_metadata <- build_feature_metadata(colnames(gene_data$train$X))
  utils::write.csv(feature_metadata, file.path(gene_output_dir, "feature_metadata.csv"), row.names = FALSE)

  # One-row table of feature and cell counts
  export_metadata <- data.frame(
    Gene = gene_name,
    N_Total_Features = ncol(gene_data$train$X),
    N_Peaks = 0L,
    N_HVG_Features = ncol(gene_data$train$X),
    N_Train_Cells = nrow(gene_data$train$X),
    N_Val_Cells = nrow(gene_data$validation$X),
    N_Test_Cells = nrow(gene_data$test$X),
    Exported_At = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  utils::write.csv(export_metadata, file.path(gene_output_dir, "export_metadata.csv"), row.names = FALSE)

  invisible(TRUE)
}

# ============================================================================
# MAIN EXECUTION
# ============================================================================
# No ATAC_FEATURE_APPROACH_LABEL for this arm — OUTPUT_FEATURES_DIR is used
# exactly as Step_050 uses it (same as 10_xgboost_model.R).
input_dir <- OUTPUT_FEATURES_DIR

# Export folder for this sample and parameters
output_dir <- path.expand(file.path(
  BASE_OUTPUT_DIR, "features_extracted_pytorch", SAMPLE_NAME, DIMRED_METHOD_SUFFIX,
  METACELL_PARAM_DIR, FEATURE_PARAM_DIR
))

# Print the input and output folders
cat(sprintf("\nInput directory: %s\n", input_dir))
cat(sprintf("Output directory: %s\n", output_dir))

# Gene sets with a feature file in the input folder
candidate_dirs <- list.dirs(input_dir, recursive = FALSE, full.names = TRUE)
available_gene_sets <- basename(candidate_dirs[
  file.exists(file.path(candidate_dirs, "gene_specific_features.rds"))
])
available_gene_sets <- sort(unique(available_gene_sets))
# Keep all gene sets or only the one set in the config
gene_sets_to_process <- if (identical(GENE_SET, "both")) {
  available_gene_sets
} else {
  intersect(available_gene_sets, GENE_SET)
}

# Stop if no gene set is available
if (length(gene_sets_to_process) == 0) {
  stop("No gene sets found! Please run Step_040 (feature extraction) first.")
}

cat(sprintf("\nAvailable gene sets: %s\n", paste(available_gene_sets, collapse = ", ")))
cat(sprintf("Gene sets to process: %s\n", paste(gene_sets_to_process, collapse = ", ")))

# Count of failed genes over all gene sets
total_failed <- 0L
# Export each gene set
for (gene_set_name in gene_sets_to_process) {
  # Print a header for this gene set
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Exporting Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")

  # Feature file and output folder for this gene set
  feature_file <- file.path(input_dir, gene_set_name, "gene_specific_features.rds")
  set_output_dir <- file.path(output_dir, gene_set_name)

  # Load the per-gene features; stop if empty
  cat(sprintf("\nLoading features from: %s\n", feature_file))
  gene_features <- readRDS(feature_file)
  cat(sprintf("Loaded features for %d genes\n", length(gene_features)))
  if (length(gene_features) == 0L) {
    stop(sprintf("Feature file contains no genes: %s", feature_file), call. = FALSE)
  }

  # Export each gene; count successes and failures
  n_exported <- 0
  n_failed <- 0
  for (gene_name in names(gene_features)) {
    result <- tryCatch({
      export_one_gene(gene_features[[gene_name]], gene_name, file.path(set_output_dir, gene_name))
      TRUE
    }, error = function(e) {
      cat(sprintf("  FAILED to export %s: %s\n", gene_name, conditionMessage(e)))
      FALSE
    })
    if (isTRUE(result)) n_exported <- n_exported + 1 else n_failed <- n_failed + 1
  }

  # Print the export counts
  cat(sprintf("\nExported %d/%d genes to: %s\n", n_exported, length(gene_features), set_output_dir))
  if (n_failed > 0) cat(sprintf("WARNING: %d gene(s) failed to export.\n", n_failed))
  total_failed <- total_failed + n_failed
}

# Stop with an error if any gene failed
if (total_failed > 0L) {
  stop(sprintf("PyTorch feature export failed for %d gene(s). Review the job log.", total_failed), call. = FALSE)
}

# Print the completion message
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 110 COMPLETE — feature export finished (RNA-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Output directory:", output_dir, "\n\n")
cat("Next: run the native PyTorch MLP/ResNet scripts against this export.\n\n")
