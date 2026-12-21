# ============================================================================
# Step 11: Export Gene-Specific Features for Native Python/PyTorch Models
# ============================================================================
# Standalone addition (new script, nothing else edited), same convention as
# 10_xgboost_model.R. Bridge step for the MLP and ResNet models:
# they're native PyTorch scripts (not reticulate) and can't read the .rds
# files Step_040 produces, so this dumps each gene's feature matrices to
# plain CSV, plus a feature_metadata.csv with genomic coordinates parsed
# from peak names like "chr4-117678239-117678528" — every feature in this
# arm is an ATAC peak (per atac_only/R/04_feature_extraction.R's real field
# names: n_peaks/peak_names, no n_hvg_features at all), so every row here is
# Feature_Type = "peak".
#
# Input:  Gene-specific features from Step_040 (same feature files 05/10 read)
# Output: features_extracted_pytorch/<sample>/... — one folder per gene:
#           train.csv, val.csv, test.csv   (cell_id, y, then feature columns)
#           feature_metadata.csv           (per-feature type + genomic coords)
#           export_metadata.csv            (gene-level counts, one row)
#
# Usage:
#   export SCMULTIPREDICT_CONFIG=/path/to/your/config.R
#   Rscript atac_only/R/11_export_features_for_pytorch.R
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
cat("STEP 110: Export Features for PyTorch (MLP/ResNet, ATAC-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Sample: %s | Gene set to process: %s\n", SAMPLE_NAME, GENE_SET))

# ============================================================================
# HELPERS
# ============================================================================

#' Parse "chr-start-end" peak names into genomic coordinates.
parse_peak_coords <- function(feature_names) {
  # Split each name into chr, start and end
  m <- regmatches(feature_names, regexec("^(.+)-([0-9]+)-([0-9]+)$", feature_names))
  chr   <- vapply(m, function(x) if (length(x) == 4) x[2] else NA_character_, character(1))
  start <- vapply(m, function(x) if (length(x) == 4) as.numeric(x[3]) else NA_real_, numeric(1))
  end   <- vapply(m, function(x) if (length(x) == 4) as.numeric(x[4]) else NA_real_, numeric(1))
  # Return coordinates and midpoints
  list(chr = chr, start = start, end = end, midpoint = (start + end) / 2)
}


# First value of a target-gene metadata field, or the default if missing
get_target_metadata_value <- function(target_metadata, name, default = NA) {
  if (is.null(target_metadata) || is.null(target_metadata[[name]])) return(default)
  value <- target_metadata[[name]]
  if (length(value) == 0L) return(default)
  value[[1L]]
}

# Add target gene, TSS and window columns and each peak's distance to the TSS
add_target_tss_metadata <- function(feature_metadata, target_metadata) {
  # Target gene, chromosome, strand, TSS, gene body and window from the metadata
  target_gene <- as.character(get_target_metadata_value(target_metadata, "target_gene", NA_character_))
  target_chr <- as.character(get_target_metadata_value(target_metadata, "target_chr", NA_character_))
  target_strand <- as.character(get_target_metadata_value(target_metadata, "target_strand", NA_character_))
  target_tss <- suppressWarnings(as.numeric(get_target_metadata_value(target_metadata, "target_tss", NA_real_)))
  target_start <- suppressWarnings(as.numeric(get_target_metadata_value(target_metadata, "target_start", NA_real_)))
  target_end <- suppressWarnings(as.numeric(get_target_metadata_value(target_metadata, "target_end", NA_real_)))
  window_start <- suppressWarnings(as.numeric(get_target_metadata_value(target_metadata, "gene_window_start", NA_real_)))
  window_end <- suppressWarnings(as.numeric(get_target_metadata_value(target_metadata, "gene_window_end", NA_real_)))
  window_kb <- suppressWarnings(as.numeric(get_target_metadata_value(target_metadata, "gene_window_kb", NA_real_)))

  # Same target columns on every feature row
  feature_metadata$Target_Gene <- target_gene
  feature_metadata$Target_Chr <- target_chr
  feature_metadata$Target_Start <- target_start
  feature_metadata$Target_End <- target_end
  feature_metadata$Target_Strand <- target_strand
  feature_metadata$Target_TSS <- target_tss
  feature_metadata$Gene_Window_Start <- window_start
  feature_metadata$Gene_Window_End <- window_end
  feature_metadata$Gene_Window_KB <- window_kb

  # Distance only for peaks on the target chromosome with a midpoint and a known TSS
  feature_metadata$Distance_To_TSS <- NA_real_
  is_peak <- feature_metadata$Feature_Type == "peak"
  same_chr <- !is.na(feature_metadata$Chr) & !is.na(target_chr) & feature_metadata$Chr == target_chr
  has_mid <- !is.na(feature_metadata$Midpoint)
  has_tss <- is.finite(target_tss)
  idx <- is_peak & same_chr & has_mid & has_tss

  # Peak midpoint minus TSS, its absolute value, and the strand-aware distance (sign flipped on the minus strand)
  feature_metadata$Distance_To_TSS[idx] <- feature_metadata$Midpoint[idx] - target_tss
  feature_metadata$Abs_Distance_To_TSS <- abs(feature_metadata$Distance_To_TSS)
  feature_metadata$Strand_Aware_Distance_To_TSS <- feature_metadata$Distance_To_TSS
  if (identical(target_strand, "-")) {
    feature_metadata$Strand_Aware_Distance_To_TSS[idx] <- -feature_metadata$Distance_To_TSS[idx]
  }

  feature_metadata
}

build_feature_metadata <- function(feature_names, target_metadata = NULL,
                                   atac_feature_metadata = NULL) {
  # Use the saved ATAC metadata when present (bin features)
  if (!is.null(atac_feature_metadata) && nrow(atac_feature_metadata) > 0) {
    atac_feature_metadata <- as.data.frame(atac_feature_metadata, stringsAsFactors = FALSE)
    if (!"Feature" %in% colnames(atac_feature_metadata)) {
      stop("Precomputed ATAC feature metadata is missing a Feature column", call. = FALSE)
    }
    # Stop if any exported feature has no saved metadata
    missing <- setdiff(feature_names, atac_feature_metadata$Feature)
    if (length(missing) > 0) {
      stop(sprintf(
        "Precomputed ATAC feature metadata is missing %d exported feature(s), e.g. %s",
        length(missing), paste(head(missing, 5), collapse = ", ")
      ), call. = FALSE)
    }
    # Saved metadata in feature order
    feature_metadata <- atac_feature_metadata[match(feature_names, atac_feature_metadata$Feature), , drop = FALSE]
    rownames(feature_metadata) <- NULL
    return(feature_metadata)
  }

  # Otherwise: every feature is a peak with coordinates parsed from its name
  coords <- parse_peak_coords(feature_names)
  feature_metadata <- data.frame(
    Feature = feature_names, Feature_Type = "peak",
    Chr = coords$chr, Start = coords$start, End = coords$end, Midpoint = coords$midpoint,
    stringsAsFactors = FALSE
  )
  add_target_tss_metadata(feature_metadata, target_metadata)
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

  # Target gene metadata; warn if missing
  target_metadata <- gene_data$target_gene_metadata
  if (is.null(target_metadata)) {
    warning(sprintf("No target TSS metadata found for %s; rerun Step 04 to enable true TSS positional encoding.", gene_name))
  }
  # Per-feature type, coordinates and TSS distances
  feature_metadata <- build_feature_metadata(
    colnames(gene_data$train$X),
    target_metadata,
    gene_data$atac_feature_metadata
  )
  utils::write.csv(feature_metadata, file.path(gene_output_dir, "feature_metadata.csv"), row.names = FALSE)

  # One-row table of target position, feature and cell counts
  export_metadata <- data.frame(
    Gene = gene_name,
    Target_Chr = get_target_metadata_value(target_metadata, "target_chr", NA_character_),
    Target_TSS = get_target_metadata_value(target_metadata, "target_tss", NA_real_),
    Target_Strand = get_target_metadata_value(target_metadata, "target_strand", NA_character_),
    N_Total_Features = ncol(gene_data$train$X),
    N_Peaks = ncol(gene_data$train$X),
    N_HVG_Features = 0L,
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
# OUTPUT_FEATURES_DIR is used exactly as Step_050/10_xgboost_model.R uses it
# (this arm's config.R doesn't fold ATAC_FEATURE_APPROACH_LABEL into
# OUTPUT_FEATURES_DIR, only into the *results* directories).
input_dir <- OUTPUT_FEATURES_DIR
# Feature arm from the config (default peak_approach)
feature_arm <- if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)) as.character(ATAC_FEATURE_APPROACH_LABEL) else "peak_approach"

# Export folder for this sample, parameters and feature arm
output_dir <- path.expand(file.path(
  BASE_OUTPUT_DIR, "features_extracted_pytorch", SAMPLE_NAME, DIMRED_METHOD_SUFFIX,
  METACELL_PARAM_DIR, FEATURE_PARAM_DIR, feature_arm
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
cat("STEP 110 COMPLETE — feature export finished (ATAC-only)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Output directory:", output_dir, "\n\n")
cat("Next: run the native PyTorch MLP/ResNet scripts against this export.\n\n")
