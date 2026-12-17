#!/usr/bin/env Rscript
# ============================================================================
# scMultiPreDICT - Combined Consensus Peak Pipeline Runner
# ============================================================================
# Builds an overlay config that redirects the Combined (RNA+ATAC) peak workflow onto the
# `peak_consensus` feature arm, then runs:
#   1. consensus-peak feature extraction
#   2. linear/tree model training
#   3. neural network training
# ============================================================================

# Return the folder of this script from the --file= argument, or the current folder
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = FALSE)))
  }
  "."
}

script_dir <- get_script_dir()
# Command-line arguments
args <- commandArgs(trailingOnly = TRUE)

# Defaults: base config, BED from the config and all steps
config_path <- "config.R"
consensus_bed <- ""
start_step <- 1L
stop_step <- 3L
specific_steps <- NULL

# Read each option and its value; --help prints the usage and exits
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--config") {
    config_path <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--consensus-bed") {
    consensus_bed <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--start") {
    start_step <- as.integer(args[i + 1L])
    i <- i + 2L
  } else if (args[i] == "--stop") {
    stop_step <- as.integer(args[i + 1L])
    i <- i + 2L
  } else if (args[i] == "--steps") {
    specific_steps <- as.integer(strsplit(args[i + 1L], ",")[[1L]])
    i <- i + 2L
  } else if (args[i] == "--help") {
    cat("\nscMultiPreDICT Combined Consensus Peak Pipeline Runner\n\n")
    cat("Usage:\n")
    cat("  Rscript run_pipeline_peak_consensus.R [options]\n\n")
    cat("Options:\n")
    cat("  --config PATH         Path to base config file (default: config.R)\n")
    cat("  --consensus-bed PATH  Override CONSENSUS_PEAKS_BED from config\n")
    cat("  --start N             Start from step N (default: 1)\n")
    cat("  --stop N              Stop after step N (default: 3)\n")
    cat("  --steps N,M,...       Run only specific steps\n")
    cat("  --help                Show this help message\n\n")
    cat("Steps:\n")
    cat("  1: Consensus-peak feature extraction\n")
    cat("  2: Linear + Random Forest model training\n")
    cat("  3: Neural network training\n\n")
    quit(status = 0)
  } else {
    # Skip unknown arguments
    i <- i + 1L
  }
}

# Print the header
cat("\n")
cat("============================================================\n")
cat("        scMultiPreDICT Combined Peak Consensus            \n")
cat("============================================================\n")
cat("\n")

# Stop if the base config is missing
if (!file.exists(config_path)) {
  stop("Config file not found: ", config_path,
       "\nPlease point --config to your dataset-specific config.R")
}

# Write a temporary config that sources the base config and switches to the peak_consensus feature arm and folders
create_consensus_overlay_config <- function(base_config_path, consensus_bed_override) {
  base_config_path <- normalizePath(base_config_path)
  base_config_quoted <- encodeString(base_config_path, quote = "\"")
  # Quoted BED path when --consensus-bed is given
  bed_override_quoted <- if (nzchar(consensus_bed_override)) {
    encodeString(normalizePath(consensus_bed_override, mustWork = FALSE), quote = "\"")
  } else {
    NULL
  }

  # Lines of the overlay config
  overlay_lines <- c(
    sprintf("source(%s)", base_config_quoted),
    "",
    "ATAC_FEATURE_APPROACH_LABEL <- \"peak_consensus\"",
    "if (!exists(\"NN_ARCH_LABEL\")) NN_ARCH_LABEL <- switch(as.character(NN_N_HIDDEN_LAYERS), \"1\" = \"One_hidden_layer\", \"2\" = \"Two_hidden_layer\", \"3\" = \"Three_hidden_layer\", paste0(NN_N_HIDDEN_LAYERS, \"_hidden_layer\"))",
    "set_linear_model_feature_arm <- function(model_dir, feature_arm) {",
    "  current_leaf <- basename(model_dir)",
    "  if (identical(current_leaf, \"peak_approach\") || grepl(\"^bins_[0-9]+bp_\", current_leaf) || identical(current_leaf, \"peak_consensus\")) {",
    "    return(file.path(dirname(model_dir), feature_arm))",
    "  }",
    "  file.path(model_dir, feature_arm)",
    "}",
    "set_nn_model_feature_arm <- function(model_dir, arch_label, feature_arm) {",
    "  current_leaf <- basename(model_dir)",
    "  is_feature_arm <- identical(current_leaf, \"peak_approach\") || grepl(\"^bins_[0-9]+bp_\", current_leaf) || identical(current_leaf, \"peak_consensus\")",
    "  if (is_feature_arm) {",
    "    return(file.path(dirname(model_dir), feature_arm))",
    "  }",
    "  if (identical(current_leaf, arch_label)) {",
    "    return(file.path(model_dir, feature_arm))",
    "  }",
    "  file.path(model_dir, arch_label, feature_arm)",
    "}",
    "if (!exists(\"ATAC_CONSENSUS_FEATURES_OUTPUT_DIR\")) ATAC_CONSENSUS_FEATURES_OUTPUT_DIR <- file.path(OUTPUT_FEATURES_DIR, ATAC_FEATURE_APPROACH_LABEL)",
    "OUTPUT_FEATURES_DIR <- ATAC_CONSENSUS_FEATURES_OUTPUT_DIR",
    "if (exists(\"OUTPUT_MODELS_LINEAR_DIR\", inherits = TRUE)) OUTPUT_MODELS_LINEAR_DIR <- set_linear_model_feature_arm(OUTPUT_MODELS_LINEAR_DIR, ATAC_FEATURE_APPROACH_LABEL)",
    "if (exists(\"OUTPUT_MODELS_NN_DIR\", inherits = TRUE)) OUTPUT_MODELS_NN_DIR <- set_nn_model_feature_arm(OUTPUT_MODELS_NN_DIR, NN_ARCH_LABEL, ATAC_FEATURE_APPROACH_LABEL)",
    "if (exists(\"OUTPUT_FIGURES_DIR\", inherits = TRUE)) OUTPUT_FIGURES_DIR <- file.path(OUTPUT_FIGURES_DIR, ATAC_FEATURE_APPROACH_LABEL)"
  )

  # Use the --consensus-bed path when given
  if (!is.null(bed_override_quoted)) {
    overlay_lines <- c(overlay_lines, sprintf("CONSENSUS_PEAKS_BED <- %s", bed_override_quoted))
  }

  # Stop at load time if no consensus BED is set
  overlay_lines <- c(
    overlay_lines,
    "if (!exists(\"CONSENSUS_PEAKS_BED\") || !nzchar(as.character(CONSENSUS_PEAKS_BED[[1L]]))) stop(\"CONSENSUS_PEAKS_BED must be set for the consensus-peak runner.\")"
  )

  # Write it to a temporary file and return the path
  overlay_path <- tempfile("scmultipredict_atac_consensus_peaks_", fileext = ".R")
  writeLines(overlay_lines, overlay_path)
  overlay_path
}

# Overlay config used by every step; deleted at exit
base_config_path <- normalizePath(config_path)
consensus_config_path <- create_consensus_overlay_config(base_config_path, consensus_bed)
on.exit(unlink(consensus_config_path), add = TRUE)
Sys.setenv(SCMULTIPREDICT_CONFIG = consensus_config_path)

# Load the overlay config
source(consensus_config_path)

# Define a fallback when the config has no print_config()
if (!exists("print_config") || !is.function(print_config)) {
  print_config <- function() {
    cat("[INFO] Config summary printer is not available in this config.\n")
  }
}
print_config()

# Create the feature, model and figure folders
dir.create(path.expand(OUTPUT_FEATURES_DIR), recursive = TRUE, showWarnings = FALSE)
if (exists("OUTPUT_MODELS_LINEAR_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_MODELS_LINEAR_DIR), recursive = TRUE, showWarnings = FALSE)
}
if (exists("OUTPUT_MODELS_NN_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_MODELS_NN_DIR), recursive = TRUE, showWarnings = FALSE)
}
if (exists("OUTPUT_FIGURES_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_FIGURES_DIR), recursive = TRUE, showWarnings = FALSE)
}

# Print the configs, BED and folders
cat(sprintf("\nBase config: %s\n", base_config_path))
cat(sprintf("Consensus overlay config: %s\n", consensus_config_path))
cat(sprintf("Consensus BED: %s\n", path.expand(as.character(CONSENSUS_PEAKS_BED[[1L]]))))
cat(sprintf("Consensus feature dir: %s\n", OUTPUT_FEATURES_DIR))
cat(sprintf("Consensus linear model dir: %s\n", OUTPUT_MODELS_LINEAR_DIR))
cat(sprintf("Consensus NN model dir: %s\n", OUTPUT_MODELS_NN_DIR))

# Steps to run: the given list, else start to stop
if (!is.null(specific_steps)) {
  steps_to_run <- specific_steps
} else {
  steps_to_run <- seq(start_step, stop_step)
}
cat(sprintf("\nSteps to run: %s\n", paste(steps_to_run, collapse = ", ")))

# Name and script of each step
step_info <- list(
  list(name = "Consensus-Peak Feature Extraction", script = file.path(script_dir, "R", "04_feature_extraction_consensus_peaks.R")),
  list(name = "Model Training", script = file.path(script_dir, "R", "05_linear_tree_models.R")),
  list(name = "Neural Network Training", script = file.path(script_dir, "R", "06_neural_network.R"))
)

# Start the timer
start_time <- Sys.time()
step_times <- list()

# Run each step
for (step_num in steps_to_run) {
  # Skip step numbers outside the list
  if (step_num < 1 || step_num > length(step_info)) {
    warning(sprintf("Invalid step number: %d. Skipping.", step_num))
    next
  }

  step <- step_info[[step_num]]

  # Print the step banner
  cat("\n")
  cat("------------------------------------------------------------\n")
  cat(sprintf("  STEP %d: %s\n", step_num, step$name))
  cat("------------------------------------------------------------\n")

  step_start <- Sys.time()

  # Skip a step whose script is missing
  if (!file.exists(step$script)) {
    warning(sprintf("Script not found: %s", step$script))
    next
  }

  # Run the script in a fresh environment and time it; stop the pipeline on error
  tryCatch({
    source(step$script, local = new.env())
    step_times[[step_num]] <- difftime(Sys.time(), step_start, units = "mins")
    cat(sprintf("\n[SUCCESS] Step %d completed in %.1f minutes\n",
                step_num, as.numeric(step_times[[step_num]])))
  }, error = function(e) {
    cat(sprintf("\n[ERROR] Step %d failed: %s\n", step_num, e$message))
    cat("\nPipeline terminated due to error.\n")
    quit(status = 1)
  })
}

# Total run time
end_time <- Sys.time()
total_time <- difftime(end_time, start_time, units = "mins")

# Print the completion banner, step times and output folders
cat("\n")
cat("============================================================\n")
cat("        COMBINED CONSENSUS PEAK PIPELINE COMPLETE          \n")
cat("============================================================\n")
cat("\n")
for (step_num in names(step_times)) {
  step <- step_info[[as.integer(step_num)]]
  cat(sprintf("  Step %s (%s): %.1f minutes\n",
              step_num, step$name, as.numeric(step_times[[step_num]])))
}
cat(sprintf("\nTotal time: %.1f minutes (%.1f hours)\n",
            as.numeric(total_time), as.numeric(total_time) / 60))
cat(sprintf("\nConsensus features: %s\n", OUTPUT_FEATURES_DIR))
cat(sprintf("Consensus models:   %s\n", OUTPUT_MODELS_LINEAR_DIR))
cat("\n")
