#!/usr/bin/env Rscript
# ============================================================================
# scMultiPreDICT - ATAC-only Genome-wide Bin Pipeline Runner
# ============================================================================

# Command-line arguments
args <- commandArgs(trailingOnly = TRUE)

# Defaults: base config and all steps
config_path <- "config.R"
start_step <- 1
stop_step <- 5
specific_steps <- NULL

# Read each option and its value; --help prints the usage and exits
i <- 1
while (i <= length(args)) {
  if (args[i] == "--config") {
    config_path <- args[i + 1]
    i <- i + 2
  } else if (args[i] == "--start") {
    start_step <- as.integer(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--stop") {
    stop_step <- as.integer(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--steps") {
    specific_steps <- as.integer(strsplit(args[i + 1], ",")[[1]])
    i <- i + 2
  } else if (args[i] == "--help") {
    cat("\nscMultiPreDICT ATAC-only Genome-wide Bin Pipeline Runner\n\n")
    cat("Usage:\n")
    cat("  Rscript run_pipeline_bins_dense.R [options]\n\n")
    cat("Options:\n")
    cat("  --config PATH    Path to base config file (default: config.R)\n")
    cat("  --start N        Start from step N (default: 1)\n")
    cat("  --stop N         Stop after step N (default: 5)\n")
    cat("  --steps N,M,...  Run only specific steps\n")
    cat("  --help           Show this help message\n\n")
    cat("Steps:\n")
    cat("  1: Genome-wide binning (500 bp fixed bins)\n")
    cat("  2: Metacell Creation (LSI + kNN smoothing)\n")
    cat("  3: Feature Extraction (+/- TSS windows)\n")
    cat("  4: Model Training (Linear + RF)\n")
    cat("  5: Neural Network Training\n\n")
    quit(status = 0)
  } else {
    # Skip unknown arguments
    i <- i + 1
  }
}

# Print the header
cat("\n")
cat("============================================================\n")
cat("         scMultiPreDICT ATAC-only Genome-wide Bins          \n")
cat("                                                            \n")
cat("      Gene Expression Prediction from 500 bp ATAC Tiles     \n")
cat("============================================================\n")
cat("\n")

# Stop if the base config is missing
if (!file.exists(config_path)) {
  stop("Config file not found: ", config_path,
       "\nPlease point --config to your dataset-specific config.R")
}

# Write a temporary config that sources the base config and adds the bin arm settings and folders
create_bin_overlay_config <- function(base_config_path) {
  base_config_path <- normalizePath(base_config_path)
  base_config_quoted <- encodeString(base_config_path, quote = '"')

  # Lines of the overlay config
  overlay_lines <- c(
    sprintf("source(%s)", base_config_quoted),
    "",
    "BIN_WORKFLOW_ACTIVE <- TRUE",
    "if (!exists(\"ATAC_BIN_SIZE_BP\")) ATAC_BIN_SIZE_BP <- 500L",
    "if (!exists(\"ATAC_BIN_LABEL\")) ATAC_BIN_LABEL <- sprintf(\"bins_%dbp_genomewide\", as.integer(ATAC_BIN_SIZE_BP))",
    "if (!exists(\"ATAC_BIN_PROCESS_N\")) ATAC_BIN_PROCESS_N <- 5000L",
    "normalize_bin_dir <- function(dir_path) sub(\"/+$\", \"\", path.expand(dir_path))",
    "infer_bin_shared_root <- function(dir_path) {",
    "  dir_path <- normalize_bin_dir(dir_path)",
    "  if (grepl(\"^k[0-9]+$\", basename(dir_path))) dirname(dir_path) else dir_path",
    "}",
    "resolve_bin_genome_input_dir <- function(shared_root, bin_label) {",
    "  shared_candidate <- file.path(shared_root, bin_label, \"genome_bins\")",
    "  if (dir.exists(shared_candidate)) return(shared_candidate)",
    "  legacy_candidates <- Sys.glob(file.path(shared_root, \"k*\", bin_label, \"genome_bins\"))",
    "  legacy_candidates <- sort(unique(legacy_candidates[dir.exists(legacy_candidates)]))",
    "  if (length(legacy_candidates) > 0) return(legacy_candidates[[1]])",
    "  shared_candidate",
    "}",
    "if (!exists(\"NN_ARCH_LABEL\")) NN_ARCH_LABEL <- switch(as.character(NN_N_HIDDEN_LAYERS), \"1\" = \"One_hidden_layer\", \"2\" = \"Two_hidden_layer\", \"3\" = \"Three_hidden_layer\", paste0(NN_N_HIDDEN_LAYERS, \"_hidden_layer\"))",
    "set_linear_model_feature_arm <- function(model_dir, feature_arm) {",
    "  current_leaf <- basename(model_dir)",
    "  if (identical(current_leaf, \"peak_approach\") || grepl(\"^bins_[0-9]+bp_\", current_leaf)) {",
    "    return(file.path(dirname(model_dir), feature_arm))",
    "  }",
    "  file.path(model_dir, feature_arm)",
    "}",
    "set_nn_model_feature_arm <- function(model_dir, arch_label, feature_arm) {",
    "  current_leaf <- basename(model_dir)",
    "  is_feature_arm <- identical(current_leaf, \"peak_approach\") || grepl(\"^bins_[0-9]+bp_\", current_leaf)",
    "  if (is_feature_arm) {",
    "    return(file.path(dirname(model_dir), feature_arm))",
    "  }",
    "  if (identical(current_leaf, arch_label)) {",
    "    return(file.path(model_dir, feature_arm))",
    "  }",
    "  file.path(model_dir, arch_label, feature_arm)",
    "}",
    "ATAC_FEATURE_APPROACH_LABEL <- ATAC_BIN_LABEL",
    "bin_shared_root <- infer_bin_shared_root(OUTPUT_METACELLS_DIR)",
    "if (!exists(\"ATAC_BIN_SHARED_DIR\")) ATAC_BIN_SHARED_DIR <- file.path(bin_shared_root, ATAC_BIN_LABEL)",
    "if (!exists(\"ATAC_BIN_GENOME_OUTPUT_DIR\")) ATAC_BIN_GENOME_OUTPUT_DIR <- file.path(ATAC_BIN_SHARED_DIR, \"genome_bins\")",
    "if (!exists(\"ATAC_BIN_GENOME_INPUT_DIR\")) ATAC_BIN_GENOME_INPUT_DIR <- resolve_bin_genome_input_dir(bin_shared_root, ATAC_BIN_LABEL)",
    "if (!exists(\"ATAC_BIN_METACELL_OUTPUT_DIR\")) ATAC_BIN_METACELL_OUTPUT_DIR <- file.path(OUTPUT_METACELLS_DIR, ATAC_BIN_LABEL, \"metacells\")",
    "if (!exists(\"ATAC_BIN_METACELL_INPUT_DIR\")) ATAC_BIN_METACELL_INPUT_DIR <- ATAC_BIN_METACELL_OUTPUT_DIR",
    "if (!exists(\"ATAC_BIN_FEATURES_OUTPUT_DIR\")) ATAC_BIN_FEATURES_OUTPUT_DIR <- file.path(OUTPUT_FEATURES_DIR, ATAC_BIN_LABEL)",
    "OUTPUT_FEATURES_DIR <- ATAC_BIN_FEATURES_OUTPUT_DIR",
    "if (exists(\"OUTPUT_MODELS_LINEAR_DIR\", inherits = TRUE)) OUTPUT_MODELS_LINEAR_DIR <- set_linear_model_feature_arm(OUTPUT_MODELS_LINEAR_DIR, ATAC_BIN_LABEL)",
    "if (exists(\"OUTPUT_MODELS_NN_DIR\", inherits = TRUE)) OUTPUT_MODELS_NN_DIR <- set_nn_model_feature_arm(OUTPUT_MODELS_NN_DIR, NN_ARCH_LABEL, ATAC_BIN_LABEL)",
    "if (exists(\"OUTPUT_FIGURES_DIR\", inherits = TRUE)) OUTPUT_FIGURES_DIR <- file.path(OUTPUT_FIGURES_DIR, ATAC_BIN_LABEL)"
  )

  # Write it to a temporary file and return the path
  overlay_path <- tempfile("scmultipredict_atac_genomewide_bins_", fileext = ".R")
  writeLines(overlay_lines, overlay_path)
  overlay_path
}

# Overlay config used by every step; deleted at exit
base_config_path <- normalizePath(config_path)
bin_config_path <- create_bin_overlay_config(base_config_path)
on.exit(unlink(bin_config_path), add = TRUE)
Sys.setenv(SCMULTIPREDICT_CONFIG = bin_config_path)

# Load the overlay config
source(bin_config_path)

# This runner supports the LSI method only
if (exists("DIM_REDUCTION_METHOD", inherits = TRUE) &&
    !identical(toupper(as.character(DIM_REDUCTION_METHOD)), "LSI")) {
  stop("The ATAC-only genome-wide bin runner currently supports DIM_REDUCTION_METHOD = 'LSI' only.")
}

# Define a fallback when the config has no print_config()
if (!exists("print_config") || !is.function(print_config)) {
  print_config <- function() {
    cat("[INFO] Config summary printer is not available in this config.\n")
  }
}
print_config()

# Create the bin, metacell, feature, model and figure folders
dir.create(path.expand(ATAC_BIN_GENOME_OUTPUT_DIR), recursive = TRUE, showWarnings = FALSE)
dir.create(path.expand(ATAC_BIN_METACELL_OUTPUT_DIR), recursive = TRUE, showWarnings = FALSE)
dir.create(path.expand(ATAC_BIN_FEATURES_OUTPUT_DIR), recursive = TRUE, showWarnings = FALSE)
if (exists("OUTPUT_MODELS_LINEAR_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_MODELS_LINEAR_DIR), recursive = TRUE, showWarnings = FALSE)
}
if (exists("OUTPUT_MODELS_NN_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_MODELS_NN_DIR), recursive = TRUE, showWarnings = FALSE)
}
if (exists("OUTPUT_FIGURES_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_FIGURES_DIR), recursive = TRUE, showWarnings = FALSE)
}

# Print the configs and bin folders
cat(sprintf("\nBase config: %s\n", base_config_path))
cat(sprintf("Genome-bin overlay config: %s\n", bin_config_path))
cat(sprintf("ATAC bin label: %s\n", ATAC_BIN_LABEL))
cat(sprintf("Shared bin dir: %s\n", ATAC_BIN_SHARED_DIR))
cat(sprintf("Genome bin dir: %s\n", ATAC_BIN_GENOME_OUTPUT_DIR))
cat(sprintf("Bin metacell dir: %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("Bin feature dir: %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))

# Steps to run: the given list, else start to stop
if (!is.null(specific_steps)) {
  steps_to_run <- specific_steps
} else {
  steps_to_run <- seq(start_step, stop_step)
}
cat(sprintf("\nSteps to run: %s\n", paste(steps_to_run, collapse = ", ")))

# Name and script of each step
step_info <- list(
  list(name = "Genome-wide Binning (500 bp ATAC bins)", script = "R/02_genome_binning_bins_dense.R"),
  list(name = "Metacell Creation (genome-wide ATAC bins)", script = "R/03_metacell_creation_bins_dense.R"),
  list(name = "Feature Extraction (+/- TSS window bins)", script = "R/04_feature_extraction_bins_dense.R"),
  list(name = "Model Training", script = "R/05_linear_tree_models.R"),
  list(name = "Neural Network Training", script = "R/06_neural_network.R")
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
cat("       ATAC-ONLY GENOME-WIDE BIN PIPELINE COMPLETE          \n")
cat("============================================================\n")
cat("\n")
for (step_num in names(step_times)) {
  step <- step_info[[as.integer(step_num)]]
  cat(sprintf("  Step %s (%s): %.1f minutes\n",
              step_num, step$name, as.numeric(step_times[[step_num]])))
}
cat(sprintf("\nTotal time: %.1f minutes (%.1f hours)\n",
            as.numeric(total_time), as.numeric(total_time) / 60))
cat(sprintf("\nGenome bins:   %s\n", ATAC_BIN_GENOME_OUTPUT_DIR))
cat(sprintf("Bin metacells: %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("Bin features:  %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))
cat("\n")
