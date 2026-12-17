# ============================================================================
# RNA-ONLY PIPELINE CONFIGURATION TEMPLATE
# ============================================================================
# This is a TEMPLATE file. To use:
#   1. Copy this file to your dataset-specific config folder, e.g.:
#        cp rna_only/R/config_template.R /path/to/configs/E7.5_rep1/rna_only_config.R
#   2. Edit that copy with YOUR dataset-specific paths and parameters
#   3. Point the pipeline to it via environment variable:
#        export SCMULTIPREDICT_CONFIG=/path/to/configs/E7.5_rep1/rna_only_config.R
#   4. Run steps directly:
#        Rscript rna_only/R/03_metacell_creation.R
#
# One config per dataset. Change K_NEIGHBORS / N_HVG_FEATURES in the same
# config and re-run — the output folders rename themselves automatically.
#
# IMPORTANT: The RNA-only pipeline requires outputs from the combined pipeline:
#   - Seurat object with train/val/test splits
#   - Target gene lists (HVG and/or random genes)
#
# Run combined pipeline Steps 1-2 first before using this pipeline.
# ============================================================================

# ============================================================================
# SECTION 1: SAMPLE IDENTIFICATION
# ============================================================================
SAMPLE_NAME <- "YOUR_SAMPLE_NAME"  # Must match the combined pipeline sample name
PROJECT_NAME <- "YOUR_PROJECT_NAME_RNA_only"

# ============================================================================
# SECTION 2: INPUT DATA PATHS (FROM COMBINED PIPELINE)
# ============================================================================
# Path to outputs from the combined pipeline
COMBINED_PIPELINE_DIR <- "/path/to/combined/pipeline/output"

# Seurat object with splits (from combined pipeline Step 02)
INPUT_SEURAT_SPLITS <- file.path(COMBINED_PIPELINE_DIR, "splits", SAMPLE_NAME,
                                  paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))

# Target gene directory (from combined pipeline)
INPUT_TARGET_GENES_DIR <- file.path(COMBINED_PIPELINE_DIR, "target_genes", SAMPLE_NAME)

# ============================================================================
# SECTION 3: OUTPUT DIRECTORIES
# ============================================================================
BASE_OUTPUT_DIR <- "~/scMultiPreDICT_output/rna_only/processed/"
OUTPUT_METACELLS_DIR <- file.path(BASE_OUTPUT_DIR, "metacells", SAMPLE_NAME)
OUTPUT_FEATURES_DIR <- file.path(BASE_OUTPUT_DIR, "features_extracted", SAMPLE_NAME)

# ============================================================================
# SECTION 4: SPECIES/GENOME CONFIGURATION
# ============================================================================
SPECIES <- "mouse"  # or "human"

# Genome build and annotation package for the species
if (SPECIES == "mouse") {
  GENOME <- "mm10"
  ENSDB_PACKAGE <- "EnsDb.Mmusculus.v79"
}
if (SPECIES == "human") {
  GENOME <- "hg38"
  ENSDB_PACKAGE <- "EnsDb.Hsapiens.v86"
}

# ============================================================================
# SECTION 5: DIMENSIONALITY REDUCTION METHOD
# ============================================================================
DIM_REDUCTION_METHOD <- "PCA"

# Folder name of the reduction method
DIMRED_METHOD_SUFFIX <- switch(
  DIM_REDUCTION_METHOD,
  "PCA" = "pca",
  tolower(DIM_REDUCTION_METHOD)
)

# Update output dirs with method suffix
OUTPUT_METACELLS_DIR <- file.path(BASE_OUTPUT_DIR, "metacells", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_FEATURES_DIR <- file.path(BASE_OUTPUT_DIR, "features_extracted", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)

# ============================================================================
# SECTION 6: METACELL/KNN SMOOTHING PARAMETERS
# ============================================================================
# PCA components, variable genes for the PCA, neighbors per cell and seed of the smoothing step
PCA_DIMS <- 30
N_VARIABLE_FEATURES <- 3000
K_NEIGHBORS <- 20
SEED_METACELL <- 2025

# ============================================================================
# SECTION 7: TARGET GENE CONFIGURATION
# ============================================================================
# Use the same target genes as the combined pipeline for fair comparison.
# Leave these blank to automatically consume the combined pipeline outputs.
ANALYSIS_MODE <- "standard"  # standard or cancer
HVG_GENE_FILE <- ""
RANDOM_GENE_FILE <- ""
CANCER_TARGET_GENE_FILE <- ""
CANCER_TARGET_SET_NAME <- "Cancer_targets"

# Size of the HVG and random target lists; used in the auto-generated file names
N_HVG_GENES <- 100
N_RANDOM_TARGET_GENES <- 100

AUTO_HVG_GENE_FILE <- file.path(INPUT_TARGET_GENES_DIR, sprintf("target_genes_hvg_%d.txt", N_HVG_GENES))
AUTO_RANDOM_GENE_FILE <- file.path(INPUT_TARGET_GENES_DIR, sprintf("target_genes_random_%d.txt", N_RANDOM_TARGET_GENES))

# Which gene sets to analyze
MODEL_GENE_SET <- "both"  # Options: "HVG", "Random_genes", "both"

# Trimmed, expanded path, or "" if empty
normalize_optional_path <- function(path_value) {
  if (is.null(path_value) || length(path_value) == 0) {
    return("")
  }

  path_value <- trimws(as.character(path_value[[1]]))
  if (!nzchar(path_value)) {
    return("")
  }

  path.expand(path_value)
}

# TRUE if the gene set is HVG, Random_genes or both
target_gene_set_requested <- function(set_name, model_gene_set = MODEL_GENE_SET) {
  model_gene_set %in% c("both", set_name)
}

# Target gene file: the user's file if given, else the auto-generated file
resolve_target_gene_file <- function(user_path, auto_path, use_gene_set = TRUE) {
  user_path <- normalize_optional_path(user_path)
  auto_path <- normalize_optional_path(auto_path)

  if (nzchar(user_path)) {
    return(user_path)
  }

  if (use_gene_set || (nzchar(auto_path) && file.exists(auto_path))) {
    return(auto_path)
  }

  ""
}

# Which target sets are used
USE_HVG_TARGETS <- target_gene_set_requested("HVG")
USE_RANDOM_TARGETS <- target_gene_set_requested("Random_genes")

# User-given and auto-generated target gene files
HVG_GENE_FILE_USER <- normalize_optional_path(HVG_GENE_FILE)
RANDOM_GENE_FILE_USER <- normalize_optional_path(RANDOM_GENE_FILE)
AUTO_HVG_GENE_FILE <- normalize_optional_path(AUTO_HVG_GENE_FILE)
AUTO_RANDOM_GENE_FILE <- normalize_optional_path(AUTO_RANDOM_GENE_FILE)

# Target gene files used by the pipeline
RESOLVED_HVG_GENE_FILE <- resolve_target_gene_file(
  HVG_GENE_FILE_USER,
  AUTO_HVG_GENE_FILE,
  use_gene_set = USE_HVG_TARGETS
)
RESOLVED_RANDOM_GENE_FILE <- resolve_target_gene_file(
  RANDOM_GENE_FILE_USER,
  AUTO_RANDOM_GENE_FILE,
  use_gene_set = USE_RANDOM_TARGETS
)

# ============================================================================
# SECTION 8: FEATURE EXTRACTION PARAMETERS
# ============================================================================
# For RNA-only, features are top HVG expression values
SEED_FEATURES <- 123
N_HVG_FEATURES <- 1000  # Number of HVG features per target gene

# RNA predictor vocabulary. Existing analyses retain "hvg". For the cancer
# workflow, "all_expressed" keeps every training-expressed gene that passes
# the objective filters below; genes are not ranked or selected by variance.
# "provided" reads an ordered one-gene-per-line vocabulary.
RNA_PREDICTOR_MODE <- "hvg"  # hvg, all_expressed, provided
RNA_PREDICTOR_GENE_FILE <- ""
RNA_PREDICTOR_MIN_DETECTION <- 0.10  # fraction of training cells, 0-1
RNA_PREDICTOR_MIN_MEAN <- 0
RNA_PREDICTOR_MIN_VARIANCE <- 0      # removes constant genes only
RNA_PREDICTOR_MAX_GENES <- Inf       # keep Inf for a true all-expressed run
RNA_PREDICTOR_EXCLUDE_PATTERNS <- character(0)

# ============================================================================
# SECTION 9: MODEL TRAINING PARAMETERS
# ============================================================================
SEED_MODEL <- 123
RF_N_TREES <- 500

# --- Ridge / Lasso / Elastic Net ---
# Penalty from cv.glmnet used for predictions and coefficients:
#   "lambda.1se" = largest lambda within 1 SE of the minimum CV error
#   "lambda.min" = lambda with the minimum CV error
GLMNET_LAMBDA <- "lambda.min"
SAVE_TRAINED_MODELS <- TRUE  # Set FALSE to skip saving the validation-best fitted model object

# --- XGBoost validation tuning (Step 100) ---
XGB_TUNE <- FALSE
XGB_TUNE_N_CONFIGS <- 20
XGB_TUNE_GENES_PER_SET <- 5
XGB_TUNE_SEED <- SEED_MODEL
XGB_TUNE_NROUNDS <- 2000
XGB_TUNE_EARLY_STOPPING_ROUNDS <- 50
XGB_TUNE_MAX_DEPTH_VALUES <- c(2L, 3L, 4L, 6L)
XGB_TUNE_ETA_VALUES <- c(0.01, 0.03, 0.05, 0.1)
XGB_TUNE_MIN_CHILD_WEIGHT_VALUES <- c(1, 5, 10)
XGB_TUNE_SUBSAMPLE_VALUES <- c(0.6, 0.8, 1.0)
XGB_TUNE_COLSAMPLE_BYTREE_VALUES <- c(0.5, 0.8, 1.0)
XGB_TUNE_GAMMA_VALUES <- c(0, 0.1, 1)
XGB_TUNE_ALPHA_VALUES <- c(0, 0.1, 1)
XGB_TUNE_LAMBDA_VALUES <- c(1, 5, 10)
XGB_NUM_THREADS <- 1

# --- XGBoost ---
XGB_NROUNDS <- 500
XGB_MAX_DEPTH <- 6
XGB_ETA <- 0.05
XGB_SUBSAMPLE <- 0.8
XGB_COLSAMPLE_BYTREE <- 0.8
XGB_MIN_CHILD_WEIGHT <- 1
XGB_GAMMA <- 0
XGB_ALPHA <- 0
XGB_LAMBDA <- 1
XGB_EARLY_STOPPING_ROUNDS <- 20

# Neural network settings
NN_HIDDEN_UNITS <- 256
NN_N_HIDDEN_LAYERS <- 3
NN_DROPOUT_RATE <- 0.1
NN_LEARNING_RATE <- 0.001
NN_BATCH_SIZE <- 256
NN_MAX_EPOCHS <- 100
NN_EARLY_STOP_PATIENCE <- 10

# Grid search options
NN_USE_GRID_SEARCH <- TRUE
NN_GRID_UNITS <- c(256)
NN_GRID_DROPOUT <- c(0, 0.1)
NN_GRID_BATCH <- c(256, 512)

# Conda environment for TensorFlow/Keras
CONDA_ENV_NAME <- "your_conda_env"
# ============================================================================
# SECTION 10: COMPUTATIONAL RESOURCES  & SLURM SETTINGS
# ============================================================================
# Cores, and the maximum cores for model training
N_CORES <- 4
MAX_CORES_TRAINING <- 32

# Batch processing for gene-level parallelization (Step 05)
GENES_PER_BATCH <- 20            # Number of genes to process per batch (prevents resource overload)
RF_NUM_THREADS <- 1              # Threads per Random Forest model (1 = single-threaded, safer for gene-level parallelism)

USE_DISK_BACKED <- FALSE

# Conda environments for R and Python
CONDA_ENV_R <- "r-bioc-43"
CONDA_ENV_PYTHON <- "python_env"

# Slurm partition and resources per step
SLURM_PARTITION <- "compute"

SLURM_RESOURCES <- list(
  step_030 = list(cpus = 32, mem_gb = 128, time_hours = 6, job_name = "metacell"),
  step_040 = list(cpus = 32, mem_gb = 128, time_hours = 8, job_name = "feature_extract"),
  step_050 = list(cpus = 32, mem_gb = 200, time_hours = 12, job_name = "model_linear"),
  step_060 = list(cpus = 16, mem_gb = 200, time_hours = 24, job_name = "model_nn")
)

# Folder for Slurm logs
SLURM_LOG_DIR <- "~/scRNA_only/jobs/logs"

# ============================================================================
# SECTION 11: RESULTS OUTPUT DIRECTORIES
# ============================================================================
BASE_RESULTS_DIR <- "~/scMultiPreDICT_output/rna_only/results/"

# Folder name of the neural network depth
NN_ARCH_LABEL <- switch(
  as.character(NN_N_HIDDEN_LAYERS),
  "1" = "One_hidden_layer",
  "2" = "Two_hidden_layer",
  "3" = "Three_hidden_layer",
  paste0(NN_N_HIDDEN_LAYERS, "_hidden_layer")
)

# Model and figure output folders; redefined below with the parameter folders
OUTPUT_MODELS_LINEAR_DIR <- file.path(BASE_RESULTS_DIR, "models/LINEAR_AND_TREE_BASED", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_MODELS_NN_DIR <- file.path(BASE_RESULTS_DIR, "models/NEURAL_NETWORKS", SAMPLE_NAME, DIMRED_METHOD_SUFFIX, NN_ARCH_LABEL)
OUTPUT_FIGURES_DIR <- file.path(BASE_RESULTS_DIR, "figures", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

# Make each output folder that does not exist
create_output_directories <- function() {
  dirs <- c(
    OUTPUT_METACELLS_DIR,
    OUTPUT_FEATURES_DIR,
    OUTPUT_MODELS_LINEAR_DIR,
    OUTPUT_MODELS_NN_DIR,
    OUTPUT_FIGURES_DIR
  )
  for (dir in dirs) {
    dir <- path.expand(dir)
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE)
      cat(sprintf("Created directory: %s\n", dir))
    }
  }
}

#' Print configured output directories for quick sanity checks
print_output_directories <- function() {
  cat("\n")
  cat("=", rep("=", 70), "\n", sep = "")
  cat("OUTPUT DIRECTORY CONFIGURATION\n")
  cat("=", rep("=", 70), "\n\n", sep = "")

  cat(sprintf("Sample: %s\n", SAMPLE_NAME))
  cat(sprintf("Dimensionality Reduction Method: %s (%s)\n\n",
              DIM_REDUCTION_METHOD, DIMRED_METHOD_SUFFIX))

  cat("INPUTS:\n")
  cat(sprintf("  Combined splits:    %s\n", path.expand(INPUT_SEURAT_SPLITS)))
  cat(sprintf("  Target gene dir:    %s\n\n", path.expand(INPUT_TARGET_GENES_DIR)))

  cat("OUTPUTS:\n")
  cat(sprintf("  Metacells:          %s\n", path.expand(OUTPUT_METACELLS_DIR)))
  cat(sprintf("  Features:           %s\n", path.expand(OUTPUT_FEATURES_DIR)))
  cat(sprintf("  Linear Models:      %s\n", path.expand(OUTPUT_MODELS_LINEAR_DIR)))
  cat(sprintf("  Neural Networks:    %s\n", path.expand(OUTPUT_MODELS_NN_DIR)))
  cat(sprintf("  Figures:            %s\n\n", path.expand(OUTPUT_FIGURES_DIR)))

  cat("=", rep("=", 70), "\n\n", sep = "")
}

# Load the EnsDb package for the species
load_annotation_packages <- function() {
  if (SPECIES == "mouse") {
    suppressPackageStartupMessages(library(EnsDb.Mmusculus.v79))
  } else if (SPECIES == "human") {
    suppressPackageStartupMessages(library(EnsDb.Hsapiens.v86))
  }
}

# Print the main settings
print_config <- function() {
  cat("\n=======================================================================\n")
  cat("RNA-ONLY PIPELINE CONFIGURATION\n")
  cat("=======================================================================\n\n")
  cat("Sample:", SAMPLE_NAME, "\n")
  cat("Species:", SPECIES, "(", GENOME, ")\n")
  cat("Dimensionality Reduction:", DIM_REDUCTION_METHOD, "\n")
  cat("Model gene set:", MODEL_GENE_SET, "\n")
  cat("Input Seurat:", INPUT_SEURAT_SPLITS, "\n\n")
}

validate_config <- function() {
  # Collected error messages
  errors <- c()
  # Check the split object and the user-given target gene files exist
  if (!file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
    errors <- c(errors, paste("INPUT_SEURAT_SPLITS not found:", INPUT_SEURAT_SPLITS))
  }
  if (nzchar(HVG_GENE_FILE_USER) && !file.exists(HVG_GENE_FILE_USER)) {
    errors <- c(errors, paste("HVG_GENE_FILE not found:", HVG_GENE_FILE_USER))
  }
  if (nzchar(RANDOM_GENE_FILE_USER) && !file.exists(RANDOM_GENE_FILE_USER)) {
    errors <- c(errors, paste("RANDOM_GENE_FILE not found:", RANDOM_GENE_FILE_USER))
  }
  # Print errors and stop if any
  if (length(errors) > 0) {
    cat("Configuration errors:\n")
    for (err in errors) cat("  ERROR:", err, "\n")
    stop("Please fix configuration errors before proceeding.")
  }
  cat("Configuration validated successfully!\n")
}

# ============================================================================
# PARAMETER-ENCODED OUTPUT PATHS
# ============================================================================
# Output directories re-derived here from actual parameter values.
# Changing K_NEIGHBORS or N_HVG_FEATURES automatically produces different
# folder names — no two runs with different parameters share output.
#
# Resulting structure:
#   metacells/{SAMPLE}/{METHOD}/k{K}/
#   features_extracted/{SAMPLE}/{METHOD}/k{K}/hvg{H}/
#   models/.../{SAMPLE}/{METHOD}/k{K}/hvg{H}/
# ============================================================================

# Metacell folder name
METACELL_PARAM_DIR <- paste0("k", K_NEIGHBORS)
# RNA predictor folder name for the chosen predictor mode
RNA_PREDICTOR_MODE <- tolower(trimws(RNA_PREDICTOR_MODE))
RNA_PREDICTOR_PARAM_DIR <- switch(
  RNA_PREDICTOR_MODE,
  "hvg" = paste0("hvg", N_HVG_FEATURES),
  "all_expressed" = sprintf("all_expr_det%dpct", round(100 * RNA_PREDICTOR_MIN_DETECTION)),
  "provided" = "provided_rna_predictors",
  stop("Unsupported RNA_PREDICTOR_MODE: ", RNA_PREDICTOR_MODE)
)

# Analysis mode: standard or cancer
ANALYSIS_MODE <- tolower(trimws(ANALYSIS_MODE))
if (!ANALYSIS_MODE %in% c("standard", "cancer")) stop("ANALYSIS_MODE must be 'standard' or 'cancer'.")
# Cancer mode: one user-given target list replaces the HVG and random sets
if (ANALYSIS_MODE == "cancer") {
  CANCER_TARGET_GENE_FILE <- normalize_optional_path(CANCER_TARGET_GENE_FILE)
  CANCER_TARGET_SET_NAME <- gsub("[^A-Za-z0-9_.-]", "_", trimws(CANCER_TARGET_SET_NAME))
  if (!nzchar(CANCER_TARGET_GENE_FILE) || !file.exists(CANCER_TARGET_GENE_FILE)) {
    stop("Cancer mode requires an existing CANCER_TARGET_GENE_FILE: ", CANCER_TARGET_GENE_FILE)
  }
  ACTIVE_TARGET_GENE_FILES <- setNames(list(CANCER_TARGET_GENE_FILE), CANCER_TARGET_SET_NAME)
  MODEL_GENE_SET <- CANCER_TARGET_SET_NAME
} else {
  # Standard mode: the HVG and/or random target files
  ACTIVE_TARGET_GENE_FILES <- list()
  if (USE_HVG_TARGETS) ACTIVE_TARGET_GENE_FILES$HVG <- RESOLVED_HVG_GENE_FILE
  if (USE_RANDOM_TARGETS) ACTIVE_TARGET_GENE_FILES$Random_genes <- RESOLVED_RANDOM_GENE_FILE
}
# Feature folder name
FEATURE_PARAM_DIR <- RNA_PREDICTOR_PARAM_DIR

# Output folders that include the parameter folders
OUTPUT_METACELLS_DIR     <- file.path(BASE_OUTPUT_DIR,  "metacells",
                              SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR)

OUTPUT_FEATURES_DIR      <- file.path(BASE_OUTPUT_DIR,  "features_extracted",
                              SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)

OUTPUT_MODELS_LINEAR_DIR <- file.path(BASE_RESULTS_DIR, "models/LINEAR_AND_TREE_BASED",
                              SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)

OUTPUT_MODELS_NN_DIR     <- file.path(BASE_RESULTS_DIR, "models/NEURAL_NETWORKS",
                              SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR, NN_ARCH_LABEL)

OUTPUT_FIGURES_DIR       <- file.path(BASE_RESULTS_DIR, "figures",
                              SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)

# ============================================================================
# AUTO-LOAD MESSAGE
# ============================================================================
# Print the loaded settings
cat("\n[CONFIG] Loaded RNA-only configuration for sample:", SAMPLE_NAME, "\n")
cat("[CONFIG] Species:", SPECIES, "| Genome:", GENOME, "\n")
cat("[CONFIG] k =", K_NEIGHBORS, "| RNA predictors =", RNA_PREDICTOR_MODE, "\n")
cat("[CONFIG] Metacells :", OUTPUT_METACELLS_DIR, "\n")
cat("[CONFIG] Features  :", OUTPUT_FEATURES_DIR, "\n\n")

#' Generate a SLURM sbatch file for a pipeline step
#' @param step_name Name of step (e.g., "step_031")
#' @param script_name Name of R/Python script to run
#' @param output_dir Directory to save sbatch file (default: current directory)
#' @param conda_env Conda environment name (default: from config)
#' @param extra_args Additional arguments to pass to the script
#' @param array_range Optional SLURM array range (e.g., "1-100")
#' @param is_python Whether the script is Python (default: FALSE for R)
generate_sbatch <- function(step_name, script_name, output_dir = ".",
                          conda_env = NULL, extra_args = "",
                          array_range = NULL, is_python = FALSE) {
  # Get resource settings
  if (!step_name %in% names(SLURM_RESOURCES)) {
    stop(sprintf("Unknown step: %s. Available: %s",
                 step_name, paste(names(SLURM_RESOURCES), collapse = ", ")))
  }
  res <- SLURM_RESOURCES[[step_name]]

  # Default conda environment
  if (is.null(conda_env)) {
    conda_env <- if (is_python) CONDA_ENV_PYTHON else CONDA_ENV_R
  }

  # Format time
  hours <- floor(res$time_hours)
  minutes <- round((res$time_hours - hours) * 60)
  time_str <- sprintf("%02d:%02d:00", hours, minutes)

  # Log directory
  log_dir <- file.path(path.expand(SLURM_LOG_DIR), res$job_name)

  # Check if GPU is requested
  use_gpu <- !is.null(res$gpu) && res$gpu
  gpu_count <- if (!is.null(res$gpu_count)) res$gpu_count else 1

  # Build sbatch content
  sbatch_lines <- c(
    "#!/bin/bash",
    sprintf("#SBATCH --job-name=%s_%s", res$job_name, SAMPLE_NAME),
    sprintf("#SBATCH -p %s", if (use_gpu) "gpu" else SLURM_PARTITION),
    sprintf("#SBATCH --time=%s", time_str),
    sprintf("#SBATCH --output=%s/%%x_%%j.log", log_dir),
    sprintf("#SBATCH --error=%s/%%x_%%j.err", log_dir),
    "#SBATCH -N 1",
    "#SBATCH --ntasks-per-node=1",
    sprintf("#SBATCH -c %d", res$cpus),
    sprintf("#SBATCH --mem=%dG", res$mem_gb)
  )

  # Add GPU if requested
  if (use_gpu) {
    sbatch_lines <- c(sbatch_lines, sprintf("#SBATCH --gres=gpu:%d", gpu_count))
  }

  # Add array if specified
  if (!is.null(array_range)) {
    sbatch_lines <- c(sbatch_lines, sprintf("#SBATCH --array=%s", array_range))
  }

  sbatch_lines <- c(sbatch_lines, "", "set -euo pipefail", "")

  # Create log directory
  sbatch_lines <- c(sbatch_lines,
    "# Create log directory",
    sprintf("mkdir -p \"%s\"", log_dir),
    ""
  )

  # Conda activation
  sbatch_lines <- c(sbatch_lines,
    "# Initialize and activate conda environment",
    "source ~/miniconda3/etc/profile.d/conda.sh",
    sprintf("conda activate %s", conda_env),
    ""
  )

  # Environment info
  sbatch_lines <- c(sbatch_lines,
    "# Print environment info",
    "echo \"============================================\"",
    "echo \"Job Information\"",
    "echo \"============================================\"",
    "echo \"Job ID: $SLURM_JOB_ID\"",
    "echo \"Job Name: $SLURM_JOB_NAME\"",
    sprintf("echo \"CPUs: %d\"", res$cpus),
    sprintf("echo \"Memory: %dG\"", res$mem_gb),
    "echo \"Conda Env: $CONDA_DEFAULT_ENV\"",
    "echo \"Start Time: $(date)\"",
    "echo \"============================================\"",
    ""
  )

  # Set R library paths if R script
  if (!is_python) {
    sbatch_lines <- c(sbatch_lines,
      "# Set R library paths",
      "export R_LIBS=\"$CONDA_PREFIX/lib/R/library\"",
      "export R_LIBS_USER=\"$CONDA_PREFIX/lib/R/library\"",
      "export R_LIBS_SITE=\"\"",
      ""
    )
  }

  # Run script
  if (is_python) {
    run_cmd <- sprintf("python %s %s", script_name, extra_args)
  } else {
    run_cmd <- sprintf("Rscript %s %s", script_name, extra_args)
  }

  sbatch_lines <- c(sbatch_lines,
    "# Run the script",
    run_cmd,
    "",
    "# Print completion",
    "echo \"\"",
    "echo \"Job completed at $(date)\"",
    "echo \"Exit code: $?\""
  )

  # Write to file
  sbatch_filename <- file.path(output_dir, sprintf("%s_%s.sbatch", step_name, SAMPLE_NAME))
  writeLines(sbatch_lines, sbatch_filename)

  cat(sprintf("Generated: %s\n", sbatch_filename))
  cat(sprintf("  Resources: %d CPUs, %dG RAM, %s time\n", res$cpus, res$mem_gb, time_str))

  invisible(sbatch_filename)
}
#' Generate all sbatch files for the pipeline (scRNA-only)
#' @param output_dir Directory to save sbatch files
generate_all_sbatch <- function(output_dir = ".") {
  cat("\n=== Generating SLURM sbatch files (scRNA-only) ===\n\n")

  # Step 030: Metacell Creation (linear method)
  generate_sbatch("step_030", "03_metacell_creation.R", output_dir)

  # Step 040: Feature Extraction
  generate_sbatch("step_040", "04_feature_extraction.R", output_dir)

  # Step 050: Linear/RF Models
  generate_sbatch("step_050", "05_linear_tree_models.R", output_dir)

  # Step 060: Neural Network
  generate_sbatch("step_060", "06_neural_network.R", output_dir)

  cat("\nAll sbatch files generated in:", output_dir, "\n")
  cat("\n=== Pipeline Submission Order ===\n")
  cat("# Submit in order, waiting for each to complete:\n")
  cat(sprintf("sbatch step_030_%s.sbatch\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_040_%s.sbatch\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_050_%s.sbatch\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_060_%s.sbatch\n", SAMPLE_NAME))
  cat("\n")
}
