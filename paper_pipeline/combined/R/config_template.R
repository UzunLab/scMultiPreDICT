# ============================================================================
# PIPELINE CONFIGURATION TEMPLATE
# ============================================================================
# This is a TEMPLATE file. To use:
#   1. Copy this file to your dataset-specific config folder, e.g.:
#        cp combined/R/config_template.R /path/to/configs/E7.5_rep1/config.R
#   2. Edit that copy with YOUR dataset-specific paths and parameters
#   3. Point the pipeline to it via environment variable:
#        export SCMULTIPREDICT_CONFIG=/path/to/configs/E7.5_rep1/config.R
#   4. Run steps directly, e.g.:
#        Rscript combined/R/02b_select_target_genes.R
#
# One config per dataset. To run with different sensitivity parameters,
# change K_NEIGHBORS / GENE_WINDOW_KB / N_HVG_FEATURES in the same config
# and re-run — the output folders rename themselves automatically.
#
# DO NOT edit this template directly - keep it as a reference.
# Look for comments containing "EDIT THIS" when filling in your dataset.
# ============================================================================

# ============================================================================
# SECTION 1: SAMPLE IDENTIFICATION
# ============================================================================
# EDIT THIS: Sample name used for file naming and output organization
SAMPLE_NAME <- "YOUR_SAMPLE_NAME"  # e.g., "E7.5_rep1", "T_Cells", "PBMC_10k"

# EDIT THIS: Project name (optional, for documentation)
PROJECT_NAME <- "YOUR_PROJECT_NAME"

# ============================================================================
# SECTION 2: INPUT DATA PATHS
# ============================================================================
# Paths to the raw data files (10X Genomics format)
# Use absolute paths or paths relative to your home directory (~/)

# EDIT THIS: RNA data paths (Matrix Market format)
INPUT_MTX <- "/path/to/matrix.mtx.gz"
INPUT_FEATURES <- "/path/to/features.tsv.gz"
INPUT_BARCODES <- "/path/to/barcodes.tsv.gz"

# EDIT THIS: ATAC fragments file (must be sorted and indexed)
INPUT_FRAGMENTS <- "/path/to/fragments.tsv.gz"

# ============================================================================
# SECTION 3: OUTPUT DIRECTORIES
# ============================================================================
# EDIT THIS: Path to the cloned scMultiPreDICT repository
REPO_DIR <- "/path/to/scMultiPreDICT"

# EDIT THIS: Base output directory for intermediate files
BASE_OUTPUT_DIR <- "/path/to/processed_outputs/"

# ============================================================================
# SECTION 3a: DIMENSIONALITY REDUCTION METHOD
# ============================================================================
# Choose which dimensionality reduction approach to use for metacell construction
# Options:
#   "pca_lsi"      - PCA for RNA, LSI for ATAC (default, fast, done in R)

DIM_REDUCTION_METHOD <- "pca_lsi"

# Short suffix for folder names (auto-derived from DIM_REDUCTION_METHOD)
DIMRED_METHOD_SUFFIX <- switch(
  DIM_REDUCTION_METHOD,
  "pca_lsi" = "pca_lsi",
  DIM_REDUCTION_METHOD
)

# ----------------------------------------------------------------------------
# Derived output directories (automatically constructed)
# ----------------------------------------------------------------------------
# Steps 01-02: Common preprocessing (NOT method-specific)
OUTPUT_SEURAT_DIR <- file.path(BASE_OUTPUT_DIR, "seurat_obj", SAMPLE_NAME)
OUTPUT_SPLITS_DIR <- file.path(BASE_OUTPUT_DIR, "splits", SAMPLE_NAME)
OUTPUT_TARGET_GENES_DIR <- file.path(BASE_OUTPUT_DIR, "target_genes", SAMPLE_NAME)

# Steps 03+: Method-specific outputs
OUTPUT_METACELLS_DIR <- file.path(BASE_OUTPUT_DIR, "metacells", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_FEATURES_DIR <- file.path(BASE_OUTPUT_DIR, "features_extracted", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)

# ============================================================================
# SECTION 4: SPECIES/GENOME CONFIGURATION
# ============================================================================
# EDIT THIS: Supported options are "mouse" or "human"
SPECIES <- "mouse"

# Species-specific settings (auto-configured)
if (SPECIES == "mouse") {
  GENOME <- "mm10"
  ENSDB_PACKAGE <- "EnsDb.Mmusculus.v79"
  BSGENOME_PACKAGE <- "BSgenome.Mmusculus.UCSC.mm10"
  MT_PATTERN <- "^mt-"
}

if (SPECIES == "human") {
  GENOME <- "hg38"
  ENSDB_PACKAGE <- "EnsDb.Hsapiens.v86"
  BSGENOME_PACKAGE <- "BSgenome.Hsapiens.UCSC.hg38"
  MT_PATTERN <- "^MT-"
}

# ============================================================================
# SECTION 5: QUALITY CONTROL PARAMETERS
# ============================================================================
# Adjust these thresholds based on your data quality

# RNA QC thresholds
QC_MIN_FEATURES_RNA <- 1000      # Minimum genes detected per cell
QC_MAX_FEATURES_RNA <- 6000      # Maximum genes detected per cell (doublet filter)
QC_MAX_PERCENT_MT <- 35          # Maximum mitochondrial percentage

# ATAC QC thresholds
QC_MIN_COUNT_ATAC <- 1000        # Minimum ATAC fragments per cell
QC_MAX_COUNT_ATAC <- 100000      # Maximum ATAC fragments per cell
QC_MIN_COUNT_RNA <- 1000         # Minimum RNA counts per cell
QC_MAX_COUNT_RNA <- 40000        # Maximum RNA counts per cell
QC_MAX_NUCLEOSOME_SIGNAL <- 1.7  # Maximum nucleosome signal
QC_MIN_TSS_ENRICHMENT <- 3       # Minimum TSS enrichment score

# Gene expression filter: Keep genes expressed in at least this fraction of cells
QC_MIN_GENE_FRACTION <- 0.10
# In cancer mode, retain target genes through QC even when they fall below
# QC_MIN_GENE_FRACTION. This prevents target selection from being silently
# changed by the generic low-expression filter.
QC_PRESERVE_TARGET_GENES <- TRUE

# ============================================================================
# SECTION 6: DATA SPLITTING PARAMETERS
# ============================================================================
# Train/Validation/Test split proportions (must sum to 1.0)
SPLIT_TRAIN <- 0.70
SPLIT_VAL <- 0.20
SPLIT_TEST <- 0.10

# Random seed for reproducibility
SEED_SPLIT <- 42

# ============================================================================
# SECTION 7: METACELL/KNN SMOOTHING PARAMETERS
# ============================================================================
# Dimensionality reduction parameters
PCA_DIMS <- 30                   # Number of PCA dimensions for RNA
LSI_DIMS <- 30                   # Number of LSI dimensions for ATAC
N_VARIABLE_FEATURES <- 3000      # Number of highly variable genes for PCA

# k-NN smoothing parameters
K_NEIGHBORS <- 20                # Number of neighbors for k-NN smoothing

# Smoothing space for metacells (target and predictors)
# "per_modality" = RNA (target + RNA predictors) over RNA-PC neighbours, ATAC peaks over LSI neighbours
# "joint"        = RNA and ATAC over joint RNA+ATAC neighbours
COMBINED_SMOOTHING <- Sys.getenv("SCMP_COMBINED_SMOOTHING", "per_modality")

# Target-specific metacell sensitivity mode
# FALSE = scalable baseline: one shared RNA PCA + ATAC LSI kNN graph
# TRUE  = sensitivity: rebuild RNA PCA/kNN per target after excluding that
#         target from the RNA PCA space. ATAC LSI remains target-independent.
# Output path when TRUE:
#   {METHOD}/target-specific/k{K}/...
TARGET_SPECIFIC_METACELLS <- FALSE
TARGET_SPECIFIC_MAX_TARGETS <- NA_integer_  # Optional quick test limit; NA = all targets

# Random seed for reproducibility
SEED_METACELL <- 2025

# ============================================================================
# SECTION 8: TARGET GENE CONFIGURATION
# ============================================================================
# Target genes define WHICH genes' expression to predict (the response variable Y).
#
# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  OPTION 1: Use pre-computed files (REQUIRED for reproducing results)    ║
# ║  OPTION 2: Auto-select (ONLY for analyzing NEW datasets)                ║
# ╚══════════════════════════════════════════════════════════════════════════╝

# ---- OPTION 1: Pre-computed Target Gene Files ----
# For reproducing previous results, point to the exact external files used:
#   E7.5_rep1: "/path/to/target_genes/E7.5_rep1/target_genes_hvg_100.txt"
#   E7.5_rep2: "/path/to/target_genes/E7.5_rep2/target_genes_hvg_100.txt"
#   T_Cells:   "/path/to/target_genes/T_Cells/target_genes_hvg_100.txt"
#
# Set to empty string "" to auto-generate the missing list(s) during Step 02.
# For exact reproducibility, point these to pre-defined files instead.
ANALYSIS_MODE <- "standard"  # standard or cancer
HVG_GENE_FILE <- ""
RANDOM_GENE_FILE <- ""

# Cancer mode uses an investigator-curated target list and never runs the
# automatic HVG/random target selector. The input is one gene symbol per line.
CANCER_TARGET_GENE_FILE <- ""
CANCER_TARGET_SET_NAME <- "Cancer_targets"

# ---- OPTION 2: Auto-selection Parameters (for NEW datasets) ----
N_HVG_GENES <- 100               # Number of HVGs to select as prediction targets
N_RANDOM_TARGET_GENES <- 100     # Number of random non-HVG genes
TARGET_MIN_DETECTION <- 5        # Min % of cells expressing the gene
TARGET_MAX_DETECTION <- 95       # Max % of cells expressing the gene
TARGET_MIN_MEAN_EXPR <- 0.1      # Min mean expression (log-normalized)
SEED_TARGET_GENES <- 2025        # Random seed for target gene selection

# HVG target gene selection — ATAC peak eligibility check (Step 02b)
# NOTE: HVG_WINDOW_KB is intentionally smaller than GENE_WINDOW_KB (feature
# extraction window). This is a quick eligibility check to confirm a gene has
# nearby chromatin signal before committing it as a prediction target.
HVG_WINDOW_KB           <- 25    # TSS window for ATAC peak check (kb)
HVG_PEAK_QUANTILE_CUTOFF <- "q5" # ATAC peak variability cutoff for FindTopFeatures()

# Auto-generated target gene list paths (created by Step 02b when needed)
AUTO_HVG_GENE_FILE <- file.path(
  OUTPUT_TARGET_GENES_DIR,
  sprintf("target_genes_hvg_%d.txt", N_HVG_GENES)
)
AUTO_RANDOM_GENE_FILE <- file.path(
  OUTPUT_TARGET_GENES_DIR,
  sprintf("target_genes_random_%d.txt", N_RANDOM_TARGET_GENES)
)

# Backward-compatible alias retained for scripts that still reference it directly.
TARGET_GENE_FILE <- AUTO_RANDOM_GENE_FILE

SEED_FEATURES <- 123        # Random seed for target gene selection
# ============================================================================
# SECTION 10: FEATURE EXTRACTION PARAMETERS
# ============================================================================
# Genomic window around TSS for ATAC peak extraction
GENE_WINDOW_KB <- 250            # ±250kb window from TSS

# Minimum peaks required per gene
MIN_PEAKS_PER_GENE <- 5

# Number of HVG expression features to include
N_HVG_FEATURES <- 1000  # Number of top HVGs to use as expression features

# RNA predictor vocabulary included alongside target-local ATAC peaks.
# Existing analyses retain "hvg". The cancer workflow can use
# "all_expressed", which applies objective training-only expression filters
# but does not rank or select genes by variability. "provided" accepts an
# ordered one-gene-per-line predictor list.
RNA_PREDICTOR_MODE <- "hvg"  # hvg, all_expressed, provided
RNA_PREDICTOR_GENE_FILE <- ""
RNA_PREDICTOR_MIN_DETECTION <- 0.10  # fraction of training cells, 0-1
RNA_PREDICTOR_MIN_MEAN <- 0
RNA_PREDICTOR_MIN_VARIANCE <- 0      # removes constant genes only
RNA_PREDICTOR_MAX_GENES <- Inf       # keep Inf for a true all-expressed run
RNA_PREDICTOR_EXCLUDE_PATTERNS <- character(0)

# ============================================================================
# SECTION 11: MODEL TRAINING PARAMETERS
# ============================================================================
# Which gene sets to train models on
MODEL_GENE_SET <- "both"         # Options: "HVG", "Random_genes", "both"

# Resolve target gene inputs once so every downstream step uses the same logic:
# - explicit user-provided paths take priority
# - missing paths fall back to auto-generated files in OUTPUT_TARGET_GENES_DIR
# - Step 02 runs 02b automatically only when a required list is missing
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

# Run 02b if a used target set has no user-given file
RUN_TARGET_GENE_SELECTION <- (USE_HVG_TARGETS && !nzchar(HVG_GENE_FILE_USER)) ||
  (USE_RANDOM_TARGETS && !nzchar(RANDOM_GENE_FILE_USER))

# Analysis mode: standard or cancer
ANALYSIS_MODE <- tolower(trimws(ANALYSIS_MODE))
if (!ANALYSIS_MODE %in% c("standard", "cancer")) {
  stop("ANALYSIS_MODE must be 'standard' or 'cancer'.")
}
# Cancer mode: one user-given target list replaces the HVG and random sets
if (ANALYSIS_MODE == "cancer") {
  CANCER_TARGET_GENE_FILE <- normalize_optional_path(CANCER_TARGET_GENE_FILE)
  CANCER_TARGET_SET_NAME <- gsub("[^A-Za-z0-9_.-]", "_", trimws(CANCER_TARGET_SET_NAME))
  if (!nzchar(CANCER_TARGET_GENE_FILE) || !file.exists(CANCER_TARGET_GENE_FILE)) {
    stop("Cancer mode requires an existing CANCER_TARGET_GENE_FILE: ", CANCER_TARGET_GENE_FILE)
  }
  if (!nzchar(CANCER_TARGET_SET_NAME)) stop("CANCER_TARGET_SET_NAME cannot be empty.")
  ACTIVE_TARGET_GENE_FILES <- setNames(list(CANCER_TARGET_GENE_FILE), CANCER_TARGET_SET_NAME)
  MODEL_GENE_SET <- CANCER_TARGET_SET_NAME
  RUN_TARGET_GENE_SELECTION <- FALSE
# Standard mode: the HVG and/or random target files
} else {
  ACTIVE_TARGET_GENE_FILES <- list()
  if (USE_HVG_TARGETS) ACTIVE_TARGET_GENE_FILES$HVG <- RESOLVED_HVG_GENE_FILE
  if (USE_RANDOM_TARGETS) ACTIVE_TARGET_GENE_FILES$Random_genes <- RESOLVED_RANDOM_GENE_FILE
}

# Random seed for model training
SEED_MODEL <- 123

# --- Random Forest ---
RF_N_TREES <- 500

# --- Ridge / Lasso / Elastic Net ---
# Penalty from cv.glmnet used for predictions and coefficients:
#   "lambda.1se" = largest lambda within 1 SE of the minimum CV error
#   "lambda.min" = lambda with the minimum CV error
GLMNET_LAMBDA <- "lambda.min"
SAVE_TRAINED_MODELS <- TRUE  # Set FALSE to skip saving the validation-best fitted model object
LINEAR_MODEL_PARAM_DIR <- paste0("rf", RF_N_TREES, "_seed", SEED_MODEL)
ATAC_FEATURE_APPROACH_LABEL <- "peak_approach"

# --- XGBoost validation tuning (Step 100) ---
# One global configuration is selected on representative genes using only the
# validation split, then locked for all final gene models.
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

# --- Deep Learning (Step 06) ---
NN_HIDDEN_UNITS <- 256           # Units in first hidden layer
NN_N_HIDDEN_LAYERS <- 3          # Number of hidden layers (1, 2, or 3)
NN_DROPOUT_RATE <- 0.1           # Dropout rate for regularization
NN_LEARNING_RATE <- 0.001        # Adam optimizer learning rate
NN_BATCH_SIZE <- 256             # Training batch size
NN_MAX_EPOCHS <- 100             # Maximum training epochs
NN_EARLY_STOP_PATIENCE <- 10     # Early stopping patience

# Grid search options (set to FALSE to use fixed params above)
NN_USE_GRID_SEARCH <- TRUE
NN_GRID_UNITS <- c(256)
NN_GRID_DROPOUT <- c(0, 0.1)
NN_GRID_BATCH <- c(256, 512)

# EDIT THIS: Conda environment used by reticulate for TensorFlow/Keras
CONDA_ENV_NAME <- "your_r_tensorflow_env"

# --- SHAP model interpretation (Step 07/08) ---
SHAP_MODEL_BACKEND <- "deepnn"       # Options: "deepnn" or "random_forest"
SHAP_N_BACKGROUND <- 20             # kmeans background clusters for Kernel SHAP
SHAP_TEST_FRACTION <- 0.5           # Fraction of test cells eligible for explanation
SHAP_MAX_TEST_CELLS <- 50           # Hard cap to keep Kernel SHAP practical
SHAP_NSAMPLES <- "auto"             # KernelExplainer nsamples; use "auto" or an integer
SHAP_TOP_N_FEATURES <- 30           # Features shown in SHAP bar plots
SHAP_RANDOM_SEED <- SEED_MODEL
SHAP_RF_RETRAIN_IF_MISSING <- FALSE # TRUE retrains only one gene's RF if not saved
SHAP_RF_SAVE_RETRAINED_MODEL <- TRUE

# ============================================================================
# SECTION 12: COMPUTATIONAL RESOURCES
# ============================================================================
N_CORES <- 4                     # Default cores for local runs
MAX_CORES_TRAINING <- 32         # Maximum cores for model training

# Batch processing for gene-level parallelization (Step 05)
GENES_PER_BATCH <- 20            # Number of genes to process per batch (prevents resource overload)
RF_NUM_THREADS <- 1              # Threads per Random Forest model (1 = single-threaded, safer for gene-level parallelism)

USE_DISK_BACKED <- FALSE         # Use disk-backed matrices for large datasets

# EDIT THIS: Conda environment names
CONDA_ENV_R <- "your_r_bioc_env"
CONDA_ENV_PYTHON <- "your_python_env"

# EDIT THIS: SLURM settings
SLURM_PARTITION <- "your_slurm_partition"
SLURM_LOG_DIR  <- "/path/to/slurm_logs"
SLURM_JOBS_DIR <- "/path/to/generated_sbatch"

# ============================================================================
# SECTION 13: RESULTS OUTPUT DIRECTORIES
# ============================================================================
# EDIT THIS: Base directory for final results
BASE_RESULTS_DIR <- "/path/to/results/"

# Model output directories
OUTPUT_MODELS_LINEAR_DIR <- file.path(BASE_RESULTS_DIR, "models/LINEAR_AND_TREE_BASED", SAMPLE_NAME, DIMRED_METHOD_SUFFIX, LINEAR_MODEL_PARAM_DIR, ATAC_FEATURE_APPROACH_LABEL)

NN_ARCH_LABEL <- switch(
  as.character(NN_N_HIDDEN_LAYERS),
  "1" = "One_hidden_layer",
  "2" = "Two_hidden_layer",
  "3" = "Three_hidden_layer",
  paste0(NN_N_HIDDEN_LAYERS, "_hidden_layer")
)

OUTPUT_MODELS_NN_DIR <- file.path(BASE_RESULTS_DIR, "models/NEURAL_NETWORKS", SAMPLE_NAME, DIMRED_METHOD_SUFFIX, NN_ARCH_LABEL, ATAC_FEATURE_APPROACH_LABEL)
OUTPUT_SHAP_DIR <- file.path(BASE_RESULTS_DIR, "shap_analysis", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_FIGURES_DIR <- file.path(BASE_RESULTS_DIR, "figures", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)

# ============================================================================
# SLURM RESOURCE REQUIREMENTS (adjust based on your dataset size)
# ============================================================================
SLURM_RESOURCES <- list(
  step_01 = list(cpus = 8, mem_gb = 64, time_hours = 4, job_name = "qc_preprocess"),
  step_02b = list(cpus = 4, mem_gb = 32, time_hours = 1, job_name = "target_genes"),
  step_020 = list(cpus = 4, mem_gb = 32, time_hours = 1, job_name = "data_split"),
  step_030 = list(cpus = 32, mem_gb = 256, time_hours = 8, job_name = "metacell"),
  step_040 = list(cpus = 32, mem_gb = 256, time_hours = 12, job_name = "feature_extract"),
  step_050 = list(cpus = 32, mem_gb = 128, time_hours = 12, job_name = "model_linear"),
  step_060 = list(cpus = 16, mem_gb = 64, time_hours = 24, job_name = "model_nn")
)

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

#' Create all output directories
create_output_directories <- function() {
  # Output folders used by the pipeline
  dirs <- c(
    OUTPUT_SEURAT_DIR,
    OUTPUT_SPLITS_DIR,
    OUTPUT_METACELLS_DIR,
    OUTPUT_FEATURES_DIR,
    OUTPUT_TARGET_GENES_DIR,
    OUTPUT_MODELS_LINEAR_DIR,
    OUTPUT_MODELS_NN_DIR,
    OUTPUT_SHAP_DIR,
    OUTPUT_FIGURES_DIR
  )
  
  # Make each folder that does not exist
  for (dir in dirs) {
    dir <- path.expand(dir)
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE)
      cat(sprintf("Created directory: %s\n", dir))
    }
  }
}

#' Print all configured output directories
#' Useful for verifying paths before running pipeline
print_output_directories <- function() {
  # Print the sample, method and each output folder
  cat("\n")
  cat("=" , rep("=", 70), "\n", sep = "")
  cat("OUTPUT DIRECTORY CONFIGURATION\n")
  cat("=" , rep("=", 70), "\n\n", sep = "")
  
  cat(sprintf("Sample: %s\n", SAMPLE_NAME))
  cat(sprintf("Dimensionality Reduction Method: %s (%s)\n\n", 
              DIM_REDUCTION_METHOD, DIMRED_METHOD_SUFFIX))
  
  cat("COMMON DIRECTORIES (method-independent):\n")
  cat(sprintf("  Seurat Objects:     %s\n", path.expand(OUTPUT_SEURAT_DIR)))
  cat(sprintf("  Data Splits:        %s\n", path.expand(OUTPUT_SPLITS_DIR)))
  cat(sprintf("  Target Genes:       %s\n\n", path.expand(OUTPUT_TARGET_GENES_DIR)))
  
  cat("METHOD-SPECIFIC DIRECTORIES (organized by dimred method):\n")
  cat(sprintf("  Metacells:          %s\n", path.expand(OUTPUT_METACELLS_DIR)))
  cat(sprintf("  Features:           %s\n", path.expand(OUTPUT_FEATURES_DIR)))
  cat(sprintf("  Linear Models:      %s\n", path.expand(OUTPUT_MODELS_LINEAR_DIR)))
  cat(sprintf("  Neural Networks:    %s\n", path.expand(OUTPUT_MODELS_NN_DIR)))
  cat(sprintf("  SHAP Analysis:      %s\n", path.expand(OUTPUT_SHAP_DIR)))
  cat(sprintf("  Figures:            %s\n\n", path.expand(OUTPUT_FIGURES_DIR)))
  
  cat("=" , rep("=", 70), "\n\n", sep = "")
}

#' Load appropriate annotation packages
# Load the EnsDb and BSgenome packages for the species
load_annotation_packages <- function() {
  if (SPECIES == "mouse") {
    suppressPackageStartupMessages({
      library(EnsDb.Mmusculus.v79)
      library(BSgenome.Mmusculus.UCSC.mm10)
    })
  } else if (SPECIES == "human") {
    suppressPackageStartupMessages({
      library(EnsDb.Hsapiens.v86)
      library(BSgenome.Hsapiens.UCSC.hg38)
    })
  }
}

#' Get EnsDb object based on species
# EnsDb annotation for the species
get_ensdb <- function() {
  if (SPECIES == "mouse") {
    return(EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)
  } else if (SPECIES == "human") {
    return(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
  }
}

#' Print configuration summary
print_config <- function() {
  # Print the main settings
  cat("\n")
  cat("=", rep("=", 70), "\n", sep = "")
  cat("PIPELINE CONFIGURATION\n")
  cat("=", rep("=", 70), "\n\n", sep = "")
  
  cat("Sample:", SAMPLE_NAME, "\n")
  cat("Species:", SPECIES, "(", GENOME, ")\n")
  cat("Dimensionality Reduction:", DIM_REDUCTION_METHOD, "\n")
  cat("Base output:", BASE_OUTPUT_DIR, "\n\n")
  
  cat("QC Thresholds:\n")
  cat("  RNA features:", QC_MIN_FEATURES_RNA, "-", QC_MAX_FEATURES_RNA, "\n")
  cat("  MT percentage: <", QC_MAX_PERCENT_MT, "%\n")
  cat("  ATAC counts:", QC_MIN_COUNT_ATAC, "-", QC_MAX_COUNT_ATAC, "\n\n")
  
  cat("Data Splits:\n")
  cat("  Train:", SPLIT_TRAIN * 100, "%\n")
  cat("  Validation:", SPLIT_VAL * 100, "%\n")
  cat("  Test:", SPLIT_TEST * 100, "%\n\n")
  
  cat("Metacell Parameters:\n")
  cat("  PCA/LSI dims:", PCA_DIMS, "\n")
  cat("  k-NN neighbors:", K_NEIGHBORS, "\n\n")
  cat("  Target-specific metacells:", TARGET_SPECIFIC_METACELLS, "\n\n")

  cat("Target Gene Inputs:\n")
  cat("  Model gene set:", MODEL_GENE_SET, "\n")
  cat("  HVG targets:", if (nzchar(HVG_GENE_FILE_USER)) "provided" else "auto if missing", "\n")
  cat("  Random targets:", if (nzchar(RANDOM_GENE_FILE_USER)) "provided" else "auto if missing", "\n")
  cat("  Run Step 02b automatically:", RUN_TARGET_GENE_SELECTION, "\n\n")
}

#' Validate configuration
validate_config <- function() {
  # Collected error messages
  errors <- c()
  
  # Check split proportions
  if (abs(SPLIT_TRAIN + SPLIT_VAL + SPLIT_TEST - 1.0) > 0.001) {
    errors <- c(errors, "Split proportions must sum to 1.0")
  }
  
  # Check species
  if (!SPECIES %in% c("mouse", "human")) {
    errors <- c(errors, "SPECIES must be 'mouse' or 'human'")
  }
  
  # Check input files exist
  if (!file.exists(path.expand(INPUT_MTX))) {
    errors <- c(errors, paste("INPUT_MTX not found:", INPUT_MTX))
  }
  if (!file.exists(path.expand(INPUT_FEATURES))) {
    errors <- c(errors, paste("INPUT_FEATURES not found:", INPUT_FEATURES))
  }
  if (!file.exists(path.expand(INPUT_BARCODES))) {
    errors <- c(errors, paste("INPUT_BARCODES not found:", INPUT_BARCODES))
  }
  if (!file.exists(path.expand(INPUT_FRAGMENTS))) {
    errors <- c(errors, paste("INPUT_FRAGMENTS not found:", INPUT_FRAGMENTS))
  }

  # Check user-given target gene files exist
  if (nzchar(HVG_GENE_FILE_USER) && !file.exists(HVG_GENE_FILE_USER)) {
    errors <- c(errors, paste("HVG_GENE_FILE not found:", HVG_GENE_FILE_USER))
  }
  if (nzchar(RANDOM_GENE_FILE_USER) && !file.exists(RANDOM_GENE_FILE_USER)) {
    errors <- c(errors, paste("RANDOM_GENE_FILE not found:", RANDOM_GENE_FILE_USER))
  }
  
  # Print errors and stop if any
  if (length(errors) > 0) {
    cat("Configuration errors:\n")
    for (err in errors) {
      cat("  ERROR:", err, "\n")
    }
    stop("Please fix configuration errors before proceeding.")
  }
  
  cat("Configuration validated successfully!\n")
}

#' Generate SLURM sbatch file for a pipeline step
#' @param step_name Name of step (e.g., "010", "020")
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

  # Embed config path so the job is self-contained
  config_for_job <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
  if (nchar(config_for_job) > 0) {
    sbatch_lines <- c(sbatch_lines,
      "# Configuration file (embedded at generation time)",
      sprintf("export SCMULTIPREDICT_CONFIG=\"%s\"", normalizePath(config_for_job, mustWork = FALSE)),
      ""
    )
  }

  # Run script — use absolute path via REPO_DIR so the job works from any working directory
  # Absolute script path under REPO_DIR and the run command
  repo_dir <- normalizePath(path.expand(REPO_DIR), mustWork = FALSE)
  if (is_python) {
    script_path <- file.path(repo_dir, "combined", "python", script_name)
    run_cmd <- sprintf("python \"%s\" %s", script_path, extra_args)
  } else {
    script_path <- file.path(repo_dir, "combined", "R", script_name)
    run_cmd <- sprintf("Rscript \"%s\" %s", script_path, extra_args)
  }
  
  # Run the script and print the completion time
  sbatch_lines <- c(sbatch_lines,
    "# Run the script",
    run_cmd,
    "",
    "# Print completion",
    "echo \"\"",
    "echo \"Job completed at $(date)\"",
    "echo \"Exit code: $?\""
  )
  
  # Write the sbatch file
  # Write to file
  sbatch_filename <- file.path(output_dir, sprintf("%s_%s.sbatch", step_name, SAMPLE_NAME))
  writeLines(sbatch_lines, sbatch_filename)
  
  # Print the file name and resources
  cat(sprintf("Generated: %s\n", sbatch_filename))
  cat(sprintf("  Resources: %d CPUs, %dG RAM, %s time\n", res$cpus, res$mem_gb, time_str))
  
  invisible(sbatch_filename)
}

#' Generate all sbatch files for the pipeline
#' @param output_dir Directory to save sbatch files
#' @param gene_set Which gene set to use: "HVG" or "Random_genes"
#' @param output_dir Directory to write sbatch files to (default: SLURM_JOBS_DIR from config)
generate_all_sbatch <- function(output_dir = NULL) {
  # Default output folder from the config
  if (is.null(output_dir)) {
    output_dir <- path.expand(SLURM_JOBS_DIR)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\n=== Generating SLURM sbatch files ===\n")
  cat("Output directory:", output_dir, "\n\n")
  
  # Step 01: QC and Preprocessing
  generate_sbatch("step_01", "01_quality_control.R", output_dir)
  
  # Step 020: Data Splitting
  generate_sbatch("step_020", "02_data_splitting.R", output_dir)
  
  # Step 030: Metacell Creation (linear method)
  generate_sbatch("step_030", "03_metacell_creation_pca_lsi.R", output_dir)
  
  # Step 040: Feature Extraction
  generate_sbatch("step_040", "04_feature_extraction.R", output_dir)
  
  # Step 050: Linear/RF Models (uses parallel processing internally)
  generate_sbatch("step_050", "05_linear_tree_models.R", output_dir)
  
  # Step 060: Neural Network
  generate_sbatch("step_060", "06_neural_network.R", output_dir)
  
  cat("\nAll sbatch files generated in:", output_dir, "\n")
  cat("\n=== Pipeline Submission Order ===\n")
  cat("# Submit in order, waiting for each to complete:\n")
  cat(sprintf("sbatch step_01_%s.sbatch      # QC and Preprocessing\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_020_%s.sbatch     # Data Splitting (+ auto target gene selection if needed)\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_030_%s.sbatch     # Metacell Creation\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_040_%s.sbatch     # Feature Extraction\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_050_%s.sbatch     # Linear/Tree Models\n", SAMPLE_NAME))
  cat(sprintf("sbatch step_060_%s.sbatch     # Neural Network\n", SAMPLE_NAME))
  cat("\n")
}

# ============================================================================
# PARAMETER-ENCODED OUTPUT PATHS
# ============================================================================
# All method-specific output directories are re-derived here using the actual
# parameter values. This runs unconditionally — the folder names always reflect
# exactly what was used, making every run self-documenting and preventing any
# two runs with different parameters from writing to the same location.
#
# Resulting structure:
#   metacells/{SAMPLE}/{METHOD}/k{K}/
#   features_extracted/{SAMPLE}/{METHOD}/k{K}/w{W}kb_hvg{H}/
#   models/.../{SAMPLE}/{METHOD}/k{K}/w{W}kb_hvg{H}/rf{TREES}_seed{SEED}/{ATAC_FEATURE_APPROACH}/
#
# Steps 1-2 outputs (seurat_obj/, splits/) are NOT re-derived here — they are
# always shared across runs of the same dataset regardless of parameters.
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
# Feature folder name
FEATURE_PARAM_DIR <- paste0("w", GENE_WINDOW_KB, "kb_", RNA_PREDICTOR_PARAM_DIR)
# Add a target-specific subfolder if target-specific metacells are used
DIMRED_OUTPUT_DIR  <- if (exists("TARGET_SPECIFIC_METACELLS", inherits = TRUE) &&
                          isTRUE(TARGET_SPECIFIC_METACELLS)) {
  file.path(DIMRED_METHOD_SUFFIX, "target-specific")
} else {
  DIMRED_METHOD_SUFFIX
}

# Output folders that include the parameter folders
OUTPUT_METACELLS_DIR     <- file.path(BASE_OUTPUT_DIR,  "metacells",
                              SAMPLE_NAME, DIMRED_OUTPUT_DIR, METACELL_PARAM_DIR)

OUTPUT_FEATURES_DIR      <- file.path(BASE_OUTPUT_DIR,  "features_extracted",
                              SAMPLE_NAME, DIMRED_OUTPUT_DIR, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)

OUTPUT_MODELS_LINEAR_DIR <- file.path(BASE_RESULTS_DIR, "models/LINEAR_AND_TREE_BASED",
                              SAMPLE_NAME, DIMRED_OUTPUT_DIR, METACELL_PARAM_DIR,
                              FEATURE_PARAM_DIR, LINEAR_MODEL_PARAM_DIR, ATAC_FEATURE_APPROACH_LABEL)

OUTPUT_MODELS_NN_DIR     <- file.path(BASE_RESULTS_DIR, "models/NEURAL_NETWORKS",
                              SAMPLE_NAME, DIMRED_OUTPUT_DIR, METACELL_PARAM_DIR,
                              FEATURE_PARAM_DIR, NN_ARCH_LABEL, ATAC_FEATURE_APPROACH_LABEL)

OUTPUT_SHAP_DIR          <- file.path(BASE_RESULTS_DIR, "shap_analysis",
                              SAMPLE_NAME, DIMRED_OUTPUT_DIR, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)

OUTPUT_FIGURES_DIR       <- file.path(BASE_RESULTS_DIR, "figures",
                              SAMPLE_NAME, DIMRED_OUTPUT_DIR, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)

# ============================================================================
# AUTO-LOAD MESSAGE
# ============================================================================
cat("\n[CONFIG] Loaded configuration for sample:", SAMPLE_NAME, "\n")
cat("[CONFIG] Species:", SPECIES, "| Genome:", GENOME, "\n")
cat("[CONFIG] Dimensionality Reduction:", DIM_REDUCTION_METHOD, "\n")
cat("[CONFIG] Target-specific metacells:", TARGET_SPECIFIC_METACELLS, "\n")
cat("[CONFIG] k =", K_NEIGHBORS,
    "| window =", GENE_WINDOW_KB, "kb",
    "| RNA predictors =", RNA_PREDICTOR_MODE, "\n")
cat("[CONFIG] Metacells :", OUTPUT_METACELLS_DIR, "\n")
cat("[CONFIG] Features  :", OUTPUT_FEATURES_DIR, "\n")
cat("[CONFIG] Use print_config() for full configuration\n\n")
