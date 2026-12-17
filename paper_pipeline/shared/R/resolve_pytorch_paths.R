#!/usr/bin/env Rscript

# Resolve the exported PyTorch feature directories and parameter-specific
# result directories from an existing per-dataset R configuration.

# Read the --name value arguments into a list
args <- commandArgs(trailingOnly = TRUE)
options <- list()
i <- 1L
while (i <= length(args)) {
  key <- args[[i]]
  if (!startsWith(key, "--") || i == length(args)) {
    stop("Arguments must be provided as --name value pairs.", call. = FALSE)
  }
  options[[substring(key, 3L)]] <- args[[i + 1L]]
  i <- i + 2L
}

# Stop if a required option is missing
required_options <- c("config", "arm", "model", "param-label", "output")
missing_options <- required_options[!vapply(required_options, function(x) {
  !is.null(options[[x]]) && nzchar(options[[x]])
}, logical(1))]
if (length(missing_options) > 0L) {
  stop("Missing required option(s): ", paste(missing_options, collapse = ", "), call. = FALSE)
}

# Option values
config_path <- normalizePath(path.expand(options$config), mustWork = TRUE)
arm <- options$arm
model <- tolower(options$model)
param_label <- options[["param-label"]]
output_path <- path.expand(options$output)

# Check the arm, model and label are valid
if (!arm %in% c("combined", "rna_only", "atac_only")) {
  stop("Unsupported arm: ", arm, call. = FALSE)
}
if (!model %in% c("mlp", "resnet")) {
  stop("Unsupported PyTorch model: ", model, call. = FALSE)
}
if (!grepl("^[A-Za-z0-9._-]+$", param_label)) {
  stop("--param-label may contain only letters, numbers, dots, underscores, and hyphens.", call. = FALSE)
}

# Source the config into its own environment, hiding its output
config <- new.env(parent = globalenv())
invisible(capture.output(source(config_path, local = config, chdir = TRUE)))

# Stop if the config lacks a needed variable
required_config <- c(
  "BASE_OUTPUT_DIR", "BASE_RESULTS_DIR", "SAMPLE_NAME",
  "DIMRED_METHOD_SUFFIX", "METACELL_PARAM_DIR", "FEATURE_PARAM_DIR",
  "MODEL_GENE_SET"
)
missing_config <- required_config[!vapply(required_config, exists, logical(1), envir = config, inherits = FALSE)]
if (length(missing_config) > 0L) {
  stop(
    "Config is missing required variable(s): ",
    paste(missing_config, collapse = ", "),
    call. = FALSE
  )
}

# Return a config variable
get_config <- function(name) get(name, envir = config, inherits = FALSE)
# Sample, reduction folder and ATAC feature arm from the config
sample_name <- as.character(get_config("SAMPLE_NAME"))
dimred_output_dir <- if (exists("DIMRED_OUTPUT_DIR", envir = config, inherits = FALSE)) {
  as.character(get_config("DIMRED_OUTPUT_DIR"))
} else {
  as.character(get_config("DIMRED_METHOD_SUFFIX"))
}
feature_arm <- if (exists("ATAC_FEATURE_APPROACH_LABEL", envir = config, inherits = FALSE)) {
  as.character(get_config("ATAC_FEATURE_APPROACH_LABEL"))
} else {
  "peak_approach"
}

# Folder parts shared by the export and model paths
common_parts <- c(
  sample_name,
  dimred_output_dir,
  as.character(get_config("METACELL_PARAM_DIR")),
  as.character(get_config("FEATURE_PARAM_DIR"))
)

# Export base: BASE_PYTORCH_EXPORT_DIR when the config sets it, otherwise BASE_OUTPUT_DIR
export_base <- if (exists("BASE_PYTORCH_EXPORT_DIR", envir = config, inherits = FALSE)) {
  get_config("BASE_PYTORCH_EXPORT_DIR")
} else {
  get_config("BASE_OUTPUT_DIR")
}

# Export folder of the PyTorch features; RNA-only has no feature arm folder
export_root <- do.call(file.path, as.list(c(
  path.expand(as.character(export_base)),
  "features_extracted_pytorch",
  common_parts,
  if (arm == "rna_only") character(0) else feature_arm
)))

# Model output folder for this model and parameter label
model_root <- do.call(file.path, as.list(c(
  path.expand(as.character(get_config("BASE_RESULTS_DIR"))),
  "models",
  toupper(model),
  common_parts,
  param_label,
  if (arm == "rna_only") character(0) else feature_arm
)))

# Target sets: MODEL_GENE_SET, or SCMULTIPREDICT_GENE_SET when set
requested <- as.character(get_config("MODEL_GENE_SET"))
gene_set_override <- Sys.getenv("SCMULTIPREDICT_GENE_SET", unset = "")
if (nzchar(gene_set_override)) {
  requested <- gene_set_override
}
# With "both", use every exported set that has train.csv files
if (identical(requested, "both")) {
  candidate_dirs <- list.dirs(export_root, recursive = FALSE, full.names = TRUE)
  gene_sets <- sort(basename(candidate_dirs[vapply(candidate_dirs, function(path) {
    any(file.exists(file.path(path, list.files(path), "train.csv")))
  }, logical(1))]))
} else {
  # Otherwise check the set name
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", requested)) {
    stop("Invalid target-set label: ", requested, call. = FALSE)
  }
  gene_sets <- requested
}

# Stop if an exported set folder is missing
input_dirs <- file.path(export_root, gene_sets)
missing_inputs <- gene_sets[!dir.exists(input_dirs)]
if (length(missing_inputs) > 0L) {
  stop(
    "Missing exported feature directory/directories for: ",
    paste(missing_inputs, collapse = ", "),
    ". Run the export job successfully first.",
    call. = FALSE
  )
}

# One row per set: set, input folder, output folder, sample
manifest <- data.frame(
  GeneSet = gene_sets,
  InputDir = input_dirs,
  OutputDir = file.path(model_root, gene_sets),
  SampleName = sample_name,
  stringsAsFactors = FALSE
)

# Write the manifest as a tab-separated file without header
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
utils::write.table(
  manifest,
  file = output_path,
  sep = "\t",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE,
  na = ""
)

# Print the number of sets
cat(sprintf("Resolved %d gene set(s) for %s.\n", nrow(manifest), model))
