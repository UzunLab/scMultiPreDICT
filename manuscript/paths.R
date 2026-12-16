# Folders used by the manuscript scripts (R), read from environment variables; the shell and Python scripts read the
# same variables (paths.sh). Set them before running a script, for example
#   export SCMP_RESULTS_ROOT=/path/to/results SCMP_DATA_ROOT=/path/to/data ...
# manuscript/README.md describes what each folder holds.

# Value of a folder variable; stops with a message when it is not set and has no default
scmp_path <- function(var, default = NULL) {
  value <- Sys.getenv(var, "")
  if (!nzchar(value)) {
    if (is.null(default)) stop("Set the environment variable ", var, " (see manuscript/README.md)", call. = FALSE)
    value <- default
  }
  path.expand(value)
}

# Pipeline outputs (processed data, models, SHAP)
RESULTS_ROOT <- scmp_path("SCMP_RESULTS_ROOT")
# Downloaded raw data and external resources
DATA_ROOT <- scmp_path("SCMP_DATA_ROOT")
# Per-dataset run folders (sensitivity runs)
RUNS_ROOT <- scmp_path("SCMP_RUNS_ROOT")
# Source objects of samples processed before the 1,000-target runs (PBMC D1 and mouse brain)
SOURCE_ROOT <- scmp_path("SCMP_SOURCE_ROOT")
# Figures and tables written by the manuscript scripts
FIGURES_ROOT <- scmp_path("SCMP_FIGURES_ROOT", file.path(RESULTS_ROOT, "MANUSCRIPT_FIGURES"))
