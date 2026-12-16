# Folders used by the dataset preparation scripts, read from environment variables (README.md describes each).
# Each is read when a script first uses it, so only the variables a script needs have to be set.
# The shell launchers read the same variables directly.

# Value of a folder variable; stops with a message when it is not set
scmp_path <- function(var) {
  value <- Sys.getenv(var, "")
  if (!nzchar(value)) stop("Set the environment variable ", var, " (see dataset_preparation/README.md)", call. = FALSE)
  path.expand(value)
}

# Preparation outputs (labels, cell lists, manifests) and processed input objects
delayedAssign("RESULTS_ROOT", scmp_path("SCMP_RESULTS_ROOT"))
# Downloaded data: GEO metadata, ENCODE fragments, mouse brain and lung adenocarcinoma files, reference atlases
delayedAssign("DATA_ROOT", scmp_path("SCMP_DATA_ROOT"))
# Source objects of the samples annotated before the main runs (PBMC donors 1 and 2, mouse brain)
delayedAssign("SOURCE_ROOT", scmp_path("SCMP_SOURCE_ROOT"))
# Pipeline run folder (configs/ of each sample)
delayedAssign("RUNS_ROOT", scmp_path("SCMP_RUNS_ROOT"))
# Raw 10x matrices of the mouse embryo samples (GSE205117), one folder per sample
delayedAssign("EMBRYO_RAW_DIR", scmp_path("SCMP_EMBRYO_RAW_DIR"))
# 10x Genomics PBMC multiome downloads (filtered matrix .h5 and ATAC fragments)
delayedAssign("PBMC_RAW_DIR", scmp_path("SCMP_PBMC_RAW_DIR"))
