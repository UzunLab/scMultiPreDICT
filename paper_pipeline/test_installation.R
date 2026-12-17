#!/usr/bin/env Rscript
# ============================================================================
# scMultiPreDICT manuscript pipeline: environment diagnostic
# ============================================================================
# Checks the R packages used by the manuscript pipeline and the native PyTorch
# environment used for the MLP and ResNet manuscript results.
#
# Usage:
#   Rscript test_installation.R
#   PYTHON_BIN=/path/to/python Rscript test_installation.R
#
# This does not validate user-specific paths, Slurm settings, input data or
# the TensorFlow/Keras step 6, which the manuscript did not use.
# ============================================================================

cat("\nscMultiPreDICT manuscript-pipeline environment diagnostic\n")
cat("========================================================\n\n")

# Counts of passed and failed checks, and the warnings
passed <- 0L
failed <- 0L
warnings <- character()

# Print whether a package loads and its version; count it as passed, failed, or a warning when optional
check_r_package <- function(package, required = TRUE) {
  available <- requireNamespace(package, quietly = TRUE)
  label <- if (available) "[OK]" else if (required) "[MISSING]" else "[OPTIONAL]"
  version <- if (available) as.character(utils::packageVersion(package)) else ""
  cat(sprintf("  %s %s %s\n", label, package, version))
  if (available) passed <<- passed + 1L
  else if (required) failed <<- failed + 1L
  else warnings <<- c(warnings, sprintf("Optional package unavailable: %s", package))
  available
}

cat("R packages\n")
cat("----------\n")
# Required packages
for (package in c(
  "Seurat", "Signac", "Matrix", "dplyr", "ggplot2", "glmnet", "ranger",
  "xgboost", "RANN", "GenomicRanges", "GenomeInfoDb", "IRanges", "S4Vectors"
)) check_r_package(package)

cat("\nOptional species resources\n")
cat("--------------------------\n")
for (package in c("EnsDb.Mmusculus.v79", "EnsDb.Hsapiens.v86")) check_r_package(package, required = FALSE)

cat("\nNative PyTorch environment used for manuscript MLP and ResNet\n")
cat("-------------------------------------------------------------\n")
# Python from PYTHON_BIN, else python on PATH; check that it imports numpy, pandas, scipy and torch
python <- Sys.getenv("PYTHON_BIN", unset = Sys.which("python"))
if (!nzchar(python)) {
  cat("  [MISSING] Python executable. Set PYTHON_BIN to test the PyTorch environment.\n")
  failed <- failed + 1L
} else {
  command <- "import numpy, pandas, scipy, torch; print('torch=' + torch.__version__ + '; cuda=' + str(torch.cuda.is_available()))"
  output <- tryCatch(
    system2(python, c("-c", shQuote(command)), stdout = TRUE, stderr = TRUE),
    error = function(e) e
  )
  if (inherits(output, "error") || !identical(attr(output, "status"), NULL)) {
    cat(sprintf("  [MISSING] PyTorch dependencies are unavailable through %s\n", python))
    failed <- failed + 1L
  } else {
    cat(sprintf("  [OK] %s\n", paste(output, collapse = " ")))
    passed <- passed + 1L
  }
}

cat("\nConfiguration templates\n")
cat("-----------------------\n")
# Config templates, with paths relative to paper_pipeline/
for (template in c(
  "combined/R/config_template.R", "rna_only/R/config_template.R", "atac_only/R/config_template.R"
)) {
  if (file.exists(template)) {
    cat(sprintf("  [OK] %s\n", template))
    passed <- passed + 1L
  } else {
    cat(sprintf("  [MISSING] %s\n", template))
    failed <- failed + 1L
  }
}

cat("\nSummary\n")
cat("-------\n")
# Print the counts and warnings; exit with status 1 when a check failed
cat(sprintf("Passed: %d\nFailed: %d\n", passed, failed))
if (length(warnings)) cat(paste0("Warnings:\n  - ", paste(warnings, collapse = "\n  - "), "\n"))
if (failed) quit(status = 1L)
