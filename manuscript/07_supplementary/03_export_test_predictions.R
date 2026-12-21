# Zenodo export: per-cell test-set predictions of every model in the main analysis (29 populations, default parameters),
# one file per population and feature set: RNA-only, ATAC-only with peaks, ATAC-only with 500-bp bins (whole lung: the
# run with the LSI on the filtered bins) and RNA + ATAC with peaks. Each row is one test cell of one target gene, with
# the observed (smoothed) expression and the prediction of each model, rounded to 4 significant digits.
# Inputs: predictions_test.csv of each gene model, in the result folders that load_test_metrics reads
# Outputs: <out>/<population_id>/<population_id>_<feature_set>.csv.gz
#          (out = RESULTS_ROOT/ZENODO_RELEASE/results/test_predictions, or the folder given as the first argument)
# Usage: Rscript 07_supplementary/03_export_test_predictions.R [out_dir]
#        SCMP_POPULATIONS=<id,id,...> restricts the export to those populations (dry runs)

script_file <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(dirname(dirname(script_file)), "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Run folder; output folder (first argument or the Zenodo folder); populations, optionally restricted by SCMP_POPULATIONS
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
OUT_DIR <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else
  file.path(RESULTS_ROOT, "ZENODO_RELEASE", "results", "test_predictions")
POPS <- as.character(as.data.table(INTERNAL_CONTEXTS)$Dataset)
if (nzchar(Sys.getenv("SCMP_POPULATIONS"))) POPS <- intersect(POPS, strsplit(Sys.getenv("SCMP_POPULATIONS"), ",")[[1]])
# Model columns as in the manuscript
MODELS <- c(OLS = "OLS", Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic Net", RandomForest = "Random Forest",
            XGBoost = "XGBoost", MLP = "MLP", ResNet = "ResNet")
# Feature sets: arm, ATAC approach folder and file label
SETS <- data.table(arm = c("rna", "atac", "atac", "combined"),
                   approach = c("peak_approach", "peak_approach", "bins_500bp_genomewide", "peak_approach"),
                   label = c("rna_only", "atac_only_peaks", "atac_only_bins", "rna_atac_peaks"))

# Test predictions of one family folder: one row per gene and cell, observed value and model columns
read_family <- function(dir) {
  genes <- list.files(dir)
  f <- file.path(dir, genes, "predictions_test.csv")
  # Gene models whose prediction file was not written (metrics only) are skipped
  genes <- genes[file.exists(f) & file.size(f) > 0]
  rbindlist(lapply(genes, function(g) {
    p <- fread(file.path(dir, g, "predictions_test.csv"))
    setnames(p, 1:2, c("cell_barcode", "observed"))
    # Model columns as numbers (columns of a model that was not estimable are read as text "NA")
    mc <- names(p)[-(1:2)]
    p[, (mc) := lapply(.SD, function(v) suppressWarnings(as.numeric(v))), .SDcols = mc]
    p[, target_gene := g]
  }), fill = TRUE)
}

# One output folder per population; one file per feature set
for (ds in POPS) {
  dir.create(file.path(OUT_DIR, ds), recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(SETS))) {
    # Whole lung bins: the run with the LSI on the filtered bins
    approach <- if (ds == "HUMAN_LUNG_All" && SETS$approach[i] == "bins_500bp_genomewide") "bins_500bp_genomewide_top200k" else SETS$approach[i]
    # Predictions of each model family (latest run folder), merged by gene and cell; families without results skipped
    p <- NULL
    for (fam in FAMILY_DIRS) {
      f <- latest_metrics_file(file.path(T1000, ARM_DIR[[SETS$arm[i]]], "results/models", fam, ds, arm_subpath(SETS$arm[i], approach = approach)))
      if (is.na(f)) next
      d <- read_family(dirname(f))
      if (is.null(p)) { p <- d; next }
      # Observed values must agree across families (neural network files store 6-7 significant digits)
      chk <- merge(p[!is.na(observed), .(target_gene, cell_barcode, o1 = observed)], d[, .(target_gene, cell_barcode, o2 = observed)])
      stopifnot(max(abs(chk$o1 - chk$o2)) < 1e-4)
      p <- merge(p, d[, .(target_gene, cell_barcode, observed_new = observed)], by = c("target_gene", "cell_barcode"), all = TRUE)
      # Observed value from this family for genes missing from the earlier ones
      p[is.na(observed), observed := observed_new][, observed_new := NULL]
      # Model columns of this family added
      p <- merge(p, d[, !"observed"], by = c("target_gene", "cell_barcode"), all = TRUE)
    }
    if (is.null(p)) { message(ds, " ", SETS$label[i], ": no results"); next }
    # Values rounded to 4 significant digits; manuscript model names; columns and rows ordered; file saved and summarized
    mc <- intersect(names(MODELS), names(p))
    p[, c("observed", mc) := lapply(.SD, signif, 4), .SDcols = c("observed", mc)]
    setnames(p, mc, MODELS[mc])
    p <- p[, c("target_gene", "cell_barcode", "observed", MODELS[mc]), with = FALSE]
    setorder(p, target_gene, cell_barcode)
    out <- file.path(OUT_DIR, ds, sprintf("%s_%s.csv.gz", ds, SETS$label[i]))
    fwrite(p, out)
    message(sprintf("%s %s: %d genes, %d cells, %d rows, models %s, %.1f MB", ds, SETS$label[i], uniqueN(p$target_gene),
                    uniqueN(p$cell_barcode), nrow(p), paste(MODELS[mc], collapse = ", "), file.size(out) / 1e6))
    # Genes without any prediction of a model (prediction file not written, or model not estimable)
    miss <- p[, lapply(.SD, function(v) all(is.na(v))), by = target_gene, .SDcols = MODELS[mc]][, lapply(.SD, sum), .SDcols = MODELS[mc]]
    message("  genes without predictions: ", paste(names(miss), unlist(miss), collapse = ", "))
  }
}
