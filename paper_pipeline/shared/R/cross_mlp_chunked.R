#!/usr/bin/env Rscript
# ============================================================================
# Cross-dataset MLP for large (whole-tissue) feature files, in gene chunks
# ============================================================================
# Loads the step-2 features of samples A and B once, then per chunk of
# CHUNK_SIZE genes (genes present in both, sorted):
#   1. writes the chunk's per-gene CSVs for both samples with export_one_gene()
#      of the arm's R/11_export_features_for_pytorch.R under <export-root>/<chunk>
#   2. runs shared/python/mlp_cross_dataset.py A -> B and B -> A on the chunk
#      (--run-label chunk<k>; results in the transfer's MLP output folder)
#   3. checks the chunk: every gene succeeded in both directions and has the
#      same number of shared predictors as the random forest cross run (genes the random
#      forest skipped for a constant source training target must be constant here too)
#   4. if the check passes, deletes the chunk's CSVs and logs them in the audit
#      file; if it fails, stops and keeps them
# Chunks whose genes already have results are skipped. After the last chunk,
# the chunk tables are combined into all_genes_cross_dataset_metrics.csv and
# processing_status.csv (only when every gene of both directions is present).
#
# Usage:
#   Rscript shared/R/cross_mlp_chunked.R --a E7.5_rep2 --b E7.5_rep1 \
#     --features-root .../scRNA_only/data/processed/features_extracted --params pca/k20/hvg1000 \
#     --cross-root .../scRNA_only/results/models/CROSS_DATASET --sub pca/rna_only/mode_refit/HVG \
#     --feature-arm rna_only --export-root .../scRNA_only/data/processed/cross_mlp_chunks \
#     --mlp-module rna_only/python/mlp_model.py --python /path/to/python --audit-log .../audit/file.txt \
#     [--chunk-size 250] [--chunks 1] [--use-cpu] [--rf-sub <random forest path below the transfer; default --sub>]
# ============================================================================

# Repository root from this script's path, and the shared cross-dataset helpers
f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
REPO <- dirname(dirname(dirname(normalizePath(f[1]))))
source(file.path(REPO, "combined", "R", "utils", "cross_dataset_utils.R"))
# Read the options; stop if a required one is missing
opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
for (req in c("a", "b", "features_root", "params", "cross_root", "sub", "feature_arm", "export_root", "mlp_module", "python", "audit_log")) {
  if (is.null(opts[[req]])) stop(sprintf("--%s is required", gsub("_", "-", req)))
}
# Genes per chunk and the fixed MLP settings
CHUNK_SIZE <- parse_int(opts$chunk_size, 250L)
MLP_ARGS <- c("--hidden-dim", "256", "--n-layers", "3", "--dropout", "0.1", "--epochs", "100", "--batch-size", "256",
              "--lr", "0.001", "--weight-decay", "0.0001", "--patience", "10", "--seed", "123")
# Sample names and the MLP output folder of a transfer
A <- opts$a; B <- opts$b
pair_dir <- function(s, t) file.path(opts$cross_root, "MLP", paste0(s, "_to_", t), opts$sub)
# Random forest results path below the transfer (--rf-sub; default: --sub)
RF_SUB <- opts$rf_sub %||% opts$sub
rf_file <- function(s, t) file.path(opts$cross_root, "LINEAR_AND_TREE_BASED", paste0(s, "_to_", t), RF_SUB, "all_genes_cross_dataset_metrics.csv")

# Export functions taken from the arm's 11_export_features_for_pytorch.R (only these definitions are evaluated)
export_src <- file.path(REPO, dirname(dirname(opts$mlp_module)), "R", "11_export_features_for_pytorch.R")
helpers <- c("build_feature_metadata", "write_split_csv", "remove_target_predictor", "export_one_gene")
# Peak helpers of the ATAC-only and RNA + ATAC export scripts (evaluated when defined there)
peak_helpers <- c("parse_peak_coords", "get_target_metadata_value", "add_target_tss_metadata")
defined <- character(0)
for (e in parse(export_src)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% c(helpers, peak_helpers)) {
    eval(e, globalenv()); defined <- c(defined, as.character(e[[2]]))
  }
}
if (!all(helpers %in% defined)) stop("Export functions not found in ", export_src)
cat("Export functions from", export_src, ":", paste(defined, collapse = ", "), "\n")

# Load the features of both samples
t0 <- Sys.time()
fa <- load_gene_features(file.path(opts$features_root, A, opts$params), "HVG")
fb <- load_gene_features(file.path(opts$features_root, B, opts$params), "HVG")
# Shared genes, split into chunks; run all chunks or the given ones
genes <- sort(intersect(names(fa), names(fb)))
chunks <- split(genes, ceiling(seq_along(genes) / CHUNK_SIZE))
run <- if (is.null(opts$chunks)) seq_along(chunks) else as.integer(strsplit(opts$chunks, ",")[[1]])
# Print the gene and chunk counts and the load time
cat(sprintf("%s <-> %s: %d genes in %d chunks of %d; running chunk(s) %s; loaded in %.0f min\n", A, B, length(genes),
            length(chunks), CHUNK_SIZE, paste(run, collapse = ","), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# Shared predictor count per gene in the random forest cross run, per direction
rf_n <- lapply(list(AB = rf_file(A, B), BA = rf_file(B, A)), function(x) {
  r <- utils::read.csv(x); r <- r[r$Model == "RandomForest" & r$Split == "SourceTest", ]; setNames(r$N_Common_Features, r$Gene)
})
# Genes the random forest skipped because the source training target is constant (left out of Figure 5 for every model)
rf_zero <- lapply(list(AB = rf_file(A, B), BA = rf_file(B, A)), function(x) {
  s <- utils::read.csv(file.path(dirname(x), "processing_status.csv"))
  s$Gene[s$Status == "failed" & grepl("Zero variance in source training labels", s$Error)]
})

# Process each chunk
for (k in run) {
  label <- paste0("chunk", k); g <- chunks[[k]]
  # Skip the chunk if both directions already have results
  if (all(file.exists(file.path(pair_dir(A, B), g))) && all(file.exists(file.path(pair_dir(B, A), g)))) {
    cat(label, ": results present, skipped\n"); next
  }
  # Export folder of this chunk; stop if it already exists
  tk <- Sys.time()
  ex <- file.path(opts$export_root, paste0(A, "_vs_", B), label)
  if (dir.exists(ex)) stop(ex, " exists; check and remove it before rerunning")
  # Write the per-gene CSVs of both samples
  for (gene in g) { export_one_gene(fa[[gene]], gene, file.path(ex, A, gene)); export_one_gene(fb[[gene]], gene, file.path(ex, B, gene)) }
  # Print the export size and time
  size <- system2("du", c("-sh", ex), stdout = TRUE)
  cat(sprintf("%s: %d genes exported (%s) in %.0f min\n", label, length(g), sub("\t.*", "", size),
              as.numeric(difftime(Sys.time(), tk, units = "mins"))))
  # Run the MLP in both directions on this chunk; stop on failure
  for (d in list(c(A, B), c(B, A))) {
    args <- c("-u", file.path(REPO, "shared", "python", "mlp_cross_dataset.py"), "--mlp-module", file.path(REPO, opts$mlp_module),
              "--source-dir", file.path(ex, d[1]), "--external-dir", file.path(ex, d[2]), "--output-dir", pair_dir(d[1], d[2]),
              "--train-dataset", d[1], "--test-dataset", d[2], "--feature-arm", opts$feature_arm, "--gene-set", "HVG",
              "--external-splits", "test", "--genes", paste(g, collapse = ","), "--run-label", label, MLP_ARGS,
              if (isTRUE(opts$use_cpu)) "--use-cpu")
    if (system2(opts$python, args) != 0) stop(sprintf("%s: MLP %s -> %s failed; exports kept in %s", label, d[1], d[2], ex))
  }
  # Check: every gene succeeded in both directions, same shared predictors as the random forest
  # Check both directions
  ok <- TRUE
  for (dd in list(list(A, B, "AB"), list(B, A, "BA"))) {
    # Status and metrics tables of this chunk
    st <- utils::read.csv(file.path(pair_dir(dd[[1]], dd[[2]]), paste0("processing_status_", label, ".csv")))
    all_m <- utils::read.csv(file.path(pair_dir(dd[[1]], dd[[2]]), paste0("all_genes_cross_dataset_metrics_", label, ".csv")))
    # Source test rows
    m <- all_m[all_m$Split == "SourceTest", ]
    # Genes with a constant source training target: no random forest result; their training target must be constant here too (R2 undefined)
    zero <- intersect(m$Gene, rf_zero[[dd[[3]]]])
    zero_ok <- all(!is.finite(all_m$R2[all_m$Split == "SourceTrain" & all_m$Gene %in% zero]))
    if (length(zero)) cat(sprintf("%s %s -> %s: constant source training target (skipped by RF): %s; constant here too: %s\n",
                                  label, dd[[1]], dd[[2]], paste(zero, collapse = ", "), zero_ok))
    # Genes compared with the random forest predictor counts
    mc <- m[!m$Gene %in% zero, ]
    same <- nrow(m) == length(g) && zero_ok && all(mc$N_Common_Features == rf_n[[dd[[3]]]][mc$Gene])
    # Print success count, predictor check and median within- and cross-sample Spearman
    cat(sprintf("%s %s -> %s: %d/%d success, same predictors as RF: %s, within %.3f other %.3f\n", label, dd[[1]], dd[[2]],
                sum(st$Status == "success"), length(g), same, median(m$Spearman, na.rm = TRUE),
                median(all_m$Spearman[all_m$Split == "ExternalTest"], na.rm = TRUE)))
    ok <- ok && sum(st$Status == "success") == length(g) && isTRUE(same)
  }
  # Stop and keep the exports if a check failed
  if (!ok) stop(sprintf("%s: check failed; exports kept in %s", label, ex))
  # Delete the exports and log the deletion in the audit file
  unlink(ex, recursive = TRUE)
  cat(sprintf("%s\t%s\t%s\treason: cross MLP chunk CSVs; both directions checked (all genes, same predictors as RF)\n",
              format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), sub("\t.*", "", size), ex), file = opts$audit_log, append = TRUE)
  # Print the chunk time
  cat(sprintf("%s done in %.0f min; exports deleted\n", label, as.numeric(difftime(Sys.time(), tk, units = "mins"))))
}

# Combine the chunk tables once every gene of both directions has results
for (d in list(c(A, B), c(B, A))) {
  # Skip a direction until every gene is done or when the combined table exists
  od <- pair_dir(d[1], d[2])
  if (!all(file.exists(file.path(od, genes)))) { cat(d[1], "->", d[2], ": not all genes done yet, tables not combined\n"); next }
  if (file.exists(file.path(od, "all_genes_cross_dataset_metrics.csv"))) { cat(d[1], "->", d[2], ": combined table exists\n"); next }
  # Stack the chunk tables and save the combined metrics and status
  m <- do.call(rbind, lapply(Sys.glob(file.path(od, "all_genes_cross_dataset_metrics_chunk*.csv")), utils::read.csv))
  st <- do.call(rbind, lapply(Sys.glob(file.path(od, "processing_status_chunk*.csv")), utils::read.csv))
  utils::write.csv(m, file.path(od, "all_genes_cross_dataset_metrics.csv"), row.names = FALSE)
  utils::write.csv(st, file.path(od, "processing_status.csv"), row.names = FALSE)
  cat(d[1], "->", d[2], ": combined", length(unique(m$Gene)), "genes\n")
}
# Print the total time
cat(sprintf("Finished in %.1f h\n", as.numeric(difftime(Sys.time(), t0, units = "hours"))))
