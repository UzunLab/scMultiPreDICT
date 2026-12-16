# Gene sets of the third SHAP round (decided 2026-11-13): RNA-only random forest SHAP for every target of every internal
# context (every gene with an RNA-only random forest test result, as the pool of 04_shap_gene_sets.R), for the CollecTRI ROC (07_collectri_roc.R).
# The to-run list holds the targets without an RNA-only SHAP result yet (finished results are reused); whole tissues
# are split into chunks of CHUNK genes, so each chunk's subset feature file stays the size of the second round's.
# Outputs: tables/targets1000_preliminary/shap_genes_v3/rna_all/<context>.txt (all targets), <context>_to_run.txt,
#          whole tissues also <context>_to_run_chunk<i>.txt; shap_gene_sets_v3.csv (every gene with its to-run flag)
# Usage: Rscript 04_feature_importance/04b_shap_gene_sets_all_targets.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

CHUNK <- 500
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
OUT <- file.path(FIG_ROOT, "tables", "targets1000_preliminary", "shap_genes_v3", "rna_all")
if (dir.exists(OUT)) stop(OUT, " exists; move it before rebuilding")
dir.create(OUT, recursive = TRUE)
TISSUES <- INTERNAL_CONTEXTS$Dataset[INTERNAL_CONTEXTS$Level == "Tissue"]

# Genes with an RNA-only SHAP result in a context
done <- function(ctx) basename(dirname(Sys.glob(file.path(T1000, "scRNA_only/results/shap_analysis", ctx, "pca/k20/hvg1000",
                                                          "RandomForest/HVG/*/shap_feature_importance.csv"))))
# Targets: genes with an RNA-only random forest test result
rf <- as.data.table(load_test_metrics("rna", root = T1000, datasets = INTERNAL_CONTEXTS$Dataset))[
  Model == "RandomForest" & is.finite(Spearman), .(Context = Dataset, Gene = as.character(Gene))]
rows <- unique(rf)[, To_run := !Gene %in% done(Context[1]), by = Context]
for (ctx in unique(rows$Context)) {
  genes <- sort(rows[Context == ctx, Gene]); run <- sort(rows[Context == ctx & To_run == TRUE, Gene])
  writeLines(genes, file.path(OUT, paste0(ctx, ".txt")))
  writeLines(run, file.path(OUT, paste0(ctx, "_to_run.txt")))
  if (ctx %in% TISSUES && length(run)) {
    ch <- split(run, ceiling(seq_along(run) / CHUNK))
    for (i in seq_along(ch)) writeLines(ch[[i]], file.path(OUT, sprintf("%s_to_run_chunk%d.txt", ctx, i)))
  }
}
fwrite(rows, file.path(dirname(OUT), "shap_gene_sets_v3.csv"))
print(rows[, .(Targets = .N, Done = sum(!To_run), To_run = sum(To_run)), by = Context][order(Context)], nrows = 100)
cat("Total to run:", sum(rows$To_run), "\n")
