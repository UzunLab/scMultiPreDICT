# Gene sets of the second SHAP round (decided 2026-11-10), one list per internal context:
#   RNA-only, shared predictors: N_RANDOM targets drawn at random from all of the context's targets (seed SEED), so the
#     shared-predictor analysis represents every target (all targets when the context has fewer)
#   RNA + ATAC: the N_GAIN targets with the largest gain from adding ATAC (random forest test Spearman, RNA + ATAC minus
#     RNA only, same genes and test cells)
#   ATAC-only keeps the first round's top 50 genes by ATAC-only test Spearman (04_feature_importance/03_shap_gene_selection.R)
# For each set, a to-run list holds the genes without a SHAP result in that arm yet (finished results are reused).
# Outputs: tables/targets1000_preliminary/shap_genes_v2/{rna_random500,combined_gain50}/<context>.txt (full sets) and
#          <context>_to_run.txt; shap_gene_sets_v2.csv (every gene with its set, gain and to-run flag)
# Usage: Rscript 04_feature_importance/04_shap_gene_sets.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

N_RANDOM <- 500
N_GAIN <- 50
SEED <- 2025
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
OUT <- file.path(FIG_ROOT, "tables", "targets1000_preliminary", "shap_genes_v2")
PARAMS <- c(rna = "pca/k20/hvg1000", combined = "pca_lsi/k20/w250kb_hvg1000")
ARM_DIR <- c(rna = "scRNA_only", combined = "scRNA_scATAC")

# Genes with a SHAP result in an arm and context
done <- function(arm, ctx) basename(dirname(Sys.glob(file.path(T1000, ARM_DIR[[arm]], "results/shap_analysis", ctx, PARAMS[[arm]],
                                                                 "RandomForest/HVG/*/shap_feature_importance.csv"))))
# Random forest test Spearman per gene of the RNA-only and RNA + ATAC arms
rf <- function(arm) as.data.table(load_test_metrics(arm, root = T1000, datasets = INTERNAL_CONTEXTS$Dataset))[
  Model == "RandomForest" & is.finite(Spearman), .(Dataset, Gene = as.character(Gene), Spearman)]
both <- merge(rf("rna"), rf("combined"), by = c("Dataset", "Gene"), suffixes = c("_RNA", "_Combined"))[, Gain := Spearman_Combined - Spearman_RNA]

rows <- rbindlist(lapply(INTERNAL_CONTEXTS$Dataset, function(ctx) {
  d <- both[Dataset == ctx]
  if (!nrow(d)) return(NULL)
  set.seed(SEED)
  random <- if (nrow(d) > N_RANDOM) sample(sort(d$Gene), N_RANDOM) else d$Gene
  gain <- d[order(-Gain)][seq_len(min(N_GAIN, .N)), Gene]
  rbind(data.table(Context = ctx, Set = "rna_random500", Gene = random, To_run = !random %in% done("rna", ctx)),
        data.table(Context = ctx, Set = "combined_gain50", Gene = gain, To_run = !gain %in% done("combined", ctx)))
}))
rows <- merge(rows, both[, .(Context = Dataset, Gene, Spearman_RNA, Spearman_Combined, Gain)], by = c("Context", "Gene"), all.x = TRUE)
for (s in unique(rows$Set)) {
  dir.create(file.path(OUT, s), recursive = TRUE, showWarnings = FALSE)
  for (ctx in unique(rows[Set == s, Context])) {
    writeLines(rows[Set == s & Context == ctx, Gene], file.path(OUT, s, paste0(ctx, ".txt")))
    writeLines(rows[Set == s & Context == ctx & To_run == TRUE, Gene], file.path(OUT, s, paste0(ctx, "_to_run.txt")))
  }
}
fwrite(rows, file.path(OUT, "shap_gene_sets_v2.csv"))
print(dcast(rows[, .(Genes = .N, To_run = sum(To_run)), by = .(Set, Context)], Context ~ Set, value.var = c("Genes", "To_run")))
