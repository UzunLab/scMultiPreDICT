# Gene lists of the ATAC-only SHAP runs on all targets (random forest TreeSHAP), for the Figure 7 analyses: the targets
# of 04b_shap_gene_sets_all_targets.R (every target of every main-analysis population). The to-run list holds the
# targets without an ATAC-only SHAP result yet (the genes of 03_shap_gene_selection.R are reused).
# Input: tables/targets1000_preliminary/shap_genes_v3/shap_gene_sets_v3.csv (04b_shap_gene_sets_all_targets.R)
# Outputs: tables/targets1000_preliminary/shap_genes_v3/atac_all/<context>.txt (all targets), <context>_to_run.txt
#          (gene lists for run_scripts/shap/submit_shap_atac_all.sh); shap_gene_sets_atac_all.csv (every gene with its
#          to-run flag)
# Usage: Rscript 04_feature_importance/04c_shap_gene_sets_atac_all_targets.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Results folder; all-target table of 04b
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
SETS <- file.path(FIG_ROOT, "tables", "targets1000_preliminary", "shap_genes_v3")
# Output folder (stop if it exists)
OUT <- file.path(SETS, "atac_all")
if (dir.exists(OUT)) stop(OUT, " exists; move it before rebuilding")
dir.create(OUT, recursive = TRUE)

# Genes with an ATAC-only SHAP result in a context
done <- function(ctx) basename(dirname(Sys.glob(file.path(T1000, "scATAC_only/results/shap_analysis", ctx, "lsi/k20/w250kb",
                                                          "RandomForest/HVG/*/shap_feature_importance.csv"))))
# Targets: the all-target genes of 04b, one row per population and gene
targets <- unique(fread(file.path(SETS, "shap_gene_sets_v3.csv"))[, .(Context, Gene)])
# Each target flagged if its ATAC-only SHAP result is missing
rows <- targets[, To_run := !Gene %in% done(Context[1]), by = Context]
for (ctx in unique(rows$Context)) {
  # All-target and to-run lists of the population
  writeLines(sort(rows[Context == ctx, Gene]), file.path(OUT, paste0(ctx, ".txt")))
  writeLines(sort(rows[Context == ctx & To_run == TRUE, Gene]), file.path(OUT, paste0(ctx, "_to_run.txt")))
}
# Gene table saved; counts per population and the total to run in the log
fwrite(rows, file.path(SETS, "shap_gene_sets_atac_all.csv"))
print(rows[, .(Targets = .N, Done = sum(!To_run), To_run = sum(To_run)), by = Context][order(Context)], nrows = 100)
cat("Total to run:", sum(rows$To_run), "\n")
