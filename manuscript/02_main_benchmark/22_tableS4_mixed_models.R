# Supplementary Table S4: linear mixed-model comparisons of feature sets per model and level, from the tables of
# 02_main_benchmark/19_stats_feature_sets.R (RNA-only - ATAC-only; RNA + ATAC - RNA-only) and 02_main_benchmark/20_stats_peaks_vs_bins.R
# (ATAC-only peaks - bins). Estimate = mean per-gene difference in test Spearman on the same genes and test cells.
# Inputs: tables/supplementary/stats/stats_mixed_models.csv, stats_peaks_vs_bins_mixed_models.csv
# Outputs: tables/supplementary/final/Supplementary_Table_S4_mixed_models.csv (and Supplementary_Table_mixed_models.xlsx
#          with a notes sheet when openxlsx is installed)
# Usage: Rscript 02_main_benchmark/22_tableS4_mixed_models.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Input (stats) and output (final) folders
STATS <- file.path(FIG_ROOT, "tables", "supplementary", "stats")
OUT_DIR <- file.path(FIG_ROOT, "tables", "supplementary", "final")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Comparison labels, in the order the Results cite them
LABELS <- c("RNA only - ATAC only" = "RNA-only minus ATAC-only (peaks)",
            "Peaks - bins" = "ATAC-only: peaks minus 500-bp bins",
            "RNA + ATAC - RNA only" = "RNA + ATAC (peaks) minus RNA-only")
# Model display names, in table order
MODELS <- c(RandomForest = "Random Forest", MLP = "MLP", XGBoost = "XGBoost", ResNet = "ResNet", Ridge = "Ridge",
            Lasso = "Lasso", ElasticNet = "Elastic Net", OLS = "OLS")

# Feature-set and peaks-vs-bins mixed-model tables stacked
fs <- fread(file.path(STATS, "stats_mixed_models.csv"))
pb <- fread(file.path(STATS, "stats_peaks_vs_bins_mixed_models.csv"))[, Comparison := "Peaks - bins"]
d <- rbind(fs, pb, use.names = TRUE)
# Labels and order: comparison, level (whole tissues first), model
d[, `:=`(Comparison = factor(LABELS[Comparison], levels = LABELS),
         Level = factor(fifelse(Level == "Tissue", "Whole tissue", "Cell type"), levels = c("Whole tissue", "Cell type")),
         Model = factor(MODELS[Model], levels = MODELS))]
setorder(d, Comparison, Level, Model)
# Rounded values for the table (estimates 4 decimals, P 3 significant digits)
out <- d[, .(Comparison, Level, Model, `Target genes` = Genes, Populations, Samples,
             `Mean difference` = round(Estimate, 4), SE = round(SE, 4),
             `95% CI low` = round(CI_low, 4), `95% CI high` = round(CI_high, 4), DF, P = signif(P, 3))]
# CSV with P as text
fwrite(out[, P := formatC(P, digits = 3, format = "g")], file.path(OUT_DIR, "Supplementary_Table_S4_mixed_models.csv"), scipen = 50)

# Notes sheet text; Excel workbook (table + notes) written when openxlsx is installed
NOTES <- c("Linear mixed models of the per-gene difference in test Spearman correlation between two feature sets, on the same target genes and test cells.",
           "Random intercepts for sample, and for population within sample at the cell-type level; P from a two-sided t test on samples - 1 degrees of freedom.",
           "Mean difference > 0: the first feature set of the comparison predicts better.",
           "Target genes: gene-population pairs with both feature sets evaluated; Populations: whole tissues or cell types; Samples: biological samples.")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Mixed models"); openxlsx::writeData(wb, "Mixed models", out)
  openxlsx::addWorksheet(wb, "Notes"); openxlsx::writeData(wb, "Notes", data.table(Notes = NOTES))
  openxlsx::saveWorkbook(wb, file.path(OUT_DIR, "Supplementary_Table_mixed_models.xlsx"), overwrite = TRUE)
} else message("openxlsx not installed: CSV only")
print(out)
message("Done")
