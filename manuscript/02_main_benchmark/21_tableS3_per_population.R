# Supplementary Table S3: per-population comparisons of feature sets per model, from the tables of
# 02_main_benchmark/19_stats_feature_sets.R (RNA-only - ATAC-only; RNA + ATAC - RNA-only) and 02_main_benchmark/20_stats_peaks_vs_bins.R
# (ATAC-only peaks - bins). Per gene: test Spearman of the first feature set minus the second, same genes and test cells.
# Inputs: tables/supplementary/stats/stats_per_population.csv, stats_peaks_vs_bins_per_population.csv
# Outputs: tables/supplementary/final/Supplementary_Table_S3_per_population.csv
# Usage: Rscript 02_main_benchmark/21_tableS3_per_population.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Input (stats) and output (final) folders
STATS <- file.path(FIG_ROOT, "tables", "supplementary", "stats")
OUT_DIR <- file.path(FIG_ROOT, "tables", "supplementary", "final")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Comparison labels in the order of the Results; model order as in Supplementary Table S4 (mixed models)
LABELS <- c("RNA only - ATAC only" = "RNA-only minus ATAC-only (peaks)",
            "Peaks - bins" = "ATAC-only: peaks minus 500-bp bins",
            "RNA + ATAC - RNA only" = "RNA + ATAC (peaks) minus RNA-only")
MODELS <- c(RandomForest = "Random Forest", MLP = "MLP", XGBoost = "XGBoost", ResNet = "ResNet", Ridge = "Ridge",
            Lasso = "Lasso", ElasticNet = "Elastic Net", OLS = "OLS")
# Population labels and order (tissues in INTERNAL_TISSUES order, whole tissue first, then its cell types)
ctx <- as.data.table(INTERNAL_CONTEXTS)[, Order := .I]

# Feature-set and peaks-vs-bins tables stacked (columns missing in one are NA)
fs <- fread(file.path(STATS, "stats_per_population.csv"))
pb <- fread(file.path(STATS, "stats_peaks_vs_bins_per_population.csv"))[, Comparison := "Peaks - bins"]
d <- rbind(fs, pb, use.names = TRUE, fill = TRUE)
# Population display label and order; stop if a population has no label
d <- merge(d, ctx[, .(Population = Dataset, Label, Order)], by = "Population", all.x = TRUE)
stopifnot(!anyNA(d$Label))
# Display names for comparison, level and model; rows sorted by comparison, model, population
d[, `:=`(Comparison = factor(LABELS[Comparison], levels = LABELS),
         Level = fifelse(Level == "Tissue", "Whole tissue", "Cell type"),
         Model = factor(MODELS[Model], levels = MODELS))]
setorder(d, Comparison, Model, Order)
# Rounded values (differences and shares 4 decimals, P and FDR 3 significant digits); shares not computed for a
# comparison are left empty
out <- d[, .(Comparison, Model, Tissue, Level, Population = Label, `Target genes` = Genes,
             `Median difference` = round(Median_diff, 4), `95% CI low` = round(CI_low, 4), `95% CI high` = round(CI_high, 4),
             `Share of genes >= +0.05` = round(Share_improved, 4), `Share of genes <= -0.05` = round(Share_reduced, 4),
             `Share of genes > 0` = round(Share_peaks_higher, 4),
             `P (Wilcoxon)` = signif(P_wilcoxon, 3), FDR = signif(FDR_BH, 3))]
print(out[, .N, by = .(Comparison, Model)])
# P values below the double-precision limit written as "< 1e-300" instead of 0
fmt_p <- function(p) fifelse(p == 0, "< 1e-300", formatC(p, digits = 3, format = "g"))
# P and FDR written as text, then FDR turned back to numbers for the check below
fwrite(out[, `:=`(`P (Wilcoxon)` = fmt_p(`P (Wilcoxon)`), FDR_text = fmt_p(FDR))][, FDR := NULL][, FDR := FDR_text][, FDR_text := NULL],
       file.path(OUT_DIR, "Supplementary_Table_S3_per_population.csv"), scipen = 50)
out[, FDR := as.numeric(sub("< 1e-300", "0", FDR))]
# Checks quoted in the Results: populations with FDR < 0.05 per comparison, level and direction (Random Forest)
print(out[Model == "Random Forest", .(Populations = .N, First_higher_FDR = sum(`Median difference` > 0 & FDR < 0.05),
                                     Second_higher_FDR = sum(`Median difference` < 0 & FDR < 0.05)), by = .(Comparison, Level)])
message("Done")
