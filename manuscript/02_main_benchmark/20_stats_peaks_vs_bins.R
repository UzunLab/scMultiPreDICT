# Statistics of peaks - bins (ATAC only, 1,000-target runs, default parameters), with the methods of
# 02_main_benchmark/19_stats_feature_sets.R. Per gene: test Spearman with called peaks minus test Spearman with 500 bp bins (whole
# lung: bins with the LSI on the ~200,000 most accessible bins, as in Figure 3), same genes and test cells.
# Outputs (tables/supplementary/stats/, or $STATS_OUT):
#   stats_peaks_vs_bins_per_population.csv  per population and model: n genes, median difference with a 95% bootstrap
#                                           interval over genes (B_BOOT resamples), share of genes with peaks higher,
#                                           two-sided Wilcoxon signed-rank P, Benjamini-Hochberg FDR across the
#                                           populations of a level (per model)
#   stats_peaks_vs_bins_mixed_models.csv    per level and model: mean per-gene difference from a linear mixed model with
#                                           random intercepts for sample (and population within sample at the cell-type
#                                           level), 95% interval and two-sided P (t test on samples - 1 degrees of freedom)
# Usage: Rscript 02_main_benchmark/20_stats_peaks_vs_bins.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(nlme) })

# Bootstrap resamples and seed; 1,000-target results folder
B_BOOT <- 2000
SEED <- 2025
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
# Output folder and the two tables; stop if either exists
OUT <- Sys.getenv("STATS_OUT", unset = file.path(FIG_ROOT, "tables", "supplementary", "stats"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUTS <- file.path(OUT, c("stats_peaks_vs_bins_per_population.csv", "stats_peaks_vs_bins_mixed_models.csv"))
for (f in OUTS) if (file.exists(f)) stop(f, " exists; move it before rerunning")

# The 29 populations with their sample, tissue and level
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Population = Dataset, Sample = as.character(Parent), Tissue = as.character(Tissue),
                                             Level = as.character(Level))]
# Per-gene ATAC-only test Spearman of one approach (constant predictions count as 0, load_test_metrics)
load_set <- function(approach, datasets, label) {
  as.data.table(load_test_metrics("atac", root = T1000_ROOT, datasets = datasets, approach = approach))[
    , .(Population = Dataset, Model, Gene, Spearman, Approach = label)]
}
# Peaks for all populations; bins for all but the whole lung, which uses the top-200k bins run
m <- rbind(load_set("peak_approach", pops$Population, "Peaks"),
           load_set("bins_500bp_genomewide", setdiff(pops$Population, "HUMAN_LUNG_All"), "Bins"),
           load_set("bins_500bp_genomewide_top200k", "HUMAN_LUNG_All", "Bins"))
# Per-gene difference on genes scored with both approaches
w <- dcast(m[is.finite(Spearman)], Population + Model + Gene ~ Approach, value.var = "Spearman")
diffs <- merge(w[is.finite(Peaks) & is.finite(Bins), .(Population, Model, Gene, Diff = Peaks - Bins)], pops, by = "Population")
message(nrow(diffs), " gene differences; populations with both approaches: ", uniqueN(diffs$Population))

# Per population: median difference, bootstrap interval over genes, Wilcoxon signed-rank P, BH across populations
set.seed(SEED)
# 95% percentile bootstrap interval of the median
boot_median <- function(x) { b <- replicate(B_BOOT, median(sample(x, replace = TRUE))); quantile(b, c(0.025, 0.975), names = FALSE) }
per_pop <- diffs[, {
  ci <- boot_median(Diff)
  # Genes, median and interval, share with peaks higher, Wilcoxon P (NA if all differences are 0)
  .(Genes = .N, Median_diff = median(Diff), CI_low = ci[1], CI_high = ci[2], Share_peaks_higher = mean(Diff > 0),
    P_wilcoxon = if (any(Diff != 0)) wilcox.test(Diff, mu = 0, alternative = "two.sided", exact = FALSE)$p.value else NA_real_)
}, by = .(Model, Level, Tissue, Population)]
# BH across the populations of a level, per model; table saved
per_pop[, FDR_BH := p.adjust(P_wilcoxon, method = "BH"), by = .(Model, Level)]
fwrite(per_pop, OUTS[1])

# Mixed models: mean per-gene difference, random intercepts for sample (tissues) or population within sample (cell types)
mixed <- diffs[, {
  # Intercept-only model of the differences
  d <- .SD
  fit <- if (Level[1] == "Tissue") lme(Diff ~ 1, random = ~ 1 | Sample, data = d, method = "REML")
         else lme(Diff ~ 1, random = ~ 1 | Sample / Population, data = d, method = "REML")
  # Interval and P on samples - 1 degrees of freedom (the samples are the independent units)
  tt <- summary(fit)$tTable; est <- tt[1, "Value"]; se <- tt[1, "Std.Error"]; df <- uniqueN(d$Sample) - 1
  .(Genes = nrow(d), Populations = uniqueN(d$Population), Samples = uniqueN(d$Sample),
    Estimate = est, SE = se, CI_low = est - qt(0.975, df) * se, CI_high = est + qt(0.975, df) * se, DF = df,
    P = 2 * pt(-abs(est / se), df))
}, by = .(Model, Level)]
fwrite(mixed, OUTS[2])

# Log: random forest per population, counts of significant populations per direction, mixed models
print(per_pop[Model == "RandomForest", lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
print(per_pop[, .(Populations = .N, Peaks_higher_FDR = sum(Median_diff > 0 & FDR_BH < 0.05),
                  Bins_higher_FDR = sum(Median_diff < 0 & FDR_BH < 0.05)), by = .(Model, Level)])
print(mixed[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
message("Done")
