# Statistics of the main benchmark (29 populations, 1,000-target runs, called peaks, default parameters), for the
# Methods' Statistical analyses and Supplementary Tables S3 and S4 (built by 21_ and 22_ from these tables). Comparisons of feature sets per gene
# (same genes and test cells):
#   RNA + ATAC - RNA only, and RNA only - ATAC only, for every model
# Outputs (tables/supplementary/stats/, or $STATS_OUT):
#   stats_per_population.csv  per population, model and comparison: n genes, median difference with a 95% bootstrap
#                             interval over genes (B_BOOT resamples), two-sided Wilcoxon signed-rank P, and the
#                             Benjamini-Hochberg FDR across the populations of a level (per model and comparison)
#   stats_mixed_models.csv    per level, model and comparison: mean per-gene difference from a linear mixed model with
#                             random intercepts for sample (and population within sample at the cell-type level), its
#                             95% interval and two-sided P (nlme::lme; t test on samples - 1 degrees of freedom)
#   stats_model_ranking.csv   per level and feature set: models ranked within each population by median test Spearman
#                             (rank 1 = highest), the ranks of a sample's populations averaged and re-ranked so that
#                             samples are the blocks (whole tissues: one population per sample); average rank over samples with a 95%
#                             bootstrap interval over samples, Friedman test across samples, and the Nemenyi critical
#                             difference (alpha 0.05); models within one critical difference of the best are not distinguishable
#   stats_tissue_vs_celltype_same_cells.csv  per feature set and cell type (random forest): the whole-tissue model minus
#                             the cell-type model, per gene on the same genes and test cells, both scored against the cell
#                             type's target (common target); median with a 95% bootstrap interval over genes, two-sided
#                             Wilcoxon signed-rank P and the Benjamini-Hochberg FDR across the cell types of a feature set
#                             (input: tables/supplementary/same_cells_common_target/same_cells_common_target_per_gene.csv, 02_main_benchmark/13_same_cells_common_target.R)
# Usage: Rscript 02_main_benchmark/19_stats_feature_sets.R [population]
#        (a population runs only its per-population table, written to $STATS_OUT, which is then required)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(nlme) })

# Optional single population; bootstrap resamples and seed; 1,000-target results folder
ONLY <- commandArgs(TRUE)[1]
B_BOOT <- 2000
SEED <- 2025
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
# Output folder and the four tables; stop if any exists
OUT <- Sys.getenv("STATS_OUT", unset = if (is.na(ONLY)) file.path(FIG_ROOT, "tables", "supplementary", "stats") else NA)
if (is.na(OUT)) stop("a single-population run needs STATS_OUT")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUTS <- file.path(OUT, c("stats_per_population.csv", "stats_mixed_models.csv", "stats_model_ranking.csv",
                         "stats_tissue_vs_celltype_same_cells.csv"))
for (f in OUTS) if (file.exists(f)) stop(f, " exists; move it before rerunning")

# 1. Per-gene test Spearman of every population, feature set and model (constant predictions count as 0, load_test_metrics)
# The 29 populations with their sample, tissue and level (one population if given)
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Population = Dataset, Sample = as.character(Parent), Tissue = as.character(Tissue),
                                             Level = as.character(Level))]
if (!is.na(ONLY)) pops <- pops[Population == ONLY]
# Arm folder name = feature-set label
sets <- c(rna = "RNA only", atac = "ATAC only", combined = "RNA + ATAC")
# Finite per-gene scores of all three arms, with sample, tissue and level
m <- rbindlist(lapply(names(sets), function(a)
  as.data.table(load_test_metrics(a, root = T1000_ROOT, datasets = pops$Population))[, .(Population = Dataset, Model, Gene, Spearman)][
    , Set := sets[[a]]]))
m <- merge(m[is.finite(Spearman)], pops, by = "Population")
message(nrow(m), " gene scores; models: ", paste(sort(unique(m$Model)), collapse = ", "))

# Per-gene differences between two feature sets, on genes scored in both
COMPARISONS <- list(`RNA + ATAC - RNA only` = c("RNA + ATAC", "RNA only"), `RNA only - ATAC only` = c("RNA only", "ATAC only"))
diffs <- rbindlist(lapply(names(COMPARISONS), function(cmp) {
  # One column per feature set; genes with both scores; first minus second
  w <- dcast(m[Set %in% COMPARISONS[[cmp]]], Population + Sample + Tissue + Level + Model + Gene ~ Set, value.var = "Spearman")
  w <- w[is.finite(get(COMPARISONS[[cmp]][1])) & is.finite(get(COMPARISONS[[cmp]][2]))]
  w[, .(Population, Sample, Tissue, Level, Model, Gene, Comparison = cmp, Diff = get(COMPARISONS[[cmp]][1]) - get(COMPARISONS[[cmp]][2]))]
}))

# 2. Per population: median difference, bootstrap interval over genes, Wilcoxon signed-rank P, BH across populations
set.seed(SEED)
# 95% percentile bootstrap interval of the median
boot_median <- function(x) { b <- replicate(B_BOOT, median(sample(x, replace = TRUE))); quantile(b, c(0.025, 0.975), names = FALSE) }
per_pop <- diffs[, {
  ci <- boot_median(Diff)
  # Genes, median and interval, shares changed by at least 0.05 either way, Wilcoxon P (NA if all differences are 0)
  .(Genes = .N, Median_diff = median(Diff), CI_low = ci[1], CI_high = ci[2],
    Share_improved = mean(Diff >= 0.05), Share_reduced = mean(Diff <= -0.05),
    P_wilcoxon = if (any(Diff != 0)) wilcox.test(Diff, mu = 0, alternative = "two.sided", exact = FALSE)$p.value else NA_real_)
}, by = .(Comparison, Model, Level, Tissue, Population)]
# BH across the populations of a level, per comparison and model
per_pop[, FDR_BH := p.adjust(P_wilcoxon, method = "BH"), by = .(Comparison, Model, Level)]
# Table saved; random forest rows in the log; a single-population run stops here
fwrite(per_pop, OUTS[1])
print(per_pop[Model == "RandomForest", lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
if (!is.na(ONLY)) { message("Single-population run: per-population table only"); quit(save = "no") }

# 3. Mixed models: mean per-gene difference, random intercepts for sample (tissues) or population within sample (cell types)
mixed <- diffs[, {
  # Intercept-only model of the differences: sample intercepts for tissues, population within sample for cell types
  d <- .SD
  fit <- if (Level[1] == "Tissue") lme(Diff ~ 1, random = ~ 1 | Sample, data = d, method = "REML")
         else lme(Diff ~ 1, random = ~ 1 | Sample / Population, data = d, method = "REML")
  # Interval and P on samples - 1 degrees of freedom (the samples are the independent units)
  tt <- summary(fit)$tTable; est <- tt[1, "Value"]; se <- tt[1, "Std.Error"]; df <- uniqueN(d$Sample) - 1
  .(Genes = nrow(d), Populations = uniqueN(d$Population), Samples = uniqueN(d$Sample),
    Estimate = est, SE = se, CI_low = est - qt(0.975, df) * se, CI_high = est + qt(0.975, df) * se, DF = df,
    P = 2 * pt(-abs(est / se), df))
}, by = .(Comparison, Model, Level)]
# Table saved and printed
fwrite(mixed, OUTS[2])
print(mixed[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])

# 4. Model ranking per level and feature set, samples as the blocks: Friedman test and Nemenyi critical difference
# Median test Spearman per population and model
med <- m[, .(Median = median(Spearman)), by = .(Level, Set, Sample, Population, Model)]
ranking <- med[, {
  # Populations x models matrix (populations with every model); k models
  w <- dcast(.SD, Sample + Population ~ Model, value.var = "Median"); w <- w[complete.cases(w)]
  x <- as.matrix(w[, -(1:2)]); k <- ncol(x)
  # Ranks within each population (1 = highest median test Spearman)
  r <- t(apply(-x, 1, rank, ties.method = "average"))
  # Average rank of each sample's populations, re-ranked within the sample: one complete ranking per sample
  rs <- t(apply(rowsum(r, w$Sample) / as.vector(table(w$Sample)[sort(unique(w$Sample))]), 1, rank, ties.method = "average"))
  # Nemenyi critical difference for k models over n samples; average rank per model
  n <- nrow(rs)
  cd <- qtukey(0.95, k, Inf) / sqrt(2) * sqrt(k * (k + 1) / (6 * n))
  avg <- colMeans(rs)
  # Bootstrap interval of the average rank over samples
  boot <- replicate(B_BOOT, colMeans(rs[sample(n, replace = TRUE), , drop = FALSE]))
  # One row per model: average rank and interval, Friedman P, critical difference, and whether within it of the best
  .(Model = names(avg), Average_rank = avg, Rank_CI_low = apply(boot, 1, quantile, 0.025),
    Rank_CI_high = apply(boot, 1, quantile, 0.975), Populations = nrow(w), Samples = n,
    Friedman_P = friedman.test(rs)$p.value, Nemenyi_CD = cd, Within_CD_of_best = avg - min(avg) <= cd)
}, by = .(Level, Set)][order(Level, Set, Average_rank)]
# Table saved and printed
fwrite(ranking, OUTS[3])
print(ranking[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])

# 5. Whole-tissue model minus the cell-type model on the cell type's test cells, both against the cell-type target
#    (random forest, same genes and test cells)
# Per-gene table of 13_same_cells_common_target.R; difference = whole-tissue model - cell-type model
same <- fread(file.path(FIG_ROOT, "tables", "supplementary", "same_cells_common_target", "same_cells_common_target_per_gene.csv"))[
  Study == "Internal" & is.finite(Tissue_on_celltype_target) & is.finite(Cell_type),
  .(Set, Tissue = Sample, Population = Context, Label, Gene, Diff = Tissue_on_celltype_target - Cell_type)]
# Per feature set and cell type: median, bootstrap interval, Wilcoxon P
same_cells <- same[, {
  ci <- boot_median(Diff)
  .(Genes = .N, Median_diff = median(Diff), CI_low = ci[1], CI_high = ci[2],
    P_wilcoxon = if (any(Diff != 0)) wilcox.test(Diff, mu = 0, alternative = "two.sided", exact = FALSE)$p.value else NA_real_)
}, by = .(Set, Tissue, Population, Label)]
# BH across the cell types of a feature set; table saved; counts of significant cell types per direction in the log
same_cells[, FDR_BH := p.adjust(P_wilcoxon, method = "BH"), by = Set]
fwrite(same_cells, OUTS[4])
print(same_cells[, .(Cell_types = .N, Tissue_higher_FDR = sum(Median_diff > 0 & FDR_BH < 0.05),
                     Cell_type_higher_FDR = sum(Median_diff < 0 & FDR_BH < 0.05)), by = Set])
message("Done")
