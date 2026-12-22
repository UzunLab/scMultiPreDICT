# Bootstrap intervals for the Methods' Statistical analyses, from saved tables (nothing is refitted):
#   stats_correlation_intervals.csv  Spearman correlations of Figures 2 and 3 with a 95% bootstrap interval (resampling
#       the units of each correlation) and the asymptotic two-sided P:
#       Figure 2 cell types (unit: cell type) - random forest median test Spearman (RNA only) against median RNA UMI
#       per cell and against the median share of target variance between subclusters;
#       Figure 3 (unit: gene, per whole tissue) - pooled ATAC-only test Spearman against eta^2
#   stats_auroc_intervals.csv  CollecTRI regulator recovery: pooled AUROC of the SHAP ranking per population with a 95%
#       bootstrap interval resampling target genes
# Inputs: tables/main/fig2_celltype_drivers.csv (02_main_benchmark/04_fig2_rna_only.R),
#         tables/main/fig3_composition_per_gene.csv (02_main_benchmark/17_atac_composition.R),
#         tables/shap/collectri_roc/collectri_roc_pairs.csv.gz (04_feature_importance/07_collectri_roc.R)
# Outputs: tables/supplementary/stats/ (or $STATS_OUT)
# Usage: Rscript 04_feature_importance/19_stats_intervals.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table) })

# Bootstrap resamples for correlations and AUROC; seed
B_BOOT <- 2000
B_AUROC <- 500
SEED <- 2025
# Output folder and the two tables; stop if either exists
OUT <- Sys.getenv("STATS_OUT", unset = file.path(FIG_ROOT, "tables", "supplementary", "stats"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUTS <- file.path(OUT, c("stats_correlation_intervals.csv", "stats_auroc_intervals.csv"))
for (f in OUTS) if (file.exists(f)) stop(f, " exists; move it before rerunning")
# Input tables folder; seed set once
TAB <- file.path(FIG_ROOT, "tables")
set.seed(SEED)

# Spearman correlation of finite pairs: n, rho, 95% percentile bootstrap interval and asymptotic two-sided P
cor_ci <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  b <- replicate(B_BOOT, { i <- sample(n, replace = TRUE); suppressWarnings(cor(x[i], y[i], method = "spearman")) })
  ci <- quantile(b, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  list(N = n, Rho = cor(x, y, method = "spearman"), CI_low = ci[1], CI_high = ci[2],
       P = suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)$p.value))
}
# Figure 2 cell-type medians and Figure 3 per-gene composition table
ct <- fread(file.path(TAB, "main", "fig2_celltype_drivers.csv"))
comp <- fread(file.path(TAB, "main", "fig3_composition_per_gene.csv"))
# Cell types: depth and subcluster variance against RF median; whole tissues: eta^2 against pooled ATAC-only Spearman
cors <- rbind(
  data.table(Figure = "2", Unit = "cell type", Group = "All cell types", X = "Median RNA UMI per cell", Y = "Median test Spearman (RNA only, random forest)",
             as.data.table(cor_ci(ct$Median_UMI_per_cell, ct$Median))),
  data.table(Figure = "2", Unit = "cell type", Group = "All cell types", X = "Median share of target variance between subclusters",
             Y = "Median test Spearman (RNA only, random forest)", as.data.table(cor_ci(ct$Median_between_cluster_share, ct$Median))),
  comp[, c(.(Figure = "3", Unit = "gene", X = "eta^2 (variance between cell types)", Y = "Pooled test Spearman (ATAC only, random forest)"),
           cor_ci(Eta2, Pooled)), by = .(Group = Tissue)])
# Table saved and printed
fwrite(cors, OUTS[1])
print(cors[, .(Figure, Group, X, N, Rho = round(Rho, 3), CI = sprintf("%.3f to %.3f", CI_low, CI_high), P = signif(P, 2))])

# AUROC (Mann-Whitney, ties averaged) of scores s for known pairs y
auroc <- function(s, y) { P <- sum(y); N <- sum(!y); (sum(frank(s, ties.method = "average")[y]) - P * (P + 1) / 2) / (P * N) }
# Scored candidate pairs of every population
pairs <- fread(file.path(TAB, "shap", "collectri_roc", "collectri_roc_pairs.csv.gz"), select = c("Study", "Context", "Target", "Score", "Known"))
# Per population: AUROC and 95% interval from resampling target genes (each keeps all its pairs)
aur <- pairs[, {
  by_t <- split(seq_len(.N), Target); tg <- names(by_t)
  b <- replicate(B_AUROC, { i <- unlist(by_t[sample(tg, replace = TRUE)], use.names = FALSE); auroc(Score[i], Known[i]) })
  ci <- quantile(b, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  .(Targets = length(tg), Positives = sum(Known), AUROC = auroc(Score, Known), CI_low = ci[1], CI_high = ci[2])
}, by = .(Study, Context)]
# Table saved and printed
fwrite(aur, OUTS[2])
print(aur[, .(Study, Context, AUROC = round(AUROC, 3), CI = sprintf("%.3f to %.3f", CI_low, CI_high), Above_half = CI_low > 0.5)])
message("Done")
