# Whole-tissue versus cell-type models on the same genes and test cells, scored against one common target (table for
# Supplementary Figure S5, drawn by 02_main_benchmark/14_tissue_vs_celltype_same_cells.R). Held-out cells are smoothed
# only with held-out cells of their own population, so the whole-tissue and cell-type prediction files hold different
# smoothed targets for the same cell. Per gene of each cell type (random forest, three feature sets), from the saved
# test predictions matched by cell:
#   Cell_type                    cell-type model against the cell-type target
#   Tissue_own_target            whole-tissue model against the whole-tissue target on the cell type's test cells
#   Tissue_on_celltype_target    whole-tissue model against the cell-type target (common target: cell type)
#   Celltype_on_tissue_target    cell-type model against the whole-tissue target (common target: whole tissue)
#   Target_agreement             Spearman between the two targets over the matched cells
# Summary per feature set and cell type, for each common target and for each model against its own target: whole-tissue
# minus cell-type model per gene, median with a 95% bootstrap interval over genes (B_BOOT), two-sided Wilcoxon
# signed-rank P and the Benjamini-Hochberg FDR across the cell types of a feature set (as
# 02_main_benchmark/19_stats_feature_sets.R)
# Inputs: predictions_test.csv of the cell types and their whole tissues, three arms (main runs)
# Outputs ($SAME_OUT, default tables/supplementary/same_cells_common_target/; the script stops if a file exists):
#   same_cells_common_target_per_gene.csv, same_cells_common_target_summary.csv
# Usage: Rscript 02_main_benchmark/13_same_cells_common_target.R [n_cores] [cell type]
#        (a single cell type needs SAME_OUT, for a dry run)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(parallel) })

# Arguments: cores for the per-gene loop (default 1), one cell type to run alone (default: all)
args <- commandArgs(TRUE)
CORES <- if (length(args) >= 1) as.integer(args[1]) else 1L
ONLY <- if (length(args) >= 2) args[2] else NA_character_
# Bootstrap resamples of the median difference and the random seed
B_BOOT <- 2000
SEED <- 2025
# Output folder (SAME_OUT, required for a single cell type); stop if an output file exists
OUT <- Sys.getenv("SAME_OUT", unset = if (is.na(ONLY)) file.path(FIG_ROOT, "tables", "supplementary", "same_cells_common_target") else NA)
if (is.na(OUT)) stop("a single cell type needs SAME_OUT")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUTS <- file.path(OUT, c("same_cells_common_target_per_gene.csv", "same_cells_common_target_summary.csv"))
for (f in OUTS) if (file.exists(f)) stop(f, " exists; move it before rerunning")
# Feature sets (arm key = display name)
SETS <- c(rna = "RNA only", atac = "ATAC only", combined = "RNA + ATAC")

# Cell types with their whole tissue and the results folder of the main runs
cts <- as.data.table(INTERNAL_CONTEXTS)[Level == "Cell type", .(Study = "Internal", Context = Dataset, Tissue_context = as.character(Parent),
                                                                  Sample = as.character(Tissue), Label = as.character(Label),
                                                                  Run = file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22"))]
if (!is.na(ONLY)) cts <- cts[Context == ONLY]

# Folder of per-gene results of one feature set and population (default parameters)
gene_dir <- function(run, arm, ctx) {
  hits <- Sys.glob(file.path(run, ARM_DIR[[arm]], "results/models/LINEAR_AND_TREE_BASED", ctx, arm_subpath(arm)))
  if (length(hits)) hits[1] else NA_character_
}
# Cell, observed and random forest test values of one gene (first two columns: cell, observed)
read_rf <- function(f) {
  p <- fread(f)
  data.table(Cell = as.character(p[[1]]), Actual = as.numeric(p[[2]]), RF = suppressWarnings(as.numeric(p$RandomForest)))
}
# Spearman over the finite pairs; NA with fewer than 3 pairs or a constant vector
spearman <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) >= 3 && sd(a[ok]) > 0 && sd(b[ok]) > 0) cor(a[ok], b[ok], method = "spearman") else NA_real_
}

# Per cell type and feature set: result folders of the cell type and its tissue (skipped if either is missing)
rows <- list()
for (i in seq_len(nrow(cts))) {
  x <- cts[i]
  for (arm in names(SETS)) {
    dc <- gene_dir(x$Run, arm, x$Context); dt <- gene_dir(x$Run, arm, x$Tissue_context)
    if (is.na(dc) || is.na(dt)) { message(x$Context, " ", SETS[[arm]], ": results missing"); next }
    # Genes with test predictions in both folders, scored in parallel
    genes <- intersect(list.files(dc), list.files(dt))
    genes <- genes[file.exists(file.path(dc, genes, "predictions_test.csv")) & file.exists(file.path(dt, genes, "predictions_test.csv"))]
    res <- rbindlist(mclapply(genes, function(g) {
      cp <- read_rf(file.path(dc, g, "predictions_test.csv"))
      tp <- read_rf(file.path(dt, g, "predictions_test.csv"))
      # Cell-type test cells matched to the whole-tissue test cells
      m <- merge(cp, tp, by = "Cell", suffixes = c("_ct", "_tis"))
      data.table(Gene = g, n_test_cells = nrow(cp), n_matched = nrow(m),
                 Cell_type = spearman(cp$Actual, cp$RF),
                 Tissue_own_target = spearman(m$Actual_tis, m$RF_tis),
                 Tissue_on_celltype_target = spearman(m$Actual_ct, m$RF_tis),
                 Celltype_on_tissue_target = spearman(m$Actual_tis, m$RF_ct),
                 Target_agreement = spearman(m$Actual_ct, m$Actual_tis))
    }, mc.cores = CORES))
    # Rows of this cell type and feature set, with matched-cell range in the log
    rows[[length(rows) + 1]] <- res[, `:=`(Study = x$Study, Context = x$Context, Sample = x$Sample, Label = x$Label, Set = SETS[[arm]])]
    message(x$Context, " ", SETS[[arm]], ": ", length(genes), " genes, matched cells ", min(res$n_matched), "-", max(res$n_matched),
            " of ", max(res$n_test_cells))
  }
}
# Per-gene table; warning if any cell-type test cell is missing from the tissue test cells
d <- rbindlist(rows)
if (any(d$n_matched != d$n_test_cells)) warning("some cell-type test cells are not whole-tissue test cells")
fwrite(d, OUTS[1])

# Summary per cell type: whole-tissue minus cell-type model against each common target (as 02_main_benchmark/19_stats_feature_sets.R)
set.seed(SEED)
# 95% bootstrap interval of the median of x
boot_median <- function(x) { b <- replicate(B_BOOT, median(sample(x, replace = TRUE))); quantile(b, c(0.025, 0.975), names = FALSE) }
# Whole-tissue (Tissue) and cell-type (Cell) scores per gene for the three comparisons; Diff = Tissue - Cell
long <- rbind(d[, .(Study, Context, Sample, Label, Set, Gene, Target = "Cell-type target", Tissue = Tissue_on_celltype_target, Cell = Cell_type)],
              d[, .(Study, Context, Sample, Label, Set, Gene, Target = "Whole-tissue target", Tissue = Tissue_own_target, Cell = Celltype_on_tissue_target)],
              d[, .(Study, Context, Sample, Label, Set, Gene, Target = "Own targets (previous)", Tissue = Tissue_own_target, Cell = Cell_type)])
long <- long[is.finite(Tissue) & is.finite(Cell)][, Diff := Tissue - Cell]
# Per comparison, feature set and cell type: medians, median difference with bootstrap interval, Wilcoxon P
summ <- long[, {
  ci <- boot_median(Diff)
  .(Genes = .N, Median_tissue = median(Tissue), Median_celltype = median(Cell), Median_diff = median(Diff), CI_low = ci[1], CI_high = ci[2],
    P_wilcoxon = if (any(Diff != 0)) wilcox.test(Diff, mu = 0, exact = FALSE)$p.value else NA_real_)
}, by = .(Study, Target, Set, Sample, Label, Context)]
# BH FDR across the cell types of each comparison and feature set
summ[, FDR_BH := p.adjust(P_wilcoxon, method = "BH"), by = .(Study, Target, Set)]
fwrite(summ, OUTS[2])
# Counts of cell types where each model is significantly higher, and the median target agreement, in the log
print(summ[, .(Cell_types = .N, Median_tissue = round(median(Median_tissue), 2), Median_celltype = round(median(Median_celltype), 2),
               Tissue_higher_FDR = sum(Median_diff > 0 & FDR_BH < 0.05), Celltype_higher_FDR = sum(Median_diff < 0 & FDR_BH < 0.05)),
           by = .(Study, Set, Target)][order(Study, Set, Target)])
print(d[, .(Median_target_agreement = round(median(Target_agreement, na.rm = TRUE), 2)), by = .(Study, Set)])
message("Done")
