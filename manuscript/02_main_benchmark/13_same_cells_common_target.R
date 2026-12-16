# Whole-tissue versus cell-type models on the same genes and test cells, scored against one common target. Held-out cells
# are smoothed only with held-out cells of their own population, so the whole-tissue and cell-type prediction files hold
# different smoothed targets for the same cell; 20/103/105/109 score each model against its own target. Here, per gene of
# each cell type (random forest, three feature sets, internal and external benchmarks), from the saved test predictions
# matched by cell:
#   Cell_type                    cell-type model against the cell-type target (as before)
#   Tissue_own_target            whole-tissue model against the whole-tissue target on the cell type's test cells (as before)
#   Tissue_on_celltype_target    whole-tissue model against the cell-type target (common target: cell type)
#   Celltype_on_tissue_target    cell-type model against the whole-tissue target (common target: whole tissue)
#   Target_agreement             Spearman between the two targets over the matched cells
# Summary per study, feature set and cell type, for each common target: whole-tissue minus cell-type model per gene,
# median with a 95% bootstrap interval over genes (B_BOOT), two-sided Wilcoxon signed-rank P and the Benjamini-Hochberg
# FDR across the cell types of a study and feature set (as 02_main_benchmark/19_stats_feature_sets.R)
# Outputs ($SAME_OUT, default tables/supplementary/same_cells_common_target/; the script stops if a file exists):
#   same_cells_common_target_per_gene.csv, same_cells_common_target_summary.csv
# Usage: Rscript 02_main_benchmark/13_same_cells_common_target.R [n_cores] [cell type]
#        (a single cell type needs SAME_OUT, for a dry run)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(parallel) })

args <- commandArgs(TRUE)
CORES <- if (length(args) >= 1) as.integer(args[1]) else 1L
ONLY <- if (length(args) >= 2) args[2] else NA_character_
B_BOOT <- 2000
SEED <- 2025
OUT <- Sys.getenv("SAME_OUT", unset = if (is.na(ONLY)) file.path(FIG_ROOT, "tables", "supplementary", "same_cells_common_target") else NA)
if (is.na(OUT)) stop("a single cell type needs SAME_OUT")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUTS <- file.path(OUT, c("same_cells_common_target_per_gene.csv", "same_cells_common_target_summary.csv"))
for (f in OUTS) if (file.exists(f)) stop(f, " exists; move it before rerunning")
SETS <- c(rna = "RNA only", atac = "ATAC only", combined = "RNA + ATAC")

# Cell types with their whole tissue and results folder: internal (TARGETS1000) and external benchmark
internal <- as.data.table(INTERNAL_CONTEXTS)[Level == "Cell type", .(Study = "Internal", Context = Dataset, Tissue_context = as.character(Parent),
                                                                       Sample = as.character(Tissue), Label = as.character(Label),
                                                                       Run = file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22"))]
EXT_SAMPLES <- c(MOUSE_KIDNEY = "Mouse kidney", HUMAN_LIVER_D623 = "Human liver", HUMAN_BRAIN_10K = "Human brain")
EXT_CELL_TYPES <- c("MOUSE_KIDNEY_Proximal_tubule", "MOUSE_KIDNEY_Loop_of_Henle", "MOUSE_KIDNEY_Distal_convoluted_tubule",
                    "HUMAN_LIVER_D623_Hepatocytes", "HUMAN_LIVER_D623_LSEC",
                    "HUMAN_BRAIN_10K_Oligodendrocytes", "HUMAN_BRAIN_10K_Microglia", "HUMAN_BRAIN_10K_OPC",
                    "HUMAN_BRAIN_10K_Excitatory_neurons")
external <- rbindlist(lapply(EXT_CELL_TYPES, function(ct) {
  s <- names(EXT_SAMPLES)[startsWith(ct, names(EXT_SAMPLES))]
  data.table(Study = "External", Context = ct, Tissue_context = paste0(s, "_All"), Sample = EXT_SAMPLES[[s]],
             Label = gsub("_", " ", sub(paste0(s, "_"), "", ct)), Run = file.path(RESULTS_ROOT, "EXTERNAL_BENCHMARK_2026-11-02"))
}))
cts <- rbind(internal, external)
if (!is.na(ONLY)) cts <- cts[Context == ONLY]

# Folder of per-gene results of one feature set and context (default parameters)
gene_dir <- function(run, arm, ctx) {
  hits <- Sys.glob(file.path(run, ARM_DIR[[arm]], "results/models/LINEAR_AND_TREE_BASED", ctx, arm_subpath(arm)))
  if (length(hits)) hits[1] else NA_character_
}
# Cell, observed and random forest test values of one gene (first two columns: cell, observed)
read_rf <- function(f) {
  p <- fread(f)
  data.table(Cell = as.character(p[[1]]), Actual = as.numeric(p[[2]]), RF = suppressWarnings(as.numeric(p$RandomForest)))
}
spearman <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) >= 3 && sd(a[ok]) > 0 && sd(b[ok]) > 0) cor(a[ok], b[ok], method = "spearman") else NA_real_
}

rows <- list()
for (i in seq_len(nrow(cts))) {
  x <- cts[i]
  for (arm in names(SETS)) {
    dc <- gene_dir(x$Run, arm, x$Context); dt <- gene_dir(x$Run, arm, x$Tissue_context)
    if (is.na(dc) || is.na(dt)) { message(x$Context, " ", SETS[[arm]], ": results missing"); next }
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
    rows[[length(rows) + 1]] <- res[, `:=`(Study = x$Study, Context = x$Context, Sample = x$Sample, Label = x$Label, Set = SETS[[arm]])]
    message(x$Context, " ", SETS[[arm]], ": ", length(genes), " genes, matched cells ", min(res$n_matched), "-", max(res$n_matched),
            " of ", max(res$n_test_cells))
  }
}
d <- rbindlist(rows)
if (any(d$n_matched != d$n_test_cells)) warning("some cell-type test cells are not whole-tissue test cells")
fwrite(d, OUTS[1])

# Summary per cell type: whole-tissue minus cell-type model against each common target (as 02_main_benchmark/19_stats_feature_sets.R)
set.seed(SEED)
boot_median <- function(x) { b <- replicate(B_BOOT, median(sample(x, replace = TRUE))); quantile(b, c(0.025, 0.975), names = FALSE) }
long <- rbind(d[, .(Study, Context, Sample, Label, Set, Gene, Target = "Cell-type target", Tissue = Tissue_on_celltype_target, Cell = Cell_type)],
              d[, .(Study, Context, Sample, Label, Set, Gene, Target = "Whole-tissue target", Tissue = Tissue_own_target, Cell = Celltype_on_tissue_target)],
              d[, .(Study, Context, Sample, Label, Set, Gene, Target = "Own targets (previous)", Tissue = Tissue_own_target, Cell = Cell_type)])
long <- long[is.finite(Tissue) & is.finite(Cell)][, Diff := Tissue - Cell]
summ <- long[, {
  ci <- boot_median(Diff)
  .(Genes = .N, Median_tissue = median(Tissue), Median_celltype = median(Cell), Median_diff = median(Diff), CI_low = ci[1], CI_high = ci[2],
    P_wilcoxon = if (any(Diff != 0)) wilcox.test(Diff, mu = 0, exact = FALSE)$p.value else NA_real_)
}, by = .(Study, Target, Set, Sample, Label, Context)]
summ[, FDR_BH := p.adjust(P_wilcoxon, method = "BH"), by = .(Study, Target, Set)]
fwrite(summ, OUTS[2])
print(summ[, .(Cell_types = .N, Median_tissue = round(median(Median_tissue), 2), Median_celltype = round(median(Median_celltype), 2),
               Tissue_higher_FDR = sum(Median_diff > 0 & FDR_BH < 0.05), Celltype_higher_FDR = sum(Median_diff < 0 & FDR_BH < 0.05)),
           by = .(Study, Set, Target)][order(Study, Set, Target)])
print(d[, .(Median_target_agreement = round(median(Target_agreement, na.rm = TRUE), 2)), by = .(Study, Set)])
message("Done")
