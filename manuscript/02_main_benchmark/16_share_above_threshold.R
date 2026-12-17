# Supplementary Figure S13: share of gene-cell-type evaluations reaching a test Spearman threshold, RNA only and ATAC
# only (random forest, called peaks, default parameters, the 24 cell types; constant predictions count as 0)
#   a  share with test Spearman >= 0.30 per cell type, RNA only and ATAC only side by side, cell types grouped by tissue
#   b  the same for >= 0.50
# Inputs: per-gene test metrics (load_test_metrics)
# Outputs ($FIG_OUT, default figures/supplementary/Figure_3/): figS_share_above_threshold.png/.pdf
#         ($TAB_OUT, default tables/supplementary/): share_above_threshold_celltypes.csv
# The script stops if an output exists.
# Usage: Rscript 02_main_benchmark/16_share_above_threshold.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

# Spearman thresholds (panels a and b)
THRESHOLDS <- c(0.30, 0.50)
# Output folders (FIG_OUT and TAB_OUT override the defaults) and file names; stop if an output exists
FIG_OUT <- Sys.getenv("FIG_OUT", unset = supp_dir(3))
TAB_OUT <- Sys.getenv("TAB_OUT", unset = file.path(FIG_ROOT, "tables", "supplementary"))
NAME <- "figS_share_above_threshold"
TABLE <- file.path(TAB_OUT, "share_above_threshold_celltypes.csv")
for (f in c(file.path(FIG_OUT, paste0(NAME, c(".png", ".pdf"))), TABLE)) if (file.exists(f)) stop(f, " exists; move it before rerunning")
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)

# Per-gene random forest test Spearman of the cell types, RNA only and ATAC only
pops <- as.data.table(INTERNAL_CONTEXTS)[Level == "Cell type", .(Context = Dataset, Tissue = as.character(Tissue), Label)]
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
sets <- c(rna = "RNA only", atac = "ATAC only")
m <- rbindlist(lapply(names(sets), function(a)
  as.data.table(load_test_metrics(a, root = T1000, datasets = pops$Context))[Model == "RandomForest" & is.finite(Spearman),
    .(Context = Dataset, Gene, Spearman)][, Set := sets[[a]]]))
m <- merge(m, pops, by = "Context")

# Share of each cell type's evaluations at or above each threshold, and over all cell types
share <- rbindlist(lapply(THRESHOLDS, function(t) m[, .(Evaluations = .N, Above = sum(Spearman >= t)), by = .(Tissue, Label, Context, Set)][
  , `:=`(Threshold = t, Percent = 100 * Above / Evaluations)]))
overall <- share[, .(Evaluations = sum(Evaluations), Above = sum(Above)), by = .(Set, Threshold)][, Percent := 100 * Above / Evaluations]
# Per-cell-type table saved; overall shares in the log
fwrite(share[order(Threshold, Set, Tissue, -Percent)], TABLE)
print(overall)

# Cell types ordered within each tissue by their ATAC-only share at the lower threshold
ord <- share[Set == "ATAC only" & Threshold == THRESHOLDS[1]][order(match(Tissue, INTERNAL_TISSUES), -Percent)]
share[, `:=`(Key = factor(Context, levels = ord$Context), Tissue = factor(Tissue, levels = INTERNAL_TISSUES),
             Set = factor(Set, levels = sets))]
labels <- setNames(ord$Label, ord$Context)

# One panel per threshold; the overall share of each feature set in the panel title
panel <- function(t) {
  d <- share[Threshold == t]
  o <- overall[Threshold == t]
  ttl <- sprintf("Test Spearman ≥ %.2f (all cell types: RNA only %.1f%%, ATAC only %.1f%%)", t,
                 o[Set == "RNA only", Percent], o[Set == "ATAC only", Percent])
  # Side-by-side bars per cell type, one facet per tissue
  ggplot(d, aes(Key, Percent, fill = Set)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = FEATURE_ARM_COLOURS[sets], name = NULL) +
    scale_x_discrete(labels = labels) + scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
    facet_grid(~ Tissue, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "Gene–cell-type evaluations (%)", title = ttl) +
    theme_template(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
                              plot.title = element_text(size = 8))
}
# Panels a (0.30) over b (0.50), shared legend; page of 180 x 150 mm
p <- panel(THRESHOLDS[1]) / panel(THRESHOLDS[2]) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "top", plot.tag = element_text(face = "bold", size = 10))
save_panel_to(p, FIG_OUT, NAME, 180, 150)
message("Done")
