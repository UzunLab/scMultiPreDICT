# Figure 5d, developmental stages (mouse embryo E7.5 -> E8.75, per-stage models): does the ATAC-only rise along
# development hold on the same genes, and is it explained by cell numbers? Random forest test Spearman per gene, three arms.
# Lineages followed across stages: whole embryo (E7.5_rep2, E8.0/E8.5/E8.75 rep1), ExE endoderm and mesenchyme
# (E7.5_rep2, E8.0_rep1, E8.5_rep1).
#   All genes     median over each stage's own targets
#   Shared genes  median over the genes that are targets at every stage of the lineage
#   Cells         training, validation and test cells of each population (one gene's prediction files)
# E7.5 is rep2 (rep1 has no ATAC-only run; rep1 RNA + ATAC and RNA-only exist only from the cross-sample runs).
# Inputs: TARGETS1000 model metrics and predictions (three arms)
# Figure 5d (printed size, text as in Figure 5): per lineage and stage, per-gene test Spearman of the three arms on the
#         shared genes (boxes).
# Outputs: tables/supplementary/timecourse_check.csv (medians), timecourse_cells.csv;
#          figures/main/Figure_5/fig5d_timecourse.pdf/png
# Usage: Rscript 03_cross_sample/02_developmental_stages.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# 1,000-target results folder and table output folder
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
OUT <- file.path(FIG_ROOT, "tables", "supplementary")
# Populations of each lineage, earliest stage first
LINEAGES <- list(`Whole embryo` = c("E7.5_rep2", "E8.0_rep1", "E8.5_rep1", "E8.75_rep1"),
                 `ExE endoderm` = c("E7.5_rep2_ExE_endoderm", "E8.0_rep1_ExE_endoderm", "E8.5_rep1_ExE_endoderm"),
                 Mesenchyme = c("E7.5_rep2_Mesenchyme", "E8.0_rep1_Mesenchyme", "E8.5_rep1_Mesenchyme"))
# Arm folder name = feature-set label
ARMS <- c(rna = "RNA only", atac = "ATAC only", combined = "RNA + ATAC")
# One row per lineage and population, with the stage taken from the dataset name
lin <- rbindlist(lapply(names(LINEAGES), function(l) data.table(Lineage = l, Dataset = LINEAGES[[l]])))
lin[, Stage := sub("^(E[0-9.]+)_.*", "\\1", Dataset)]

# Random forest test Spearman per gene and arm
m <- rbindlist(lapply(names(ARMS), function(a) as.data.table(load_test_metrics(a, root = T1000, datasets = lin$Dataset))[
  Model == "RandomForest" & is.finite(Spearman), .(Dataset, Gene = as.character(Gene), Arm = ARMS[[a]], Spearman)]))
m <- merge(m, lin, by = "Dataset")

# Genes that are targets at every stage of the lineage (in all three arms)
shared <- m[, .(N = uniqueN(paste(Dataset, Arm))), by = .(Lineage, Gene)][
  , .SD[N == 3 * length(LINEAGES[[Lineage[1]]])], by = Lineage][, .(Lineage, Gene)]
# Median per lineage, stage and arm over all genes and over the shared genes; table saved
med <- rbind(m[, .(Genes = "All genes", N_genes = uniqueN(Gene), Median = median(Spearman)), by = .(Lineage, Stage, Dataset, Arm)],
             m[shared, on = .(Lineage, Gene)][, .(Genes = "Shared genes", N_genes = uniqueN(Gene), Median = median(Spearman)),
                                              by = .(Lineage, Stage, Dataset, Arm)])
fwrite(med[order(Lineage, Genes, Arm, Stage)], file.path(OUT, "timecourse_check.csv"))

# Cells per population: rows of one gene's training, validation and test predictions
cells <- rbindlist(lapply(lin$Dataset, function(ds) {
  # RNA-only result folder of the population and its first gene folder
  dir <- Sys.glob(file.path(T1000, "scRNA_only/results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath("rna")))[1]
  g <- list.dirs(dir, recursive = FALSE)[1]
  # Rows of each split's prediction file (NA if missing)
  n <- vapply(c("train", "val", "test"), function(s) { f <- file.path(g, paste0("predictions_", s, ".csv")); if (file.exists(f)) nrow(fread(f)) else NA_integer_ }, integer(1))
  data.table(Dataset = ds, Train = n[["train"]], Val = n[["val"]], Test = n[["test"]])
}))
# Cell counts with lineage and stage; table saved
cells <- merge(lin, cells, by = "Dataset")
fwrite(cells, file.path(OUT, "timecourse_cells.csv"))

# Log: medians as lineage x stage, gene counts, cell counts
print(dcast(med, Lineage + Genes + Arm ~ Stage, value.var = "Median", fun.aggregate = function(x) if (length(x)) round(x[1], 2) else NA_real_))
print(unique(med[, .(Lineage, Genes, N_genes)])[, .(N_genes = paste(unique(N_genes), collapse = "/")), by = .(Lineage, Genes)])
print(cells[, .(Lineage, Stage, Train, Val, Test)])

# Figure 5d: shared genes, per-gene boxes by arm
ARM_COLOURS <- FEATURE_ARM_COLOURS  # shared arm colours (figure_utils.R)
# Brighter RNA + ATAC colour (purple) in this panel
ARM_COLOURS[["RNA + ATAC"]] <- "#984ea3"
# Base font size (pt); stage axis labels in order
BASE <- 8
STAGE_LABELS <- c(E7.5 = "E7.5", E8.0 = "E8.0", E8.5 = "E8.5", E8.75 = "E8.75")
# Shared-gene scores with arm, lineage and stage as ordered factors
d <- m[shared, on = .(Lineage, Gene)][, `:=`(Arm = factor(Arm, levels = ARMS), Lineage = factor(Lineage, levels = names(LINEAGES)),
                                            Stage = factor(Stage, levels = names(STAGE_LABELS)))]
# Facet label: lineage with its number of shared genes
n_lab <- d[, .(N = uniqueN(Gene)), by = Lineage][, Facet := sprintf("%s (%d shared genes)", Lineage, N)]
d <- merge(d, n_lab[, .(Lineage, Facet)], by = "Lineage")
d[, Facet := factor(Facet, levels = n_lab[order(Lineage), Facet])]
# Box statistics in the style of Figures 2-4: stage position plus an offset per feature set
BOX_WIDTH <- 0.24
ARM_OFFSET <- setNames(c(-0.27, 0, 0.27), ARMS)
stats <- template_box_stats(d, Spearman, Facet, Stage, Arm) %>%
  mutate(fill = as.character(Arm), x = match(as.character(Stage), names(STAGE_LABELS)) + ARM_OFFSET[as.character(Arm)])
# y axis down to the lowest whisker end (rounded down to 0.1)
low <- floor(min(stats$ymin) * 10) / 10
# Boxes per stage and arm, one facet per lineage; saved 180 x 75 mm
p <- ggplot() +
  geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.3) +
  template_box_layers(stats, width = BOX_WIDTH, fill_values = ARM_COLOURS[ARMS]) +
  scale_x_continuous(breaks = seq_along(STAGE_LABELS), labels = STAGE_LABELS, expand = expansion(add = 0.5)) +
  facet_wrap(~ Facet, nrow = 1, scales = "free_x") +
  coord_cartesian(ylim = c(low, 1)) +
  labs(x = "Developmental stage", y = "Spearman correlation per gene\n(random forest)",
       title = "Mouse embryo development: same genes at every stage") +
  theme_template(BASE) + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
                               plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5))
save_panel_to(p, file.path(FIG_ROOT, "figures", "main", "Figure_5"), "fig5d_timecourse", 180, 75)
message("Done")
