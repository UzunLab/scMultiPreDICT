# Figure 4 (adding ATAC to RNA) at printed size, all text 7 pt or larger, from the tables of
# 02_main_benchmark/07_fig4_multimodal.R and, for d, the saved test predictions. Panels are placed at 100% in the figure.
#   a  whole tissues: per model, RNA only (model colour) and RNA + ATAC (tint) per-gene Spearman as nested bands (central
#      50%, 80%, 95% of genes) with the median as a white point; same genes and test cells
#   b  as a, genes of all cell types of a tissue pooled
#   c  random forest: share of genes improved by adding ATAC (RNA + ATAC - RNA only > 0.05) per population; whole
#      tissues and cell types in separate facets; dashed line = median of the level
#   d  example genes (known function in the cell type, among the population's top 50 by ATAC-only Spearman, and a gain
#      of at least 0.05 from adding ATAC): observed against predicted random forest test expression per arm
#      (inverse-normal quantile transformed for display; Spearman of the untransformed values)
# Inputs: tables/main/fig4_source_data.csv, fig4_change_shares.csv (02_main_benchmark/07_fig4_multimodal.R); predictions_test.csv of the three arms
# Outputs: figures/main/Figure_4/fig4a_rna_vs_combined_tissues, fig4b_rna_vs_combined_celltypes, fig4c_improved_lollipop,
#          fig4d_examples_gain (.pdf/.png), or in $FIG_OUT
# Usage: Rscript 02_main_benchmark/09_fig4_print.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Output folder (FIG_OUT overrides the default), Figure 4 tables, results of the main runs (panel d predictions)
OUT <- Sys.getenv("FIG_OUT", unset = file.path(FIG_ROOT, "figures", "main", "Figure_4"))
TAB <- file.path(FIG_ROOT, "tables", "main")
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
# Base text size (pt): tick and legend text at 0.9 x BASE, titles at BASE + 2, notes in panels at LABEL_PT
BASE <- 8
LABEL_PT <- 7
# Tint of the RNA + ATAC variant (share mixed with white); plain centred titles; tissue order
TINT <- 0.5
title_theme <- theme(plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5))
tissue_levels <- levels(INTERNAL_CONTEXTS$Tissue)

# a, b  interval stripes: per model, the reference variant (model colour) and the second variant (tint) side by side
stripes <- function(d, title, ylim = c(-0.5, 1)) {
  d <- as.data.table(d)[is.finite(Value)]
  ref <- levels(d$Variant)[1]
  # Quantiles of each facet, model and variant (2.5/97.5, 10/90, 25/75 and the median)
  q <- d[, .(q025 = quantile(Value, 0.025), q10 = quantile(Value, 0.10), q25 = quantile(Value, 0.25), q50 = median(Value),
             q75 = quantile(Value, 0.75), q90 = quantile(Value, 0.90), q975 = quantile(Value, 0.975)),
         by = .(Facet, Model_label, Variant)]
  # Models ordered by the reference variant's median within each facet
  ord <- q[Variant == ref][order(Facet, -q50)]
  q[, Key := factor(paste(Facet, Model_label, sep = "|"), levels = unique(paste(ord$Facet, ord$Model_label, sep = "|")))]
  # Colour: model colour for the reference variant, its tint for the other; the two variants dodged side by side
  q[, Col := ifelse(Variant == ref, MODEL_COLOURS[Model_label], vapply(MODEL_COLOURS[Model_label], function(x) tint(x, TINT)[[1]], ""))]
  dodge <- position_dodge(width = 0.62)
  # Bands from thin and light (95%) to thick and solid (50%), median as a white point
  ggplot(q, aes(Key, group = Variant)) +
    geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
    geom_linerange(aes(ymin = q025, ymax = q975, colour = Col), linewidth = 0.9, alpha = 0.35, position = dodge) +
    geom_linerange(aes(ymin = q10, ymax = q90, colour = Col), linewidth = 2.1, alpha = 0.6, position = dodge) +
    geom_linerange(aes(ymin = q25, ymax = q75, colour = Col), linewidth = 3.4, position = dodge) +
    geom_point(aes(y = q50), shape = 21, fill = "white", colour = INK, size = 1, stroke = 0.3, position = dodge) +
    scale_colour_identity() + scale_x_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) +
    facet_wrap(~ Facet, nrow = 1, scales = "free_x") + coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = "Spearman correlation per gene", title = title) +
    theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + title_theme
}
# Per-gene RNA-only and RNA + ATAC Spearman in long form (one row per gene, model and variant), facet = tissue
f4 <- fread(file.path(TAB, "fig4_source_data.csv"))
f4l <- rbind(f4[, .(Facet = factor(Tissue, levels = tissue_levels), Level, Model_label, Variant = "RNA only", Value = RNA)],
             f4[, .(Facet = factor(Tissue, levels = tissue_levels), Level, Model_label, Variant = "RNA + ATAC", Value = Combined)])
f4l[, Variant := factor(Variant, levels = c("RNA only", "RNA + ATAC"))]
save_panel_to(stripes(f4l[Level == "Tissue"], "Spearman correlation distribution (whole tissues): RNA only (dark), RNA + ATAC (light)"),
              OUT, "fig4a_rna_vs_combined_tissues", 180, 75)
# Cell types: y axis down to the lowest 2.5% band end (rounded down to 0.1); panel taller than a
ct_low <- floor(min(f4l[Level == "Cell type" & is.finite(Value), .(q = quantile(Value, 0.025)), by = .(Facet, Model_label, Variant)]$q) * 10) / 10
save_panel_to(stripes(f4l[Level == "Cell type"], "Spearman correlation distribution (cell types): RNA only (dark), RNA + ATAC (light)",
                      ylim = c(ct_low, 1)),
              OUT, "fig4b_rna_vs_combined_celltypes", 180, 85)

# c  lollipop of the share of genes improved per population, sorted, coloured by tissue
# Random forest share of improved genes per population, with tissue order and level facets
lolli <- as.data.table(read.csv(file.path(TAB, "fig4_change_shares.csv")))[Class == "Improved"]
lolli[, `:=`(Tissue = factor(Tissue, levels = tissue_levels),
             Level = factor(ifelse(Level == "Tissue", "Whole tissues", "Cell types"), levels = c("Whole tissues", "Cell types")))]
SHORT_TISSUE <- c(`Mouse embryo` = "Embryo", `Human PBMC` = "PBMC", `Mouse brain` = "Brain", `Human heart` = "Heart", `Human lung` = "Lung")
# Short labels: tissue (whole tissues) or tissue: cell type
lolli[, Context := ifelse(Level == "Whole tissues", SHORT_TISSUE[as.character(Tissue)], paste0(SHORT_TISSUE[as.character(Tissue)], ": ", Label))]
# Populations sorted by share (largest at the top); median share of each level (dashed line)
lolli <- lolli[order(Share)][, Context := factor(Context, levels = unique(Context))]
lolli_med <- lolli[, .(Median = median(Share)), by = Level]
save_panel_to(ggplot(lolli, aes(Share, Context, colour = Tissue)) +
                geom_vline(data = lolli_med, aes(xintercept = Median), linetype = "dashed", colour = INK_MUTED, linewidth = 0.3) +
                geom_segment(aes(x = 0, xend = Share, yend = Context), colour = "grey75", linewidth = 0.35) +
                geom_point(size = 1.6) +
                scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, guide = "none") +
                scale_x_continuous(breaks = seq(0, 40, 10), labels = function(x) paste0(x, "%"),
                                   expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
                facet_grid(Level ~ ., scales = "free_y", space = "free_y") +
                labs(x = "Genes improved by adding ATAC (%)", y = NULL, title = "Genes improved by adding ATAC (random forest)") +
                theme_template(BASE) + theme(plot.title.position = "plot", strip.text.y = element_text(angle = -90, face = "bold")) +
                title_theme,
              OUT, "fig4c_improved_lollipop", 85, 130)

# d  example genes: observed against predicted per arm
# Column titles and point colours of the three feature sets
ARM_TITLES <- c(rna = "RNA only", atac = "ATAC only", combined = "RNA + ATAC")
ARM_POINT_COLOURS <- setNames(FEATURE_ARM_COLOURS[c("RNA only", "ATAC only", "RNA + ATAC")], ARM_TITLES)
# Example genes and their populations
EXAMPLES <- data.table(Context = c("HUMAN_LUNG_AT1", "E7.5_rep2_Nascent_mesoderm", "E7.5_rep2_Mesenchyme", "PBMC_10K_D1_NK",
                                   "E7.5_rep2_ExE_endoderm"),
                       Gene = c("WWTR1", "Fgf4", "Cdh2", "RAB27B", "Acvr2b"))
# Tissue and cell-type label of each example
EXAMPLES <- merge(EXAMPLES, as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Label)],
                  by = "Context", sort = FALSE)
# Row label on three lines: gene in italics, tissue, cell type (plotmath; displaystyle keeps every line at full size)
EXAMPLES[, Row := sprintf('atop(displaystyle(italic("%s")), displaystyle(atop(displaystyle("%s"), displaystyle("%s"))))', Gene, SHORT_TISSUE[Tissue],
                          ifelse(grepl("^[A-Z]{2,}|^ExE", Label), Label, tolower(Label)))]
# Test predictions of one arm, population and gene: observed, random forest prediction
read_rf <- function(arm, ds, gene) {
  dir <- Sys.glob(file.path(T1000_ROOT, ARM_DIR[[arm]], "results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath(arm)))[1]
  p <- fread(file.path(dir, gene, "predictions_test.csv"))
  data.table(Observed = p[[2]], Predicted = p[["RandomForest"]])
}
# Inverse-normal quantile transform (average ranks for ties)
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
# Per example and arm: Spearman of the untransformed values and the transformed observed and predicted values
points <- rbindlist(lapply(seq_len(nrow(EXAMPLES)), function(i) {
  g <- EXAMPLES[i]
  rbindlist(lapply(names(ARM_TITLES), function(a) {
    p <- read_rf(a, g$Context, g$Gene)
    p[, .(Row = g$Row, Arm = ARM_TITLES[[a]], Rho = cor(Observed, Predicted, method = "spearman"),
          Observed_int = int(Observed), Predicted_int = int(Predicted))]
  }))
}))
points[, `:=`(Arm = factor(Arm, levels = ARM_TITLES), Row = factor(Row, levels = EXAMPLES$Row))]
# One Spearman per panel (also printed as a gene x arm table)
rho <- unique(points[, .(Row, Arm, Rho)])
print(dcast(rho, Row ~ Arm, value.var = "Rho"))
# Grid of examples (rows) x arms (columns), identity line dashed, rho at the top left of each panel
save_panel_to(ggplot(points, aes(Observed_int, Predicted_int, colour = Arm)) +
                geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
                geom_point(size = 0.9, alpha = 0.55, stroke = 0) +
                geom_text(data = rho, aes(x = -3, y = 3, label = sprintf("ρ = %.2f", Rho)), hjust = 0, vjust = 1,
                          size = LABEL_PT / .pt, family = FONT, fontface = "bold") +
                scale_colour_manual(values = ARM_POINT_COLOURS, guide = "none") +
                scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
                facet_grid(Row ~ Arm, switch = "y", labeller = labeller(Row = label_parsed)) +
                coord_cartesian(xlim = c(-3.2, 3.2), ylim = c(-3.2, 3.2), expand = FALSE) +
                labs(x = "Observed expression (quantile normalized)", y = "Predicted (quantile normalized)") +
                theme_template(BASE) + theme(strip.placement = "outside",
                                             strip.text.y.left = element_text(angle = 0, hjust = 1, face = "plain", size = LABEL_PT),
                                             strip.text.x = element_text(face = "bold"),
                                             panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.3),
                                             panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
                                             panel.spacing = unit(1.5, "mm"), aspect.ratio = 1),
              OUT, "fig4d_examples_gain", 95, 130)
message("Done: ", OUT)
