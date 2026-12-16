# Supplementary figures: test R2 and RMSE of the internal benchmark (1,000-target runs, called peaks, default parameters),
# one figure per feature set, saved with its main figure (RNA only: Figure 2, ATAC only: Figure 3, RNA + ATAC: Figure 4).
# Each figure: a R2 per gene, whole tissues (one facet per tissue); b R2 per gene, cell types pooled per tissue, points =
# cell-type medians; c, d the same for RMSE. Models in a fixed order (MODEL_INFO); R2 below -1, and RMSE above 1.15 x the
# highest whisker of the non-OLS models, drawn at the axis edge (values are kept in the statistics). Template boxes: central 50%, whiskers to 1.5 IQR, median line.
# Inputs: per-gene test metrics (load_test_metrics)
# Outputs: figures/supplementary/Figure_<n>/figS_r2_rmse_<rna_only|atac_only|rna_atac>.pdf/png
# Usage: Rscript 02_main_benchmark/15_r2_rmse.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(patchwork))

BASE <- 7
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
SETS <- list(rna = list(label = "RNA only", tag = "rna_only", fig = 2), atac = list(label = "ATAC only", tag = "atac_only", fig = 3),
             combined = list(label = "RNA + ATAC", tag = "rna_atac", fig = 4))
R2_FLOOR <- -1
pops <- INTERNAL_CONTEXTS %>% dplyr::select(Dataset, Tissue, Level, Label)
model_levels <- MODEL_INFO$Label[MODEL_INFO$Label %in% names(MODEL_COLOURS)]

# Box panel of one metric and level: x = model, facets = tissue, points = cell-type medians at the cell-type level
metric_panel <- function(d, metric, level, ylab, title) {
  x <- d %>% dplyr::filter(Level == level) %>% mutate(Value = .data[[metric]])
  if (metric == "R2") x <- x %>% mutate(Value = pmax(Value, R2_FLOOR))
  # RMSE: values above 1.15 x the highest whisker of the models other than OLS are drawn at that cap (OLS in cell types)
  if (metric == "RMSE") {
    cap <- 1.15 * max(template_box_stats(x %>% dplyr::filter(Model_label != "OLS"), Value, Tissue, Model_label)$ymax)
    x <- x %>% mutate(Value = pmin(Value, cap))
  }
  stats <- template_box_stats(x, Value, Tissue, Model_label) %>% mutate(x = as.integer(Model_label), fill = as.character(Model_label))
  p <- ggplot() + template_box_layers(stats, width = 0.65, fill_values = MODEL_COLOURS)
  if (level == "Cell type") {
    meds <- x %>% group_by(Tissue, Label, Model_label) %>% summarise(Value = median(Value), .groups = "drop") %>% mutate(x = as.integer(Model_label))
    p <- p + geom_point(data = meds, aes(x, Value), shape = 21, size = 0.8, fill = "white", colour = INK, stroke = 0.25,
                        position = position_jitter(width = 0.12, height = 0, seed = 1))
  }
  if (metric == "R2") p <- p + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25)
  p + scale_x_continuous(breaks = seq_along(model_levels), labels = model_levels) +
    facet_grid(. ~ Tissue) + labs(x = NULL, y = ylab, title = title) +
    theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none",
                                 strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = BASE + 1))
}

for (a in names(SETS)) {
  s <- SETS[[a]]
  d <- load_test_metrics(a, root = T1000_ROOT, datasets = pops$Dataset) %>%
    dplyr::select(Dataset, Model, Gene, R2, RMSE) %>% inner_join(pops, by = "Dataset") %>%
    mutate(Model_label = factor(MODEL_INFO$Label[match(Model, MODEL_INFO$Model)], levels = model_levels),
           Tissue = factor(Tissue, levels = INTERNAL_TISSUES), Level = as.character(Level)) %>%
    dplyr::filter(!is.na(Model_label), is.finite(R2), is.finite(RMSE))
  fig <- (metric_panel(d, "R2", "Tissue", "Test R² per gene", sprintf("%s: R², whole tissues", s$label)) /
          metric_panel(d, "R2", "Cell type", "Test R² per gene", sprintf("%s: R², cell types (points: cell-type medians)", s$label)) /
          metric_panel(d, "RMSE", "Tissue", "Test RMSE per gene", sprintf("%s: RMSE, whole tissues", s$label)) /
          metric_panel(d, "RMSE", "Cell type", "Test RMSE per gene", sprintf("%s: RMSE, cell types (points: cell-type medians)", s$label))) +
    plot_annotation(tag_levels = "a", caption = sprintf(paste0("R² below %d and very large RMSE values (OLS in cell types) drawn at the axis edge.\n",
                                                               "Boxes: central 50%% of genes; whiskers: 1.5 IQR."), R2_FLOOR),
                    theme = theme(plot.caption = element_text(size = BASE, hjust = 0)))
  save_panel_to(fig, supp_dir(s$fig), paste0("figS_r2_rmse_", s$tag), 180, 230)
  message(s$label, ": ", nrow(d), " gene scores; median R2 whole tissues ",
          paste(sprintf("%s %.2f", levels(d$Model_label), tapply(d$R2[d$Level == "Tissue"], d$Model_label[d$Level == "Tissue"], median)), collapse = ", "))
}
message("Done")
