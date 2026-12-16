# Main Figure 4 (adding ATAC to RNA) of the internal benchmark, current design: 5 tissues (no BMMC), 1,000-target runs,
# called peaks, default parameters. Only the change from adding ATAC is shown (combined - RNA-only test Spearman per gene,
# same genes and test cells); absolute performance is in Figures 2 and 3. One colour per model, models ordered by their
# median change within each tissue (highest first). Options kept for the final choice carry an "_opt" suffix.
#   a       whole tissues: combined - RNA-only per gene by model, one facet per tissue
#   b       cell types: genes of all cell types of a tissue pooled, with each cell type's median change as a point
#   b_opt1  each cell type: random forest and MLP change per gene (cell types ordered by RF median within tissue)
#   c       random forest: share of genes improved (>= +0.05), within +/-0.05 or reduced (<= -0.05), per context, contexts
#           ordered by share improved within each tissue
#   d       random forest: change per gene against the gene's ATAC-only test Spearman (bins of ATAC-only Spearman)
# Inputs: per-gene test metrics (load_test_metrics), targets1000_complete_contexts.csv (02_main_benchmark/01_targets_preliminary.R)
# Outputs: figures/main/Figure_4/fig4<panel>_*.pdf/png; tables/main/fig4_source_data.csv, fig4_change_shares.csv
# Usage: Rscript 02_main_benchmark/07_fig4_multimodal.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
PRELIM_TABLES <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
OUT_DIR <- file.path(FIG_ROOT, "figures", "main", "Figure_4")
BASE <- 7
MARGIN <- 0.05
CLASS_FILLS <- setNames(c("#2c7bb6", "#d9d9d9", "#d7301f"), c("Improved", "Within ±0.05", "Reduced"))
title_theme <- theme(plot.title = element_text(face = "bold", size = BASE + 1))

# Contexts complete in all three arms (script 02_main_benchmark/01_targets_preliminary.R)
complete <- read.csv(file.path(PRELIM_TABLES, "targets1000_complete_contexts.csv")) %>% count(Dataset) %>% dplyr::filter(n == 3)
contexts <- INTERNAL_CONTEXTS %>% dplyr::filter(Dataset %in% complete$Dataset)
message("Contexts: ", nrow(contexts), " (missing: ", paste(setdiff(INTERNAL_CONTEXTS$Dataset, contexts$Dataset), collapse = ", "), ")")
arm <- function(a) load_test_metrics(a, root = T1000_ROOT, datasets = contexts$Dataset) %>% dplyr::filter(is.finite(Spearman)) %>%
  dplyr::select(Dataset, Model, Gene, Spearman)
# Combined - RNA-only per gene and model, with the gene's ATAC-only test Spearman of the same model
delta <- arm("combined") %>% rename(Combined = Spearman) %>%
  inner_join(arm("rna") %>% rename(RNA = Spearman), by = c("Dataset", "Model", "Gene")) %>%
  left_join(arm("atac") %>% rename(ATAC = Spearman), by = c("Dataset", "Model", "Gene")) %>%
  mutate(Spearman = Combined - RNA) %>% inner_join(contexts, by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
write.csv(delta, file.path(TABLE_DIR, "fig4_source_data.csv"), row.names = FALSE)
model_order <- levels_by_median(delta$Model_label, delta$Spearman)
delta$Model_label <- factor(delta$Model_label, levels = model_order)
y_delta <- "Combined - RNA-only\n(test Spearman per gene)"

# a  whole tissues
save_panel_to(model_boxes(delta %>% dplyr::filter(Level == "Tissue"), "Adding ATAC: whole tissues", y_label = y_delta,
                          ylim = c(-0.2, 0.2)), OUT_DIR, "fig4a_change_tissues", 180, 62)
# b  cell types pooled per tissue, cell-type medians as points
ct <- delta %>% dplyr::filter(Level == "Cell type")
ct_medians <- ct %>% group_by(Dataset, Tissue, Label, Model_label) %>% summarise(Median = median(Spearman), .groups = "drop")
save_panel_to(model_boxes(ct, "Adding ATAC: cell types (points: cell-type medians)", y_label = y_delta, ylim = c(-0.4, 0.4)) +
                geom_point(data = ct_medians %>% inner_join(facet_model_positions(ct) %>% dplyr::select(Tissue, Model_label, pos),
                                                            by = c("Tissue", "Model_label")),
                           aes(x = pos, y = Median), shape = 21, size = 0.9, stroke = 0.3,
                           fill = "white", colour = INK, position = position_jitter(width = 0.15, height = 0, seed = 1)),
              OUT_DIR, "fig4b_change_celltypes", 180, 62)
save_panel_to(celltype_strip(ct, c("Random forest", "MLP"), "Adding ATAC in each cell type: random forest and MLP",
                             ylim = c(-0.4, 0.4)) + labs(y = y_delta),
              OUT_DIR, "fig4b_opt1_change_each_celltype_rf_mlp", 180, 80)

# b options without boxes: ECDF of the change per model, and its histogram (random forest), shaded +/-0.05 band
band <- annotate("rect", xmin = -MARGIN, xmax = MARGIN, ymin = -Inf, ymax = Inf, fill = "#ebeae6")
ecdf_panel <- function(d, title) {
  ggplot(d, aes(Spearman, colour = Model_label)) + band +
    geom_vline(xintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
    stat_ecdf(linewidth = 0.45, pad = FALSE) +
    scale_colour_manual(values = MODEL_COLOURS, name = NULL) +
    facet_wrap(~ Tissue, nrow = 1, drop = FALSE) + coord_cartesian(xlim = c(-0.3, 0.3)) +
    scale_x_continuous(breaks = c(-0.2, 0, 0.2)) +
    labs(x = "Combined - RNA-only (test Spearman per gene)", y = "Cumulative share of genes", title = title) +
    theme_template(BASE) + theme(legend.position = "right") + title_theme
}
save_panel_to(ecdf_panel(delta %>% dplyr::filter(Level == "Tissue"), "Adding ATAC: whole tissues (shaded: within \u00b10.05)"),
              OUT_DIR, "fig4a_opt2_change_tissues_ecdf", 180, 60)
save_panel_to(ecdf_panel(ct, "Adding ATAC: cell types (shaded: within \u00b10.05)"),
              OUT_DIR, "fig4b_opt2_change_celltypes_ecdf", 180, 60)
LEVEL_FILLS <- c(`Whole tissue` = MODEL_COLOURS[["Random forest"]], `Cell types` = tint(MODEL_COLOURS["Random forest"], 0.55)[[1]])
hist_d <- delta %>% dplyr::filter(Model == "RandomForest") %>%
  mutate(Level = factor(ifelse(Level == "Tissue", "Whole tissue", "Cell types"), levels = names(LEVEL_FILLS)))
save_panel_to(ggplot(hist_d, aes(Spearman, after_stat(density), fill = Level)) + band +
                geom_histogram(binwidth = 0.02, boundary = 0, position = "identity", alpha = 0.85) +
                geom_vline(xintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
                scale_fill_manual(values = LEVEL_FILLS, name = NULL) +
                facet_wrap(~ Tissue, nrow = 1, drop = FALSE) + coord_cartesian(xlim = c(-0.4, 0.4)) +
                scale_x_continuous(breaks = c(-0.3, 0, 0.3)) +
                labs(x = "Combined - RNA-only (test Spearman per gene)", y = "Density",
                     title = "Random forest: change per gene (shaded: within \u00b10.05)") +
                theme_template(BASE) + theme(legend.position = "top") + title_theme,
              OUT_DIR, "fig4b_opt3_change_histogram_rf", 180, 62)

# c  random forest: share of genes improved, within the margin or reduced, per context
shares <- delta %>% dplyr::filter(Model == "RandomForest") %>%
  mutate(Class = factor(ifelse(Spearman >= MARGIN, names(CLASS_FILLS)[1], ifelse(Spearman <= -MARGIN, names(CLASS_FILLS)[3],
                                                                                   names(CLASS_FILLS)[2])), levels = names(CLASS_FILLS))) %>%
  count(Dataset, Class, .drop = FALSE) %>% group_by(Dataset) %>% mutate(Share = 100 * n / sum(n)) %>% ungroup() %>%
  inner_join(contexts %>% dplyr::select(Dataset, Tissue, Level, Label), by = "Dataset")
write.csv(shares, file.path(TABLE_DIR, "fig4_change_shares.csv"), row.names = FALSE)
# Whole tissue first, then cell types ordered by share improved, within each tissue
improved <- shares %>% dplyr::filter(Class == "Improved")
ctx_order <- improved %>% arrange(Tissue, Level != "Tissue", desc(Share)) %>%
  mutate(Name = ifelse(Level == "Tissue", "Whole tissue", Label))
shares <- shares %>% inner_join(ctx_order %>% dplyr::select(Dataset, Name), by = "Dataset") %>%
  mutate(Name = factor(Name, levels = unique(ctx_order$Name)), Key = factor(Dataset, levels = ctx_order$Dataset))
save_panel_to(ggplot(shares, aes(Key, Share, fill = Class)) + geom_col(width = 0.75) +
                scale_fill_manual(values = CLASS_FILLS, name = NULL) +
                scale_x_discrete(labels = setNames(as.character(ctx_order$Name), ctx_order$Dataset)) +
                facet_grid(~ Tissue, scales = "free_x", space = "free_x") +
                scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
                labs(x = NULL, y = "Genes (%)", title = "Random forest: genes changed by adding ATAC (±0.05)") +
                theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top") +
                title_theme,
              OUT_DIR, "fig4c_change_categories", 180, 75)
# c (alternative)  the same, vertical: contexts on y (whole tissue on top), one row per tissue, share on x
save_panel_to(ggplot(shares, aes(Share, Key, fill = Class)) + geom_col(width = 0.75) +
                scale_fill_manual(values = CLASS_FILLS, name = NULL) +
                scale_y_discrete(labels = setNames(as.character(ctx_order$Name), ctx_order$Dataset), limits = rev) +
                facet_grid(Tissue ~ ., scales = "free_y", space = "free_y", switch = "y") +
                scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
                labs(x = "Genes (%)", y = NULL, title = "Genes changed by adding ATAC (random forest, ±0.05)") +
                theme_template(BASE) + theme(legend.position = "top", strip.placement = "outside", plot.title.position = "plot",
                                             strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1)) +
                title_theme,
              OUT_DIR, "fig4c_change_categories_vertical", 110, 120)
# c (alternative)  lollipop: share of genes improved (> +0.05) per context, sorted, coloured by tissue; whole tissues and
# cell types in separate facets; dashed line = median of the level
lolli <- shares %>% dplyr::filter(Class == "Improved") %>%
  mutate(Level = factor(ifelse(Level == "Tissue", "Whole tissues", "Cell types"), levels = c("Whole tissues", "Cell types")),
         Context = ifelse(Level == "Whole tissues", as.character(Tissue), paste0(Tissue, ": ", Label))) %>%
  arrange(Share) %>% mutate(Context = factor(Context, levels = unique(Context)))
lolli_med <- lolli %>% group_by(Level) %>% summarise(Median = median(Share), .groups = "drop")
save_panel_to(ggplot(lolli, aes(Share, Context, colour = Tissue)) +
                geom_vline(data = lolli_med, aes(xintercept = Median), linetype = "dashed", colour = INK_MUTED, linewidth = 0.3) +
                geom_segment(aes(x = 0, xend = Share, yend = Context), colour = "grey75", linewidth = 0.35) +
                geom_point(size = 1.6) +
                scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, guide = "none") +
                scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
                facet_grid(Level ~ ., scales = "free_y", space = "free_y") +
                labs(x = "Genes improved by adding ATAC (%)", y = NULL, title = "Random forest: genes improved by adding ATAC",
                     caption = "RNA + ATAC - RNA only test Spearman > 0.05; dashed line: median of the level") +
                theme_template(BASE) + theme(legend.position = "top", plot.caption = element_text(size = BASE - 1.5),
                                             plot.title.position = "plot", plot.caption.position = "plot",
                                             strip.text.y = element_text(angle = 0, face = "bold")) + title_theme,
              OUT_DIR, "fig4c_improved_lollipop", 100, 120)

# d  random forest: change per gene by the gene's ATAC-only test Spearman (bins), whole tissues and cell types pooled
rf <- delta %>% dplyr::filter(Model == "RandomForest", is.finite(ATAC)) %>%
  mutate(ATAC_bin = cut(ATAC, breaks = c(-Inf, 0, 0.2, 0.4, 0.6, Inf), labels = c("< 0", "0-0.2", "0.2-0.4", "0.4-0.6", "≥ 0.6")),
         Level = factor(Level, levels = c("Tissue", "Cell type"), labels = c("Whole tissues", "Cell types")))
stats <- template_box_stats(rf, Spearman, Level, ATAC_bin) %>%
  mutate(x = as.integer(ATAC_bin), fill = "Random forest")
save_panel_to(ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
                template_box_layers(stats, width = 0.65, fill_values = MODEL_COLOURS["Random forest"]) +
                geom_text(data = stats, aes(x = x, y = -0.42, label = n), size = 1.7, family = FONT, colour = INK_SECONDARY) +
                scale_x_continuous(breaks = seq_along(levels(rf$ATAC_bin)), labels = levels(rf$ATAC_bin)) +
                facet_wrap(~ Level, nrow = 1) + coord_cartesian(ylim = c(-0.45, 0.45)) +
                labs(x = "ATAC-only test Spearman of the gene", y = y_delta,
                     title = "Random forest: change by the gene's ATAC-only predictability") +
                theme_template(BASE) + theme(legend.position = "none") + title_theme,
              OUT_DIR, "fig4d_change_by_atac_signal", 120, 62)
message("Done")
