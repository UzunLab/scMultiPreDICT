# Main Figure 3 (ATAC only) of the internal benchmark, current design: 5 tissues (no BMMC), 1,000-target runs, default
# parameters, one colour per model (called peaks in the full colour, 500 bp bins in a lighter tint), models ordered by
# their median with peaks within each facet (highest first). Options kept for the final choice carry an "_opt" suffix.
# Whole lung bins: LSI on the ~200,000 most accessible bins (label bins_500bp_genomewide_top200k).
#   a        whole tissues: per-gene test Spearman by model, peaks and bins, one facet per tissue
#   b        cell types: genes of all cell types of a tissue pooled, peaks and bins
#   c        whole-tissue random forest scored over all tissue test cells and within each cell type's test cells, per gene
#            (02_main_benchmark/17_atac_composition.R)
#   c2       per gene, pooled test Spearman against eta^2 (share of target variance between cell types), with Spearman and
#            partial Spearman correlations (02_main_benchmark/18_atac_composition_controls.R)
#   d, e     TSS window: median test Spearman across contexts per model (linear and tree models, peaks, 04_feature_importance/08_go_frequent_predictors.R targets per
#            context), whole tissues (d) and cell types (e) as separate panels
#   supplementary: peaks - bins per gene by model (whole tissues, cell types); every cell type with all models;
#                  median test Spearman heatmap; pooled vs within cell types (c, saved as figS_atac_pooled_vs_within)
# Inputs: per-gene test metrics (load_test_metrics), targets1000_complete_contexts.csv (02_main_benchmark/01_targets_preliminary.R), fig3_composition_per_gene.csv
#         (02_main_benchmark/17_atac_composition.R), fig3_composition_controls_tests.csv (02_main_benchmark/18_atac_composition_controls.R), sensitivity runs (window) and their target lists
# Outputs: figures/main/Figure_3/fig3<panel>_*.pdf/png; figures/supplementary/figS_atac_*.pdf/png;
#          tables/main/fig3_source_data.csv, fig3_window_medians.csv
# Usage: Rscript 02_main_benchmark/06_fig3_atac_only.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
PRELIM_TABLES <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
OUT_DIR <- file.path(FIG_ROOT, "figures", "main", "Figure_3")
SUPP_DIR <- supp_dir(3)
SENS_TARGETS <- file.path(RUNS_ROOT, "sensitivity_runs", "targets1000", "target_genes")
BASE <- 8
title_theme <- theme(plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5))

# Per-gene ATAC-only test Spearman, peaks and bins, of the contexts whose ATAC-only run is complete (script 02_main_benchmark/01_targets_preliminary.R)
complete <- read.csv(file.path(PRELIM_TABLES, "targets1000_complete_contexts.csv")) %>% dplyr::filter(Arm == "ATAC-only")
contexts <- INTERNAL_CONTEXTS %>% dplyr::filter(Dataset %in% complete$Dataset)
message("Contexts: ", nrow(contexts), " (missing: ", paste(setdiff(INTERNAL_CONTEXTS$Dataset, contexts$Dataset), collapse = ", "), ")")
load_approach <- function(approach) {
  load_test_metrics("atac", root = T1000_ROOT, datasets = contexts$Dataset, approach = approach) %>%
    mutate(Approach = ifelse(approach == "peak_approach", "Peaks", "Bins"))
}
# Whole lung: bins with the LSI on the ~200,000 most accessible bins (rerun 2026-11-10; see Methods)
lung_bins <- load_test_metrics("atac", root = T1000_ROOT, datasets = intersect("HUMAN_LUNG_All", contexts$Dataset),
                               approach = "bins_500bp_genomewide_top200k") %>% mutate(Approach = "Bins")
atac <- bind_rows(load_approach("peak_approach"), load_approach("bins_500bp_genomewide") %>% dplyr::filter(Dataset != "HUMAN_LUNG_All"),
                  lung_bins) %>%
  dplyr::filter(is.finite(Spearman)) %>% inner_join(contexts, by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
write.csv(atac, file.path(TABLE_DIR, "fig3_source_data.csv"), row.names = FALSE)
message("Bins present for: ", paste(unique(atac$Dataset[atac$Approach == "Bins"]), collapse = ", "))
# Models ordered by their median with peaks over all genes and contexts (legend and heatmap); boxes order within each facet
peaks <- atac %>% dplyr::filter(Approach == "Peaks")
model_order <- levels_by_median(peaks$Model_label, peaks$Spearman)
atac$Model_label <- factor(atac$Model_label, levels = model_order)
peaks$Model_label <- factor(peaks$Model_label, levels = model_order)

# a  whole tissues, b  cell types (pooled per tissue), peaks and bins
save_panel_to(model_boxes(atac %>% dplyr::filter(Level == "Tissue"),
                          "Spearman correlation distribution (whole tissues): peaks (dark), bins (light)", ylim = c(-0.5, 1),
                          y_label = "Spearman correlation per gene", base = BASE) + title_theme,
              OUT_DIR, "fig3a_atac_tissues_peaks_bins", 180, 75)
save_panel_to(model_boxes(atac %>% dplyr::filter(Level == "Cell type"),
                          "Spearman correlation distribution (cell types): peaks (dark), bins (light)", ylim = c(-0.5, 1),
                          y_label = "Spearman correlation per gene", base = BASE) + title_theme,
              OUT_DIR, "fig3b_atac_celltypes_peaks_bins", 180, 75)

# c  pooled vs within-cell-type evaluation of the whole-tissue random forest (random forest colour: pooled full, within tint)
composition <- read.csv(file.path(TABLE_DIR, "fig3_composition_per_gene.csv"), colClasses = c(Gene = "character")) %>%
  mutate(Tissue = current_tissue(Tissue)) %>% dplyr::filter(!is.na(Tissue))
EVAL_FILLS <- c(`All tissue test cells` = MODEL_COLOURS[["Random forest"]],
                `Within cell types (median)` = tint(MODEL_COLOURS["Random forest"], 0.55)[[1]])
d <- composition %>% dplyr::filter(!is.na(Within_median)) %>%
  tidyr::pivot_longer(c(Pooled, Within_median), names_to = "Evaluation", values_to = "Spearman") %>%
  mutate(Evaluation = ifelse(Evaluation == "Pooled", names(EVAL_FILLS)[1], names(EVAL_FILLS)[2]))
tissues_present <- levels(droplevels(d$Tissue))
stats <- template_box_stats(d, Spearman, Tissue, Evaluation) %>%
  mutate(x = match(as.character(Tissue), tissues_present) + ifelse(Evaluation == names(EVAL_FILLS)[1], -0.2, 0.2), fill = Evaluation)
save_panel_to(ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
                template_box_layers(stats, width = 0.36, fill_values = EVAL_FILLS) +
                scale_x_continuous(breaks = seq_along(tissues_present), labels = tissues_present) + coord_cartesian(ylim = c(-0.5, 1)) +
                labs(x = NULL, y = "Spearman correlation per gene\n(whole-tissue random forest)",
                     title = "Pooled vs within-cell-type evaluation (same model, same test cells)") +
                theme_template(BASE) + theme(legend.position = "top") + title_theme,
              SUPP_DIR, "figS_atac_pooled_vs_within", 110, 72)
# c2  pooled test Spearman against eta^2
tests <- read.csv(file.path(TABLE_DIR, "fig3_composition_controls_tests.csv")) %>%
  mutate(Tissue = current_tissue(Tissue)) %>% dplyr::filter(!is.na(Tissue)) %>%
  mutate(
         label = sprintf("ρ = %.2f\npartial ρ = %.2f", Rho_eta2, Partial_rho_eta2_all_covariates))
save_panel_to(ggplot(composition, aes(Eta2, Pooled)) +
                geom_point(size = 0.35, alpha = 0.35, colour = MODEL_COLOURS[["Random forest"]]) +
                geom_smooth(method = "loess", se = FALSE, colour = INK, linewidth = 0.5, formula = y ~ x) +
                geom_text(data = tests, aes(x = 0, y = Inf, label = label), hjust = 0, vjust = 1.2, size = 7 / .pt,
                          family = FONT, colour = INK, lineheight = 0.9) +
                facet_wrap(~ Tissue, nrow = 1) + coord_cartesian(ylim = c(-0.5, 1)) +
                labs(x = expression("Target variance between cell types ("*eta^2*")"),
                     y = "Spearman correlation per gene\n(whole-tissue random forest)",
                     title = "Spearman correlation and cell-type variation (whole tissues)") +
                theme_template(BASE) + title_theme,
              OUT_DIR, "fig3c2_atac_tissue_eta2", 180, 70)

# d  TSS window: median per context and model of the 100 sensitivity targets, then median across contexts per level
sens_contexts <- intersect(sub("\\.txt$", "", list.files(SENS_TARGETS, pattern = "\\.txt$")), INTERNAL_CONTEXTS$Dataset)
sens_targets <- bind_rows(lapply(sens_contexts, function(ds) data.frame(Dataset = ds, Gene = readLines(file.path(SENS_TARGETS, paste0(ds, ".txt"))))))
WINDOWS <- c(25, 50, 100, 250, 500, 750, 1000)
window <- bind_rows(lapply(WINDOWS, function(w) {
  load_test_metrics("atac", root = T1000_ROOT, datasets = sens_contexts, window_kb = w) %>%
    inner_join(sens_targets, by = c("Dataset", "Gene")) %>% dplyr::filter(is.finite(Spearman)) %>%
    group_by(Dataset, Model) %>% summarise(Median_Spearman = median(Spearman), N_genes = n(), .groups = "drop") %>%
    mutate(Window_kb = w)
})) %>% inner_join(INTERNAL_CONTEXTS %>% dplyr::select(Dataset, Tissue, Level), by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
# Contexts and models that ran every window
window <- window %>% group_by(Dataset, Model) %>% dplyr::filter(n_distinct(Window_kb) == length(WINDOWS)) %>% ungroup()
write.csv(window, file.path(TABLE_DIR, "fig3_window_medians.csv"), row.names = FALSE)
window_lines <- window %>% group_by(Level, Model_label, Window_kb) %>%
  summarise(Median = median(Median_Spearman), N_contexts = n_distinct(Dataset), .groups = "drop") %>%
  mutate(Level = factor(Level, levels = c("Tissue", "Cell type"),
                        labels = sprintf(c("Whole tissues (n = %d)", "Cell types (n = %d)"),
                                         c(n_distinct(window$Dataset[window$Level == "Tissue"]),
                                           n_distinct(window$Dataset[window$Level == "Cell type"])))),
         Model_label = factor(Model_label, levels = model_order))
# One panel per level, each with its own y axis (cell-type medians are far lower than whole-tissue ones)
window_panel <- function(level_index) {
  ggplot(window_lines %>% dplyr::filter(as.integer(Level) == level_index), aes(Window_kb, Median, colour = Model_label)) +
    geom_vline(xintercept = 250, linetype = "dashed", colour = INK_MUTED, linewidth = 0.3) +
    geom_line(linewidth = 0.6) + geom_point(size = 1) +
    scale_colour_manual(values = MODEL_COLOURS, name = NULL, drop = TRUE) +
    scale_x_log10(breaks = WINDOWS) +
    labs(x = "Window around the TSS (kb, log scale)", y = "Median Spearman correlation",
         title = paste0("TSS window, ", sub("^W", "w", sub("^C", "c", levels(window_lines$Level)[level_index])))) +
    theme_template(BASE) + theme(legend.position = "right", axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1)) +
    title_theme
}
# d  whole tissues (no legend), e  cell types (the shared model legend on the right)
save_panel_to(window_panel(1) + theme(legend.position = "none"), OUT_DIR, "fig3d_atac_window_tissues", 80, 70)
save_panel_to(window_panel(2), OUT_DIR, "fig3e_atac_window_celltypes", 100, 70)

# Supplementary: peaks - bins per gene by model, whole tissues and cell types
pvb <- atac %>% dplyr::select(Dataset, Tissue, Level, Model_label, Gene, Approach, Spearman) %>%
  tidyr::pivot_wider(names_from = Approach, values_from = Spearman) %>% dplyr::filter(is.finite(Peaks), is.finite(Bins)) %>%
  mutate(Spearman = Peaks - Bins)
for (lev in c("Tissue", "Cell type")) {
  save_panel_to(model_boxes(pvb %>% dplyr::filter(Level == lev),
                            sprintf("Peaks - bins, %s", ifelse(lev == "Tissue", "whole tissues", "cell types")),
                            y_label = "Peaks - bins\n(Spearman correlation per gene)", ylim = c(-0.4, 0.5), base = BASE),
                SUPP_DIR, paste0("figS_atac_peaks_minus_bins_", ifelse(lev == "Tissue", "tissues", "celltypes")), 180, 75)
}
# Supplementary: every cell type with all models (peaks)
ct_sup <- peaks %>% dplyr::filter(Level == "Cell type") %>% mutate(Tissue = paste0(Tissue, "\n", Label))
ct_sup$Tissue <- factor(ct_sup$Tissue, levels = unique(ct_sup$Tissue[order(match(sub("\n.*", "", ct_sup$Tissue), INTERNAL_TISSUES), ct_sup$Label)]))
save_panel_to(model_boxes(ct_sup, "ATAC-only prediction in each cell type (peaks)", y_label = "Spearman correlation per gene", base = BASE) +
                facet_wrap(~ Tissue, ncol = 6, scales = "free_x") +
                theme(strip.text = element_text(size = BASE - 1)),
              SUPP_DIR, "figS_atac_each_celltype_all_models", 180, 190)
# Supplementary: median test Spearman heatmap (peaks)
heat <- peaks %>% group_by(Tissue, Level, Label, Model_label) %>% summarise(Median = median(Spearman), .groups = "drop") %>%
  mutate(Context = ifelse(Level == "Tissue", paste(Tissue, "(whole tissue)"), paste0(Tissue, ": ", Label)),
         Level = factor(Level, levels = c("Tissue", "Cell type"), labels = c("Whole tissues", "Cell types"))) %>%
  arrange(Level, Tissue, Label) %>% mutate(Context = factor(Context, levels = rev(unique(Context)))) %>%
  group_by(Context) %>% mutate(Best = Median == max(Median)) %>% ungroup()
save_panel_to(ggplot(heat, aes(Model_label, Context, fill = Median)) + geom_tile(colour = "white", linewidth = 0.3) +
                geom_text(aes(label = sprintf("%.2f", Median), fontface = ifelse(Best, "bold", "plain"), colour = Median < 0.27),
                          size = 7 / .pt, family = FONT) +
                scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
                facet_grid(Level ~ ., scales = "free_y", space = "free_y") +
                scale_fill_viridis_c(limits = c(min(0, min(heat$Median)), 0.6), oob = scales::squish, name = "Median\nSpearman") +
                labs(x = NULL, y = NULL, title = "ATAC-only median Spearman correlation (peaks)") +
                theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + title_theme,
              SUPP_DIR, "figS_atac_heatmap", 130, 150)
message("Done")
