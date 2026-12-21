# Figure 3 and Supplementary Figures S11, S14 and S15 (ATAC-only models, main analysis at the default parameters).
# One colour per model: called peaks in the full colour, 500-bp bins in a lighter tint; models ordered by their median
# with peaks within each facet (highest first). Whole-lung bins use the LSI on the ~200,000 most accessible bins.
#   a, b     per-gene test Spearman by model, peaks and bins: whole tissues (a), cell types pooled per tissue (b)
#   c        whole tissues: per-gene random forest test Spearman against eta^2 (share of target variance between cell
#            types), with Spearman and partial Spearman correlations (02_main_benchmark/18_atac_composition_controls.R)
#   d, e     TSS window: median test Spearman across populations per model (peaks, the 100 sensitivity targets of each
#            population), whole tissues (d) and cell types (e)
#   S11      every cell type, all models (peaks)
#   S14      peaks minus bins per gene by model, whole tissues and cell types
#   S15      whole-tissue random forest scored over all tissue test cells and within each cell type's test cells
#            (02_main_benchmark/17_atac_composition.R)
# Inputs: per-gene test metrics (load_test_metrics); tables/targets1000_preliminary/targets1000_complete_contexts.csv
#         (02_main_benchmark/01_targets_preliminary.R); tables/main/fig3_composition_per_gene.csv
#         (02_main_benchmark/17_atac_composition.R), fig3_composition_controls_tests.csv
#         (02_main_benchmark/18_atac_composition_controls.R); sensitivity runs (window) and their target lists
# Outputs: figures/main/Figure_3/fig3a_atac_tissues_peaks_bins, fig3b_atac_celltypes_peaks_bins, fig3c2_atac_tissue_eta2,
#          fig3d_atac_window_tissues, fig3e_atac_window_celltypes; figures/supplementary/Figure_3/figS_atac_pooled_vs_within,
#          figS_atac_peaks_minus_bins_{tissues,celltypes}, figS_atac_each_celltype_all_models (.pdf/.png);
#          tables/main/fig3_source_data.csv, fig3_window_medians.csv
# Usage: Rscript 02_main_benchmark/06_fig3_atac_only.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Results of the main runs and the folders this script reads and writes
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
PRELIM_TABLES <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
OUT_DIR <- file.path(FIG_ROOT, "figures", "main", "Figure_3")
SUPP_DIR <- supp_dir(3)
# Target lists of the sensitivity runs (100 targets per population)
SENS_TARGETS <- file.path(RUNS_ROOT, "sensitivity_runs", "targets1000", "target_genes")
# Base font size (pt) and plain centred panel titles
BASE <- 8
title_theme <- theme(plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5))

# Per-gene ATAC-only test Spearman, peaks and bins, of the populations whose ATAC-only run is complete
complete <- read.csv(file.path(PRELIM_TABLES, "targets1000_complete_contexts.csv")) %>% dplyr::filter(Arm == "ATAC-only")
contexts <- INTERNAL_CONTEXTS %>% dplyr::filter(Dataset %in% complete$Dataset)
message("Contexts: ", nrow(contexts), " (missing: ", paste(setdiff(INTERNAL_CONTEXTS$Dataset, contexts$Dataset), collapse = ", "), ")")
# ATAC-only test metrics of one feature approach, labelled Peaks or Bins
load_approach <- function(approach) {
  load_test_metrics("atac", root = T1000_ROOT, datasets = contexts$Dataset, approach = approach) %>%
    mutate(Approach = ifelse(approach == "peak_approach", "Peaks", "Bins"))
}
# Whole lung: bins with the LSI on the ~200,000 most accessible bins (see Methods)
lung_bins <- load_test_metrics("atac", root = T1000_ROOT, datasets = intersect("HUMAN_LUNG_All", contexts$Dataset),
                               approach = "bins_500bp_genomewide_top200k") %>% mutate(Approach = "Bins")
# Peaks and bins of every population (whole-lung bins from the top-200k run), finite scores, with population annotations
atac <- bind_rows(load_approach("peak_approach"), load_approach("bins_500bp_genomewide") %>% dplyr::filter(Dataset != "HUMAN_LUNG_All"),
                  lung_bins) %>%
  dplyr::filter(is.finite(Spearman)) %>% inner_join(contexts, by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
write.csv(atac, file.path(TABLE_DIR, "fig3_source_data.csv"), row.names = FALSE)
message("Bins present for: ", paste(unique(atac$Dataset[atac$Approach == "Bins"]), collapse = ", "))
# Models ordered by their median with peaks over all genes and populations (window legend); boxes order within each facet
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

# S15  pooled vs within-cell-type evaluation of the whole-tissue random forest (pooled: full colour, within: tint)
# Per whole-tissue gene: pooled and within-cell-type Spearman and eta^2 (17_atac_composition.R)
composition <- read.csv(file.path(TABLE_DIR, "fig3_composition_per_gene.csv"), colClasses = c(Gene = "character")) %>%
  mutate(Tissue = current_tissue(Tissue)) %>% dplyr::filter(!is.na(Tissue))
# Fills of the two evaluations
EVAL_FILLS <- c(`All tissue test cells` = MODEL_COLOURS[["Random forest"]],
                `Within cell types (median)` = tint(MODEL_COLOURS["Random forest"], 0.55)[[1]])
# One row per gene and evaluation; boxes side by side per tissue (pooled left, within right)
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
# c  pooled test Spearman against eta^2
# Spearman and partial Spearman (all covariates) of eta^2 per tissue, shown at the top left of each facet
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

# d, e  TSS window: median per population and model of the 100 sensitivity targets, then median across populations per level
# Main-analysis populations with a sensitivity target list, and their targets
sens_contexts <- intersect(sub("\\.txt$", "", list.files(SENS_TARGETS, pattern = "\\.txt$")), INTERNAL_CONTEXTS$Dataset)
sens_targets <- bind_rows(lapply(sens_contexts, function(ds) data.frame(Dataset = ds, Gene = readLines(file.path(SENS_TARGETS, paste0(ds, ".txt"))))))
# Windows tested (kb; 250 = default), and the median test Spearman per population, model and window
WINDOWS <- c(25, 50, 100, 250, 500, 750, 1000)
window <- bind_rows(lapply(WINDOWS, function(w) {
  load_test_metrics("atac", root = T1000_ROOT, datasets = sens_contexts, window_kb = w) %>%
    inner_join(sens_targets, by = c("Dataset", "Gene")) %>% dplyr::filter(is.finite(Spearman)) %>%
    group_by(Dataset, Model) %>% summarise(Median_Spearman = median(Spearman), N_genes = n(), .groups = "drop") %>%
    mutate(Window_kb = w)
})) %>% inner_join(INTERNAL_CONTEXTS %>% dplyr::select(Dataset, Tissue, Level), by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
# Populations and models that ran every window
window <- window %>% group_by(Dataset, Model) %>% dplyr::filter(n_distinct(Window_kb) == length(WINDOWS)) %>% ungroup()
write.csv(window, file.path(TABLE_DIR, "fig3_window_medians.csv"), row.names = FALSE)
# Median across populations per level, model and window; level labels with the number of populations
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

# S14  peaks - bins per gene by model, whole tissues and cell types
# Genes scored with both peaks and bins; Spearman = peaks - bins
pvb <- atac %>% dplyr::select(Dataset, Tissue, Level, Model_label, Gene, Approach, Spearman) %>%
  tidyr::pivot_wider(names_from = Approach, values_from = Spearman) %>% dplyr::filter(is.finite(Peaks), is.finite(Bins)) %>%
  mutate(Spearman = Peaks - Bins)
for (lev in c("Tissue", "Cell type")) {
  save_panel_to(model_boxes(pvb %>% dplyr::filter(Level == lev),
                            sprintf("Peaks - bins, %s", ifelse(lev == "Tissue", "whole tissues", "cell types")),
                            y_label = "Peaks - bins\n(Spearman correlation per gene)", ylim = c(-0.4, 0.5), base = BASE),
                SUPP_DIR, paste0("figS_atac_peaks_minus_bins_", ifelse(lev == "Tissue", "tissues", "celltypes")), 180, 75)
}
# S11  every cell type with all models (peaks)
# One facet per cell type ("tissue / cell type"), in tissue then label order
ct_sup <- peaks %>% dplyr::filter(Level == "Cell type") %>% mutate(Tissue = paste0(Tissue, "\n", Label))
ct_sup$Tissue <- factor(ct_sup$Tissue, levels = unique(ct_sup$Tissue[order(match(sub("\n.*", "", ct_sup$Tissue), INTERNAL_TISSUES), ct_sup$Label)]))
save_panel_to(model_boxes(ct_sup, "ATAC-only prediction in each cell type (peaks)", y_label = "Spearman correlation per gene", base = BASE) +
                facet_wrap(~ Tissue, ncol = 6, scales = "free_x") +
                theme(strip.text = element_text(size = BASE - 1)),
              SUPP_DIR, "figS_atac_each_celltype_all_models", 180, 190)
message("Done")
