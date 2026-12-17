# Figure 5b,c and Supplementary Figures S18, S19 (generalization to another sample of the same tissue): mouse embryo
# E7.5 rep2 <-> rep1 (replicate) and human PBMC donor 1 <-> donor 2 (donor), whole tissues and matched cell types, both
# directions. Each transfer refits on the features shared by both samples, scores the test cells of the training sample
# (within sample) and the test cells of the other sample (other sample). Each predictor set comes from its own arm, with
# that arm's smoothing and target: RNA only (RNA-only arm features), ATAC only (consensus-peak features built in the
# ATAC-only arm, paper_pipeline/run_scripts/cross_sample/atac_consensus_features.sbatch) and RNA + ATAC (consensus-peak
# features of the combined arm).
# Models: random forest, ridge, XGBoost and MLP (MAIN_MODELS); the same model order in every panel (within-sample median,
# RNA only). A gene whose model predicts one value for every cell counts as
# Spearman 0; genes with constant observed values in the scored cells are left out, and so are genes whose source training
# target is constant (skipped by the random forest and linear runs) or whose predictors are all constant in the source
# training cells (no signal to learn; glmnet models absent); both are left out for every model of that transfer and arm.
# Panels (5a is a design sketch drawn outside R; 5d is drawn by 03_cross_sample/02_developmental_stages.R):
#   fig5b_cross_sample_tissues, fig5c_cross_sample_celltypes (genes of all cell types of a transfer pooled), fig5bc_legend:
#      dumbbells per transfer (2 x 2), models as rows, one per arm (RNA only blue, ATAC only orange, RNA + ATAC purple):
#      median test Spearman within sample (filled) joined to the median on the other sample (open); x fixed at 0-0.8
#   S18  figS_cross_sample_{rna_only,atac_only,rna_atac}: per arm, within and other sample per model, rows the two levels
#   S19  fig5d_cross_sample_drop: random forest, other sample - within sample per gene, median (point) and central 50%
#        and 80% of genes (bars), per transfer and arm; whole tissues and cell types side by side
# Inputs: <arm>/results/models/CROSS_DATASET/{LINEAR_AND_TREE_BASED,XGBOOST,MLP}/<train>_to_<test>/<ARM_PATHS>/HVG/
#         all_genes_cross_dataset_metrics.csv
# Outputs: figures/main/Figure_5/fig5b_*, fig5c_*, fig5bc_legend; figures/supplementary/Figure_5/figS_cross_sample_*,
#          fig5d_cross_sample_drop; tables/main/fig5_source_data.csv, fig5d_cross_sample_drop.csv
# Usage: Rscript 03_cross_sample/01_fig5_cross_sample.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# 1,000-target results folder
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
# Cross-sample results of each predictor set: arm folder and path below the transfer
ARM_PATHS <- list(`RNA only` = c("scRNA_only", "pca/rna_only/mode_refit"),
                  `ATAC only` = c("scATAC_only", "lsi/peak_consensus/mode_refit"),
                  `RNA + ATAC` = c("scRNA_scATAC", "pca_lsi/k20/w250kb_hvg1000/*/peak_consensus/peak_consensus"))
# Model family folders of the cross-sample results
CROSS_FAMILIES <- c("LINEAR_AND_TREE_BASED", "XGBOOST", "MLP")
# Cross-sample results folder of an arm and model family
cross_root <- function(arm, fam = "LINEAR_AND_TREE_BASED") file.path(T1000, arm, "results/models/CROSS_DATASET", fam)
# Models of the main panels
MAIN_MODELS <- c("RandomForest", "Ridge", "XGBoost", "MLP")
# Output folders: tables, main Figure 5, supplementary
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
OUT_DIR <- file.path(FIG_ROOT, "figures", "main", "Figure_5")
SUPP_DIR <- supp_dir(5)
# Test mode: FIG_TEST_DIR set -> every figure and table goes there instead
if (nzchar(Sys.getenv("FIG_TEST_DIR"))) { TABLE_DIR <- OUT_DIR <- SUPP_DIR <- Sys.getenv("FIG_TEST_DIR"); dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE) }
# Base font size (pt) and the centered plain title used in every panel
BASE <- 8
title_theme <- theme(plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5))
# Sample of each dataset prefix, for the transfer labels
SAMPLES <- c(E7.5_rep2 = "Embryo rep2", E7.5_rep1 = "Embryo rep1", PBMC_10K_D1 = "PBMC D1", PBMC_10K_D2 = "PBMC D2")
# Transfers in tissue order, the benchmark sample's direction first
TRANSFER_ORDER <- c("Embryo rep2 → rep1", "Embryo rep1 → rep2", "PBMC D1 → D2", "PBMC D2 → D1")
# Display names of the two scored splits
SPLIT_LABELS <- c(SourceTest = "Within sample", ExternalTest = "Other sample")
# Arm colours (figure_utils.R, as in Figure 8), with a brighter RNA + ATAC colour (purple) as in 5d
# (03_cross_sample/02_developmental_stages.R)
ARM_COLOURS <- FEATURE_ARM_COLOURS
ARM_COLOURS[["RNA + ATAC"]] <- "#984ea3"
# Display names of the two levels
LEVELS <- c(Tissue = "Whole tissues", `Cell type` = "Cell types")

# Metrics of every same-tissue transfer between the samples above (all predictor sets present)
transfers <- unique(unlist(lapply(ARM_PATHS, function(a) lapply(CROSS_FAMILIES, function(fam) list.files(cross_root(a[1], fam))))))
# Sample prefix of a dataset name (NA if not in SAMPLES)
prefix_of <- function(ds) names(SAMPLES)[vapply(names(SAMPLES), function(p) startsWith(ds, p), logical(1))][1]
# Within- and other-sample scores of one transfer folder (<train>_to_<test>), all arms and model families
read_transfer <- function(tr) {
  parts <- strsplit(tr, "_to_")[[1]]
  # Transfers with a sample outside the list (BMMC, PBMC <-> BMMC) are skipped
  if (any(is.na(sapply(parts, prefix_of)))) return(NULL)
  bind_rows(lapply(ARM_PATHS, function(a) {
    # Genes the random forest run skipped because the source training target is constant: left out for every model
    st <- Sys.glob(file.path(cross_root(a[1]), tr, a[2], "HVG/processing_status.csv"))
    zero <- if (length(st)) with(read.csv(st[1], colClasses = c(Gene = "character")), Gene[Status == "failed" & grepl("Zero variance in source training labels", Error)]) else character(0)
    # Genes whose predictors are all constant in the source training cells (one random forest prediction for every
    # training cell while the target varies): left out for every model, as in the within-sample ATAC-only results
    lt <- Sys.glob(file.path(cross_root(a[1]), tr, a[2], "HVG/all_genes_cross_dataset_metrics.csv"))
    flat <- if (length(lt)) with(read.csv(lt[1], colClasses = c(Gene = "character")),
                                 Gene[Model == "RandomForest" & Split == "SourceTrain" & !is.finite(Spearman) & is.finite(R2)]) else character(0)
    if (length(flat)) message(sprintf("%s %s: constant predictors in the source training cells, left out: %s", names(ARM_PATHS)[sapply(ARM_PATHS, identical, a)],
                                      tr, paste(flat, collapse = ", ")))
    # All genes to leave out for this arm and transfer
    zero <- c(zero, flat)
    # Combined table of each model family (a transfer still running in chunks has none yet and is left out)
    bind_rows(lapply(CROSS_FAMILIES, function(fam) {
      f <- Sys.glob(file.path(cross_root(a[1], fam), tr, a[2], "HVG/all_genes_cross_dataset_metrics.csv"))
      if (length(f) == 0) return(NULL)
      read.csv(f[1], colClasses = c(Gene = "character")) %>% dplyr::filter(Split %in% names(SPLIT_LABELS), !Gene %in% zero) %>%
        dplyr::select(Model, Split, Gene, Spearman, R2)
    })) %>% mutate(Constant_target_genes = length(zero))
  }), .id = "Predictors") %>% mutate(Train = parts[1], Test = parts[2])
}
# Constant prediction (Spearman undefined, R2 defined) counts as Spearman 0; constant observed values (R2 undefined) are dropped
cross <- bind_rows(lapply(transfers, read_transfer))
# Log the number of left-out genes per arm and transfer, then drop the count column
message("Genes left out for a constant source training target (per arm and transfer): ",
        paste(with(distinct(cross, Predictors, Train, Test, Constant_target_genes) %>% dplyr::filter(Constant_target_genes > 0),
                   sprintf("%s %s->%s %d", Predictors, Train, Test, Constant_target_genes)), collapse = "; "))
cross <- cross %>% dplyr::select(-Constant_target_genes)
# Log the constant-prediction and constant-observed counts, then apply the rule above
message("Constant predictions set to Spearman 0: ", sum(!is.finite(cross$Spearman) & is.finite(cross$R2)),
        "; dropped (constant observed values): ", sum(!is.finite(cross$Spearman) & !is.finite(cross$R2)))
cross <- cross %>% mutate(Spearman = ifelse(!is.finite(Spearman) & is.finite(R2), 0, Spearman)) %>%
  dplyr::filter(is.finite(Spearman)) %>% dplyr::select(-R2)
# The reference-sample context of each transfer (the training dataset of the benchmark sample, or the test dataset)
ref_context <- function(train, test) ifelse(train %in% INTERNAL_CONTEXTS$Dataset, train, test)
# Transfer label, split and model display names, tissue/level/label of the reference context
cross <- cross %>%
  mutate(Context = ref_context(Train, Test),
         Transfer = sprintf("%s → %s", SAMPLES[sapply(Train, prefix_of)], sub("^Embryo |^PBMC ", "", SAMPLES[sapply(Test, prefix_of)])),
         Split = factor(SPLIT_LABELS[Split], levels = SPLIT_LABELS),
         Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)]) %>%
  inner_join(INTERNAL_CONTEXTS %>% dplyr::select(Context = Dataset, Tissue, Level, Label), by = "Context") %>%
  mutate(Level = factor(LEVELS[as.character(Level)], levels = LEVELS))
# Source-data table saved; transfers ordered as TRANSFER_ORDER
write.csv(cross, file.path(TABLE_DIR, "fig5_source_data.csv"), row.names = FALSE)
message("Transfers: ", n_distinct(paste(cross$Train, cross$Test)), "; predictor sets: ", paste(unique(cross$Predictors), collapse = ", "))
cross$Transfer <- factor(cross$Transfer, levels = TRANSFER_ORDER)
# Models and transfers with results, per arm and family
print(cross %>% count(Predictors, Model, Level, Transfer) %>% tidyr::pivot_wider(names_from = Transfer, values_from = n), n = 100)
# One model order for every panel: within-sample median with RNA only (the arm with every model)
model_order <- with(cross %>% dplyr::filter(Predictors == "RNA only", Split == "Within sample"), levels_by_median(Model_label, Spearman))
cross$Model_label <- factor(cross$Model_label, levels = model_order)
# Main panels: the four models only, in the same order
main_order <- model_order[model_order %in% MODEL_INFO$Label[MODEL_INFO$Model %in% MAIN_MODELS]]
cross_main <- cross %>% dplyr::filter(Model %in% MAIN_MODELS) %>% mutate(Model_label = factor(as.character(Model_label), levels = main_order))

# S18: within and other sample side by side per model (other sample in the tint); rows levels, columns transfers
split_boxes <- function(d, title) {
  # Box statistics per level, transfer, model and split; within sample left of the model position, other sample right
  stats <- template_box_stats(d, Spearman, Level, Transfer, Model_label, Split) %>%
    mutate(fill = model_fill(Model_label, ifelse(Split == "Other sample", "Bins", "Peaks")),
           x = as.integer(Model_label) + ifelse(Split == "Other sample", 0.2, -0.2))
  # Boxes with a zero line, model names on x, y from -0.5 to 1
  ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
    template_box_layers(stats, width = 0.36, fill_values = MODEL_FILLS) +
    scale_x_continuous(breaks = seq_along(levels(d$Model_label)), labels = levels(d$Model_label), expand = expansion(add = 0.5)) +
    facet_grid(Level ~ Transfer) + coord_cartesian(ylim = c(-0.5, 1)) +
    labs(x = NULL, y = "Spearman correlation per gene", title = title, caption = "Model colour: within sample; light: other sample") +
    theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none",
                                 plot.caption = element_text(size = 7)) + title_theme
}
# One S18 page per arm: arm name and file-name suffix
panels <- list(b = c("RNA only", "rna_only"), c = c("ATAC only", "atac_only"), d = c("RNA + ATAC", "rna_atac"))
for (p in names(panels)) {
  # The four models of the main panels only
  d <- cross_main %>% dplyr::filter(Predictors == panels[[p]][1])
  if (!nrow(d)) { message("No results yet for ", panels[[p]][1]); next }
  # Height (mm) for two level rows or one; saved 180 mm wide
  h <- if (n_distinct(d$Level) > 1) 105 else 62
  save_panel_to(split_boxes(d, sprintf("%s: within sample and other sample", panels[[p]][1])),
                SUPP_DIR, sprintf("figS_cross_sample_%s", panels[[p]][2]), 180, h)
}

# Figure 5b,c (2 x 2 transfers, half width so b and c sit side by side): per transfer, models as rows and the three arms
# offset within each row; each arm's median test Spearman within sample (filled point) joined to its median on the other
# sample (open point)
arm_dumbbells <- function(d, title, ord = levels(d$Model_label)) {
  # Arms present; medians per transfer, model, arm and split, one column per split
  arms <- intersect(names(ARM_COLOURS), unique(d$Predictors))
  med <- d %>% group_by(Transfer, Model_label, Predictors, Split) %>% summarise(med = median(Spearman), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = Split, values_from = med) %>%
    mutate(Predictors = factor(Predictors, levels = arms),
           # Models top to bottom in the shared order; arms offset within a row, RNA only on top
           y = (length(ord) + 1 - match(as.character(Model_label), ord)) + (2 - as.integer(Predictors)) * 0.22)
  # Segment from within to other sample, filled and open end points; arm colours, split shapes
  ggplot(med) +
    geom_segment(aes(x = `Within sample`, xend = `Other sample`, y = y, yend = y, colour = Predictors), linewidth = 0.5, alpha = 0.8) +
    geom_point(aes(x = `Within sample`, y = y, colour = Predictors, shape = "Within sample"), size = 1.1, stroke = 0.45) +
    geom_point(aes(x = `Other sample`, y = y, colour = Predictors, shape = "Other sample"), size = 1.1, stroke = 0.45, fill = "white") +
    scale_shape_manual(values = c(`Within sample` = 16, `Other sample` = 21), breaks = SPLIT_LABELS, name = NULL) +
    scale_colour_manual(values = ARM_COLOURS[arms], limits = arms, name = NULL) +
    guides(colour = guide_legend(nrow = 1, order = 1), shape = guide_legend(nrow = 1, order = 2)) +
    # Model names on y; one facet per transfer (2 x 2)
    scale_y_continuous(breaks = rev(seq_along(ord)), labels = ord, expand = expansion(add = 0.35)) +
    facet_wrap(~ Transfer, nrow = 2) +
    # Same fixed range in both levels, so changes are drawn to the same scale
    scale_x_continuous(limits = c(0, 0.8), breaks = seq(0, 0.6, 0.2), expand = expansion(mult = c(0.01, 0.02))) +
    labs(x = "Median Spearman correlation per gene", y = NULL, title = title) +
    theme_template(BASE) + theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
                                 legend.margin = margin(0, 0, 0, 0),
                                 panel.grid.major.y = element_line(colour = "#ececec", linewidth = 0.3),
                                 plot.caption = element_text(size = 7)) + title_theme
}
# Models of each level ranked best to worst (top to bottom) by the RNA-only within-sample median over all transfers
level_order <- function(d) with(d %>% dplyr::filter(Predictors == "RNA only", Split == "Within sample"),
                                levels_by_median(as.character(Model_label), Spearman))
for (lv in c("Whole tissues", "Cell types")) {
  # Main-model results of the level; model order logged; dumbbell panel
  d <- cross_main %>% dplyr::filter(Level == lv)
  message(lv, " model order: ", paste(level_order(d), collapse = " > "))
  p <- arm_dumbbells(d, sprintf("Cross-sample generalization (%s)", tolower(lv)), ord = level_order(d))
  # Panels without legend (one shared legend strip, below)
  save_panel_to(p + theme(legend.position = "none"),
                OUT_DIR, ifelse(lv == "Whole tissues", "fig5b_cross_sample_tissues", "fig5c_cross_sample_celltypes"), 90, 80)
}
# Shared legend of b and c (feature sets, within and other sample) on one line, for placing above both panels
legend_grob <- function(p) {
  # Build the plot and take its (non-empty) legend box
  g <- ggplotGrob(p + theme(legend.position = "top", legend.box = "horizontal"))
  g$grobs[[which(grepl("guide-box", g$layout$name) & !vapply(g$grobs, inherits, logical(1), "zeroGrob"))[1]]]
}
# Legend from the last panel, saved 180 x 8 mm
save_panel_to(legend_grob(p), OUT_DIR, "fig5bc_legend", 180, 8)

# S19: random forest, other sample - within sample per gene, by predictor set (median and central 50% / 80% of genes)
# Per gene: other sample - within sample (genes scored in both)
rf <- cross %>% dplyr::filter(Model == "RandomForest") %>% dplyr::select(Transfer, Level, Predictors, Split, Gene, Train, Test, Spearman) %>%
  tidyr::pivot_wider(names_from = Split, values_from = Spearman) %>% mutate(Drop = `Other sample` - `Within sample`) %>%
  dplyr::filter(is.finite(Drop)) %>% mutate(Predictors = factor(Predictors, levels = names(ARM_COLOURS)))
# 10th, 25th, 50th, 75th, 90th percentiles per level, transfer and arm; table saved
drop_q <- rf %>% group_by(Level, Transfer, Predictors) %>%
  summarise(q10 = quantile(Drop, 0.10), q25 = quantile(Drop, 0.25), Median = median(Drop), q75 = quantile(Drop, 0.75),
            q90 = quantile(Drop, 0.90), Genes = n(), .groups = "drop")
write.csv(drop_q, file.path(TABLE_DIR, "fig5d_cross_sample_drop.csv"), row.names = FALSE)
# Arms side by side within a transfer row; thin bar 80%, thick bar 50%, open point median
dodge <- position_dodge(width = 0.6)
save_panel_to(ggplot(drop_q, aes(y = Transfer, colour = Predictors)) +
                geom_vline(xintercept = 0, colour = INK_MUTED, linewidth = 0.3) +
                geom_linerange(aes(xmin = q10, xmax = q90), linewidth = 0.6, alpha = 0.5, position = dodge) +
                geom_linerange(aes(xmin = q25, xmax = q75), linewidth = 1.6, position = dodge) +
                geom_point(aes(x = Median), shape = 21, fill = "white", size = 1.4, stroke = 0.6, position = dodge) +
                scale_colour_manual(values = ARM_COLOURS, name = NULL, drop = FALSE) +
                scale_y_discrete(limits = rev(TRANSFER_ORDER)) +
                # Whole tissues and cell types side by side; feature-set colours as in b and c (shared legend)
                facet_wrap(~ Level, nrow = 1) +
                labs(x = "Other sample - within sample (Spearman correlation per gene)", y = NULL,
                     title = "Change on the other sample (random forest)") +
                theme_template(BASE) + theme(legend.position = "none") + title_theme,
              SUPP_DIR, "fig5d_cross_sample_drop", 180, 55)  # Supplementary Figure S19 (Figure 5d is the time course)
print(drop_q %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 50)
message("Done")
