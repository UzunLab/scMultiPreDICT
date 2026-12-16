# Main Figure 2 (RNA only) of the internal benchmark, current design: 5 tissues (no BMMC), 1,000-target runs, default
# parameters, one colour per model, boxes ordered by median (highest first). Each panel is saved on its own; options
# kept for the final choice are saved with an "_opt" suffix.
#   a        whole tissues: per-gene test Spearman by model, one facet per tissue (models ordered by median within each tissue)
#   b        cell types: genes of all cell types of a tissue pooled, by model, with each cell type's median as a point
#   b_opt1   as b without the points
#   b_opt2   per-cell-type medians by model, all cell types in one panel
#   c        tissue-level driver: per gene, whole-tissue random forest test Spearman against eta^2 (share of the target's
#            training variance between cell-type means, RNA-only smoothed target), one facet per tissue
#   d        each cell type: random forest and MLP per-gene test Spearman (cell types ordered by RF median within tissue)
#   d_opt1   as d, random forest only
#   e, f     drivers, cell types and whole tissues: random forest median per context against median RNA UMI per training
#            cell (e) and against the median share of target variance between subclusters (cell types,
#            02_main_benchmark/03_targets_gene_checks.R) or between cell types (whole tissues, eta^2) (f)
#   supplementary: every cell type with all models; median test Spearman heatmap (contexts x models); per-gene eta^2
#            panel (c) and sequencing-depth panels (e), saved as figS_rna_tissue_eta2 and figS_rna_{celltype,tissue}_depth
# Inputs: per-gene test metrics (load_test_metrics), targets1000_complete_contexts.csv (02_main_benchmark/01_targets_preliminary.R), targets1000_G_context_checks.csv
#         (02_main_benchmark/03_targets_gene_checks.R), RNA-only training predictions and split-object cell-type labels of the whole tissues (eta^2)
# Outputs: figures/main/Figure_2/fig2<panel>_*.pdf/png; figures/supplementary/Figure_2/figS_rna_*.pdf/png;
#          tables/main/fig2_source_data.csv, fig2_eta2_per_gene.csv, fig2_tissue_umi.csv, fig2_celltype_drivers.csv,
#          fig2_tissue_drivers.csv
# Usage: Rscript 02_main_benchmark/04_fig2_rna_only.R   (as a job the first time: eta^2 reads the training predictions)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(ggrepel); library(data.table) })

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
PRELIM_TABLES <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
OUT_DIR <- file.path(FIG_ROOT, "figures", "main", "Figure_2")
SUPP_DIR <- supp_dir(2)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SUPP_DIR, recursive = TRUE, showWarnings = FALSE)
BASE <- 7

title_theme <- theme(plot.title = element_text(face = "bold", size = BASE + 1))
panel_theme <- theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  title_theme

# Per-gene RNA-only test Spearman of the contexts whose RNA-only run is complete (script 02_main_benchmark/01_targets_preliminary.R)
complete <- read.csv(file.path(PRELIM_TABLES, "targets1000_complete_contexts.csv")) %>% dplyr::filter(Arm == "RNA-only")
contexts <- INTERNAL_CONTEXTS %>% dplyr::filter(Dataset %in% complete$Dataset)
message("Contexts: ", nrow(contexts), " (missing: ", paste(setdiff(INTERNAL_CONTEXTS$Dataset, contexts$Dataset), collapse = ", "), ")")
rna <- load_test_metrics("rna", root = T1000_ROOT, datasets = contexts$Dataset) %>%
  dplyr::filter(is.finite(Spearman)) %>% inner_join(contexts, by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
write.csv(rna, file.path(TABLE_DIR, "fig2_source_data.csv"), row.names = FALSE)
# Models ordered by their median over all genes and contexts (heatmap columns); box panels order models within each facet
model_order <- levels_by_median(rna$Model_label, rna$Spearman)
rna$Model_label <- factor(rna$Model_label, levels = model_order)

# a  whole tissues
save_panel_to(model_boxes(rna %>% dplyr::filter(Level == "Tissue"), "RNA-only prediction in whole tissues"),
           OUT_DIR, "fig2a_rna_tissues", 180, 65)

# b  cell types pooled per tissue, each cell type's median as a point
ct <- rna %>% dplyr::filter(Level == "Cell type")
ct_medians <- ct %>% group_by(Dataset, Tissue, Label, Model_label) %>% summarise(Median = median(Spearman), .groups = "drop")
save_panel_to(model_boxes(ct, "RNA-only prediction in cell types (points: cell-type medians)") +
             geom_point(data = ct_medians %>% inner_join(facet_model_positions(ct) %>% dplyr::select(Tissue, Model_label, pos),
                                                         by = c("Tissue", "Model_label")),
                        aes(x = pos, y = Median), shape = 21, size = 0.9, stroke = 0.3,
                        fill = "white", colour = INK, position = position_jitter(width = 0.15, height = 0, seed = 1)),
           OUT_DIR, "fig2b_rna_celltypes", 180, 65)
save_panel_to(model_boxes(ct, "RNA-only prediction in cell types"), OUT_DIR, "fig2b_opt1_rna_celltypes_boxes", 180, 65)
# Models ordered by the median of the cell-type medians
med_order <- levels_by_median(ct_medians$Model_label, ct_medians$Median)
ct_medians$x <- match(as.character(ct_medians$Model_label), med_order)
stats <- template_box_stats(ct_medians, Median, Model_label) %>%
  mutate(fill = as.character(Model_label), x = match(as.character(Model_label), med_order))
save_panel_to(ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
             scale_x_continuous(breaks = seq_along(med_order), labels = med_order, expand = expansion(add = 0.5)) +
             template_box_layers(stats, width = 0.7, fill_values = MODEL_COLOURS) +
             geom_point(data = ct_medians, aes(x = x, y = Median, shape = Tissue), size = 0.9, colour = INK,
                        position = position_jitter(width = 0.12, height = 0, seed = 1)) +
             scale_shape_manual(values = c(16, 17, 15, 3, 4), name = NULL) + coord_cartesian(ylim = c(0, 1)) +
             labs(x = NULL, y = "Median test Spearman\nper cell type",
                  title = sprintf("RNA-only, cell types (n = %d)", n_distinct(ct_medians$Dataset))) +
             panel_theme + theme(legend.position = "right"),
           OUT_DIR, "fig2b_opt2_rna_celltype_medians", 120, 65)

# c  tissue-level driver: eta^2 of each whole-tissue target from the RNA-only training targets and cell-type labels
ETA2_FILE <- file.path(TABLE_DIR, "fig2_eta2_per_gene.csv")
UMI_FILE <- file.path(TABLE_DIR, "fig2_tissue_umi.csv")
# Whole tissues not yet in the eta^2 / UMI tables are added (e.g. a tissue whose runs finished later)
tissues <- contexts$Dataset[contexts$Level == "Tissue"]
done_eta2 <- if (file.exists(ETA2_FILE)) unique(read.csv(ETA2_FILE)$Dataset) else character(0)
done_umi <- if (file.exists(UMI_FILE)) read.csv(UMI_FILE)$Dataset else character(0)
todo <- union(setdiff(tissues, done_eta2), setdiff(tissues, done_umi))
if (length(todo)) {
  new <- lapply(todo, function(ds) {
    message("eta2 / UMI ", ds)
    obj <- readRDS(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/splits", ds, paste0(ds, "_seurat_obj_with_splits.rds")))
    md <- obj@meta.data
    # Median RNA UMI per training cell, as for the cell types (02_main_benchmark/03_targets_gene_checks.R)
    counts <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
    umi <- median(Matrix::colSums(counts[, rownames(md)[md$data_split == "train"], drop = FALSE]))
    rm(obj, counts); gc()
    labels <- setNames(as.character(if ("celltype" %in% names(md)) md$celltype else md$cell_type), rownames(md))
    labels[labels %in% UNLABELLED] <- NA
    model_dir <- Sys.glob(file.path(T1000_ROOT, "scRNA_only/results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath("rna")))[1]
    genes <- rna$Gene[rna$Dataset == ds & rna$Model == "RandomForest"]
    e <- if (ds %in% done_eta2) NULL else rbindlist(lapply(genes, function(g) {
      f <- file.path(model_dir, g, "predictions_train.csv")
      if (!file.exists(f)) return(NULL)
      tr <- fread(f, select = 1:2, col.names = c("cell", "actual"))[, Celltype := labels[cell]][!is.na(Celltype)]
      ss_tot <- sum((tr$actual - mean(tr$actual))^2)
      ss_between <- tr[, .(n = .N, m = mean(actual)), by = Celltype][, sum(n * (m - mean(tr$actual))^2)]
      data.table(Dataset = ds, Gene = g, Eta2 = if (ss_tot > 0) ss_between / ss_tot else NA_real_)
    }))
    list(eta2 = e, umi = data.table(Dataset = ds, Median_UMI_per_cell = umi))
  })
  eta2_new <- rbindlist(lapply(new, `[[`, "eta2"))
  if (nrow(eta2_new)) fwrite(eta2_new, ETA2_FILE, append = file.exists(ETA2_FILE))
  umi_new <- rbindlist(lapply(new, `[[`, "umi"))[!Dataset %in% done_umi]
  if (nrow(umi_new)) fwrite(umi_new, UMI_FILE, append = file.exists(UMI_FILE))
}
eta2 <- read.csv(ETA2_FILE, colClasses = c(Gene = "character")) %>%
  inner_join(rna %>% dplyr::filter(Level == "Tissue", Model == "RandomForest") %>% dplyr::select(Dataset, Tissue, Gene, Spearman),
             by = c("Dataset", "Gene")) %>% dplyr::filter(is.finite(Eta2))
eta2_rho <- eta2 %>% group_by(Tissue) %>%
  summarise(label = sprintf("ρ = %.2f", cor(Eta2, Spearman, method = "spearman")), .groups = "drop")
save_panel_to(ggplot(eta2, aes(Eta2, Spearman)) +
             geom_point(size = 0.35, alpha = 0.35, colour = MODEL_COLOURS[["Random forest"]]) +
             geom_smooth(method = "loess", se = FALSE, colour = INK, linewidth = 0.5, formula = y ~ x) +
             geom_text(data = eta2_rho, aes(x = -Inf, y = Inf, label = label), hjust = -0.1, vjust = 1.3, size = 2,
                       family = FONT, colour = INK) +
             facet_wrap(~ Tissue, nrow = 1) + coord_cartesian(ylim = c(-0.5, 1)) +
             labs(x = expression("Target variance between cell types ("*eta^2*")"),
                  y = "Test Spearman per gene\n(random forest)", title = "Whole tissues: predictability and cell-type variation") +
             theme_template(BASE) + title_theme,
           SUPP_DIR, "figS_rna_tissue_eta2", 180, 62)

# d  each cell type: random forest and MLP, cell types ordered by random forest median within each tissue
save_panel_to(celltype_strip(ct, c("Random forest", "MLP"), "RNA-only random forest and MLP in each cell type"), OUT_DIR, "fig2d_rna_each_celltype_rf_mlp", 180, 80)
save_panel_to(celltype_strip(ct, "Random forest", "RNA-only random forest in each cell type"), OUT_DIR, "fig2d_opt1_rna_each_celltype_rf", 180, 75)

# e, f  cell-type-level drivers: random forest median per cell type against depth and subcluster structure
drivers <- ct_medians %>% dplyr::filter(Model_label == "Random forest") %>%
  inner_join(read.csv(file.path(PRELIM_TABLES, "targets1000_G_context_checks.csv")), by = "Dataset")
write.csv(drivers, file.path(TABLE_DIR, "fig2_celltype_drivers.csv"), row.names = FALSE)
# Whole tissues: random forest median against median RNA UMI per training cell and median eta^2 (variance between cell types)
tissue_drivers <- rna %>% dplyr::filter(Level == "Tissue", Model_label == "Random forest") %>%
  group_by(Dataset, Tissue, Label) %>% summarise(Median = median(Spearman), .groups = "drop") %>%
  inner_join(read.csv(UMI_FILE), by = "Dataset") %>%
  inner_join(eta2 %>% group_by(Dataset) %>% summarise(Median_eta2 = median(Eta2), .groups = "drop"), by = "Dataset") %>%
  mutate(Label = as.character(Tissue))
write.csv(tissue_drivers, file.path(TABLE_DIR, "fig2_tissue_drivers.csv"), row.names = FALSE)
driver_panel <- function(d, x, x_label, title) {
  rho <- cor(d[[x]], d$Median, method = "spearman")
  ggplot(d, aes(.data[[x]], Median, colour = Tissue)) + geom_point(size = 1.5) +
    geom_text_repel(aes(label = Label), size = 1.8, family = FONT, show.legend = FALSE, max.overlaps = Inf, segment.size = 0.2,
                    min.segment.length = 0.1, box.padding = 0.3, force = 4, seed = 1) +
    # Placed at the smallest x (a log axis has no finite -Inf)
    annotate("text", x = min(d[[x]]), y = Inf, label = sprintf("Spearman ρ = %.2f (n = %d)", rho, nrow(d)),
             hjust = 0, vjust = 1.5, size = 2, family = FONT, colour = INK) +
    scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, name = NULL) +
    scale_x_log10(labels = scales::label_comma(), expand = expansion(mult = 0.12)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.15))) +
    guides(colour = guide_legend(nrow = 2)) +
    labs(x = x_label, y = "Median test Spearman\n(random forest)", title = title) +
    theme_template(BASE) + theme(legend.position = "top", plot.margin = margin(4, 10, 4, 4)) + title_theme
}
save_panel_to(driver_panel(drivers, "Median_UMI_per_cell", "Median RNA UMI per cell (log scale)", "Cell types: sequencing depth"),
           SUPP_DIR, "figS_rna_celltype_depth", 88, 80)
save_panel_to(driver_panel(drivers, "Median_between_cluster_share", "Median share of target variance\nbetween subclusters (log scale)",
                        "Cell types: subcluster variation"), OUT_DIR, "fig2f_rna_celltype_subclusters", 88, 80)
save_panel_to(driver_panel(tissue_drivers, "Median_UMI_per_cell", "Median RNA UMI per cell (log scale)", "Whole tissues: sequencing depth"),
           SUPP_DIR, "figS_rna_tissue_depth", 88, 80)
save_panel_to(driver_panel(tissue_drivers, "Median_eta2", expression("Median target variance between cell types ("*eta^2*", log scale)"),
                        "Whole tissues: cell-type variation"), OUT_DIR, "fig2f_rna_tissue_celltype_variation", 88, 80)

# Supplementary: every cell type with all models (ordered by median within each cell type), and the median heatmap
ct_sup <- ct %>% mutate(Panel = paste0(Tissue, "\n", Label))
ct_sup$Panel <- factor(ct_sup$Panel, levels = unique(ct_sup$Panel[order(ct_sup$Tissue, ct_sup$Label)]))
sup_pos <- facet_model_positions(ct_sup, facet = "Panel")
stats <- template_box_stats(ct_sup, Spearman, Panel, Model_label) %>%
  inner_join(sup_pos %>% dplyr::select(Panel, Model_label, pos), by = c("Panel", "Model_label")) %>%
  mutate(fill = as.character(Model_label), x = pos)
save_panel_to(ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) + facet_model_axis(sup_pos) +
             template_box_layers(stats, width = 0.7, fill_values = MODEL_COLOURS) +
             facet_wrap(~ Panel, ncol = 6, scales = "free_x") + coord_cartesian(ylim = c(-0.5, 1)) +
             labs(x = NULL, y = "Test Spearman per gene", title = "RNA-only prediction in each cell type") + panel_theme +
             theme(strip.text = element_text(size = BASE - 1)),
           SUPP_DIR, "figS_rna_each_celltype_all_models", 180, 170)
heat <- rna %>% group_by(Tissue, Level, Label, Model_label) %>% summarise(Median = median(Spearman), .groups = "drop") %>%
  mutate(Context = ifelse(Level == "Tissue", paste(Tissue, "(whole tissue)"), paste0(Tissue, ": ", Label)),
         Level = factor(Level, levels = c("Tissue", "Cell type"), labels = c("Whole tissues", "Cell types"))) %>%
  arrange(Level, Tissue, Label) %>% mutate(Context = factor(Context, levels = rev(unique(Context)))) %>%
  group_by(Context) %>% mutate(Best = Median == max(Median)) %>% ungroup()
save_panel_to(ggplot(heat, aes(Model_label, Context, fill = Median)) + geom_tile(colour = "white", linewidth = 0.3) +
             geom_text(aes(label = sprintf("%.2f", Median), fontface = ifelse(Best, "bold", "plain"), colour = Median < 0.36),
                       size = 1.7, family = FONT) +
             scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
             facet_grid(Level ~ ., scales = "free_y", space = "free_y") +
             scale_fill_viridis_c(limits = c(min(0, min(heat$Median)), 0.8), oob = scales::squish, name = "Median test\nSpearman") +
             labs(x = NULL, y = NULL, title = "RNA-only median test Spearman") +
             theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + title_theme,
           SUPP_DIR, "figS_rna_heatmap", 120, 130)
message("Done")
