# Figure 2 tables and Supplementary Figures S3, S8 and S9 (RNA-only models, main analysis at the default parameters).
# The Figure 2 panels are drawn from this script's tables by 02_main_benchmark/05_fig2_print.R.
#   tables       per-gene test Spearman of every model and population; per whole-tissue gene, eta^2 (share of the
#                target's training variance between cell-type means); median RNA UMI per training cell; random forest
#                median per population with its depth and variance measures
#   S3           every cell type, all models (per-gene test Spearman)
#   S8           whole tissues: per-gene random forest test Spearman against eta^2
#   S9           random forest median per population against median RNA UMI per cell, cell types and whole tissues
# Inputs: per-gene test metrics (load_test_metrics); tables/targets1000_preliminary/targets1000_complete_contexts.csv
#         (02_main_benchmark/01_targets_preliminary.R) and targets1000_G_context_checks.csv
#         (02_main_benchmark/03_targets_gene_checks.R); for eta^2 and UMI, the split objects (cell-type labels, RNA counts)
#         and RNA-only random forest training predictions of the whole tissues
# Outputs: tables/main/fig2_source_data.csv, fig2_eta2_per_gene.csv, fig2_tissue_umi.csv, fig2_celltype_drivers.csv,
#          fig2_tissue_drivers.csv; figures/supplementary/Figure_2/figS_rna_each_celltype_all_models,
#          figS_rna_tissue_eta2, figS_rna_celltype_depth, figS_rna_tissue_depth (.pdf/.png)
# Usage: Rscript 02_main_benchmark/04_fig2_rna_only.R   (run as a job the first time: eta^2 reads the training predictions)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(ggrepel); library(data.table) })

# Results of the main runs and the folders this script reads and writes
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
PRELIM_TABLES <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
SUPP_DIR <- supp_dir(2)
dir.create(SUPP_DIR, recursive = TRUE, showWarnings = FALSE)
# Base font size (pt)
BASE <- 7

# Bold panel titles; box-panel theme with slanted model names and no legend
title_theme <- theme(plot.title = element_text(face = "bold", size = BASE + 1))
panel_theme <- theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  title_theme

# Per-gene RNA-only test Spearman of the populations whose RNA-only run is complete
complete <- read.csv(file.path(PRELIM_TABLES, "targets1000_complete_contexts.csv")) %>% dplyr::filter(Arm == "RNA-only")
contexts <- INTERNAL_CONTEXTS %>% dplyr::filter(Dataset %in% complete$Dataset)
message("Contexts: ", nrow(contexts), " (missing: ", paste(setdiff(INTERNAL_CONTEXTS$Dataset, contexts$Dataset), collapse = ", "), ")")
rna <- load_test_metrics("rna", root = T1000_ROOT, datasets = contexts$Dataset) %>%
  dplyr::filter(is.finite(Spearman)) %>% inner_join(contexts, by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
write.csv(rna, file.path(TABLE_DIR, "fig2_source_data.csv"), row.names = FALSE)
# Models ordered by their median over all genes and populations
model_order <- levels_by_median(rna$Model_label, rna$Spearman)
rna$Model_label <- factor(rna$Model_label, levels = model_order)

# Cell types and each cell type's median per model
ct <- rna %>% dplyr::filter(Level == "Cell type")
ct_medians <- ct %>% group_by(Dataset, Tissue, Label, Model_label) %>% summarise(Median = median(Spearman), .groups = "drop")

# eta^2 of each whole-tissue target from the RNA-only training targets and cell-type labels, and median UMI per cell
ETA2_FILE <- file.path(TABLE_DIR, "fig2_eta2_per_gene.csv")
UMI_FILE <- file.path(TABLE_DIR, "fig2_tissue_umi.csv")
# Whole tissues not yet in the eta^2 or UMI table are computed and appended
tissues <- contexts$Dataset[contexts$Level == "Tissue"]
done_eta2 <- if (file.exists(ETA2_FILE)) unique(read.csv(ETA2_FILE)$Dataset) else character(0)
done_umi <- if (file.exists(UMI_FILE)) read.csv(UMI_FILE)$Dataset else character(0)
todo <- union(setdiff(tissues, done_eta2), setdiff(tissues, done_umi))
if (length(todo)) {
  new <- lapply(todo, function(ds) {
    message("eta2 / UMI ", ds)
    # Split object of the tissue (cell metadata and RNA counts)
    obj <- readRDS(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/splits", ds, paste0(ds, "_seurat_obj_with_splits.rds")))
    md <- obj@meta.data
    # Median RNA UMI per training cell, as for the cell types (02_main_benchmark/03_targets_gene_checks.R)
    counts <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
    umi <- median(Matrix::colSums(counts[, rownames(md)[md$data_split == "train"], drop = FALSE]))
    rm(obj, counts); gc()
    # Cell-type label of each cell (unlabelled cells NA, left out of eta^2)
    labels <- setNames(as.character(if ("celltype" %in% names(md)) md$celltype else md$cell_type), rownames(md))
    labels[labels %in% UNLABELLED] <- NA
    # RNA-only per-gene result folder of the tissue and its random forest target genes
    model_dir <- Sys.glob(file.path(T1000_ROOT, "scRNA_only/results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath("rna")))[1]
    genes <- rna$Gene[rna$Dataset == ds & rna$Model == "RandomForest"]
    # eta^2 = between-cell-type sum of squares / total sum of squares of the training target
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
  # New rows appended to the eta^2 and UMI tables
  eta2_new <- rbindlist(lapply(new, `[[`, "eta2"))
  if (nrow(eta2_new)) fwrite(eta2_new, ETA2_FILE, append = file.exists(ETA2_FILE))
  umi_new <- rbindlist(lapply(new, `[[`, "umi"))[!Dataset %in% done_umi]
  if (nrow(umi_new)) fwrite(umi_new, UMI_FILE, append = file.exists(UMI_FILE))
}
# eta^2 of each whole-tissue gene with its random forest test Spearman, and their Spearman correlation per tissue
eta2 <- read.csv(ETA2_FILE, colClasses = c(Gene = "character")) %>%
  inner_join(rna %>% dplyr::filter(Level == "Tissue", Model == "RandomForest") %>% dplyr::select(Dataset, Tissue, Gene, Spearman),
             by = c("Dataset", "Gene")) %>% dplyr::filter(is.finite(Eta2))
eta2_rho <- eta2 %>% group_by(Tissue) %>%
  summarise(label = sprintf("ρ = %.2f", cor(Eta2, Spearman, method = "spearman")), .groups = "drop")

# S8  per-gene random forest test Spearman against eta^2, one facet per whole tissue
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

# Random forest median per cell type with its median UMI per cell and median variance between subclusters
drivers <- ct_medians %>% dplyr::filter(Model_label == "Random forest") %>%
  inner_join(read.csv(file.path(PRELIM_TABLES, "targets1000_G_context_checks.csv")), by = "Dataset")
write.csv(drivers, file.path(TABLE_DIR, "fig2_celltype_drivers.csv"), row.names = FALSE)
# Random forest median per whole tissue with its median UMI per training cell and median eta^2
tissue_drivers <- rna %>% dplyr::filter(Level == "Tissue", Model_label == "Random forest") %>%
  group_by(Dataset, Tissue, Label) %>% summarise(Median = median(Spearman), .groups = "drop") %>%
  inner_join(read.csv(UMI_FILE), by = "Dataset") %>%
  inner_join(eta2 %>% group_by(Dataset) %>% summarise(Median_eta2 = median(Eta2), .groups = "drop"), by = "Dataset") %>%
  mutate(Label = as.character(Tissue))
write.csv(tissue_drivers, file.path(TABLE_DIR, "fig2_tissue_drivers.csv"), row.names = FALSE)
# Scatter of population medians against one measure (log x), labelled points, Spearman rho at the top left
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
# S9  sequencing depth, cell types and whole tissues
save_panel_to(driver_panel(drivers, "Median_UMI_per_cell", "Median RNA UMI per cell (log scale)", "Cell types: sequencing depth"),
           SUPP_DIR, "figS_rna_celltype_depth", 88, 80)
save_panel_to(driver_panel(tissue_drivers, "Median_UMI_per_cell", "Median RNA UMI per cell (log scale)", "Whole tissues: sequencing depth"),
           SUPP_DIR, "figS_rna_tissue_depth", 88, 80)

# S3  every cell type with all models, models ordered by median within each cell type
# One facet per cell type ("tissue / cell type"), facets in tissue then label order
ct_sup <- ct %>% mutate(Panel = paste0(Tissue, "\n", Label))
ct_sup$Panel <- factor(ct_sup$Panel, levels = unique(ct_sup$Panel[order(ct_sup$Tissue, ct_sup$Label)]))
# Model positions within each facet (ordered by median) and box statistics per facet and model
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
message("Done")
