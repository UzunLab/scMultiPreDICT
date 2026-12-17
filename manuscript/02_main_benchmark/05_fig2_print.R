# Main Figure 2 at printed size, every text at 7 pt or larger (NAR minimum), drawn from the tables of 02_main_benchmark/04_fig2_rna_only.R
# (nothing is recomputed):
#   a, b  per-gene RNA-only Spearman by model, whole tissues and cell types pooled per tissue (points: cell-type medians)
#   c, d  random forest median per population against the median target variance between cell types (whole tissues, c)
#         or between subclusters (cell types, d)
# Inputs: tables/main/fig2_source_data.csv, fig2_tissue_drivers.csv, fig2_celltype_drivers.csv (02_main_benchmark/04_fig2_rna_only.R)
# Outputs: fig2a_rna_tissues, fig2b_rna_celltypes, fig2c_rna_tissue_celltype_variation, fig2d_rna_celltype_subclusters
#          (.pdf/.png) in $FIG_OUT
#          (default figures/main/Figure_2)
# Usage: Rscript 02_main_benchmark/05_fig2_print.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(ggrepel))

# Output folder (FIG_OUT overrides the default)
OUT <- Sys.getenv("FIG_OUT", unset = file.path(FIG_ROOT, "figures", "main", "Figure_2"))
# Panels are saved at their printed size (placed at 100% in the figure): axis and legend text, point labels, title (pt)
TEXT_PT <- 8
LABEL_PT <- 7
TITLE_PT <- 9
# ggplot text sizes (mm) of the point labels and the rho note
TEXT_MM <- LABEL_PT / .pt
RHO_MM <- TEXT_PT / .pt

# Random forest median per whole tissue and per cell type, with their depth and variance measures
tissue <- read.csv(file.path(TABLE_DIR, "main", "fig2_tissue_drivers.csv"))
celltype <- read.csv(file.path(TABLE_DIR, "main", "fig2_celltype_drivers.csv"))

# Scatter of population medians, labels in the tissue colour, Spearman rho at the top left
driver_panel <- function(d, x, x_label, title) {
  d$Tissue <- factor(d$Tissue, levels = names(INTERNAL_TISSUE_COLOURS))
  rho <- cor(d[[x]], d$Median, method = "spearman")
  ggplot(d, aes(.data[[x]], Median, colour = Tissue)) + geom_point(size = 1.4) +
    geom_text_repel(aes(label = Label), size = TEXT_MM, family = FONT, show.legend = FALSE, max.overlaps = Inf,
                    segment.size = 0.25, min.segment.length = 0, box.padding = 0.35, point.padding = 0.15,
                    point.size = 1.4, force = 4, force_pull = 0.3, max.iter = 1e5, max.time = 10, seed = 1) +
    # Placed at the smallest x (a log axis has no finite -Inf)
    annotate("text", x = min(d[[x]]), y = Inf, label = sprintf("Spearman ρ = %.2f (n = %d)", rho, nrow(d)),
             hjust = 0, vjust = 1.5, size = RHO_MM, family = FONT, colour = INK) +
    scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, name = NULL, drop = TRUE) +
    scale_x_log10(labels = scales::label_comma(), expand = expansion(mult = 0.12)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.18))) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2))) +
    labs(x = x_label, y = "Median Spearman correlation\n(random forest)", title = title) +
    theme_template(TEXT_PT) +
    theme(axis.text = element_text(size = TEXT_PT), axis.title = element_text(size = TEXT_PT),
          legend.text = element_text(size = TEXT_PT), legend.position = "top", legend.margin = margin(0, 0, 0, 0),
          plot.title = element_text(size = TITLE_PT, hjust = 0), plot.margin = margin(4, 10, 4, 4))
}

# a, b  per-gene Spearman by model (boxes), whole tissues and cell types pooled per tissue (each cell type's median as
# a point); text as in Figure 3 (base 8 pt, plain centred titles)
BOX_BASE <- 8
box_title <- theme(plot.title = element_text(face = "plain", size = BOX_BASE + 2, hjust = 0.5))
# Per-gene RNA-only test Spearman; tissues in colour order, models ordered by overall median
rna <- read.csv(file.path(TABLE_DIR, "main", "fig2_source_data.csv"))
rna$Tissue <- factor(rna$Tissue, levels = names(INTERNAL_TISSUE_COLOURS))
rna$Model_label <- factor(rna$Model_label, levels = levels_by_median(rna$Model_label, rna$Spearman))
save_panel_to(model_boxes(rna[rna$Level == "Tissue", ], "Spearman correlation distribution (whole tissues)",
                          y_label = "Spearman correlation per gene", base = BOX_BASE) + box_title,
              OUT, "fig2a_rna_tissues", 180, 75)
# Cell-type rows and each cell type's median per model (points of panel b)
ct <- rna[rna$Level == "Cell type", ]
ct_medians <- ct %>% group_by(Dataset, Tissue, Label, Model_label) %>% summarise(Median = median(Spearman), .groups = "drop")
# y axis down to the lowest whisker end (rounded down to 0.1); panel taller than a
ct_low <- floor(min(template_box_stats(ct, Spearman, Tissue, Model_label)$ymin) * 10) / 10
save_panel_to(model_boxes(ct, "Spearman correlation distribution (cell types)",
                          y_label = "Spearman correlation per gene", ylim = c(ct_low, 1), base = BOX_BASE) + box_title +
                geom_point(data = ct_medians %>% inner_join(facet_model_positions(ct) %>% dplyr::select(Tissue, Model_label, pos),
                                                            by = c("Tissue", "Model_label")),
                           aes(x = pos, y = Median), shape = 21, size = 1, stroke = 0.3,
                           fill = "white", colour = INK, position = position_jitter(width = 0.15, height = 0, seed = 1)),
              OUT, "fig2b_rna_celltypes", 180, 85)

# c, d  drivers: whole tissues against median eta^2 (c), cell types against median between-subcluster share (d)
save_panel_to(driver_panel(tissue, "Median_eta2", "Median target variance between cell types (log scale)",
                           "Whole tissues: cell-type variation"), OUT, "fig2c_rna_tissue_celltype_variation", 80, 85)
save_panel_to(driver_panel(celltype, "Median_between_cluster_share",
                           "Median target variance between subclusters (log scale)", "Cell types: subcluster variation") +
                # Tissue legend shown once, in panel c; labels carry the tissue colour
                theme(legend.position = "none"),
              OUT, "fig2d_rna_celltype_subclusters", 100, 95)
message("Done: ", OUT)
