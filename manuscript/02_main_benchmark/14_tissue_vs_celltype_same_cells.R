# Supplementary Figure S5: whole-tissue versus cell-type models on the same genes and test cells (random forest, called
# peaks, default parameters). For each cell type's 1,000 targets: test Spearman of the cell-type model and of its
# whole-tissue model on the cell type's own test cells, both against the cell type's target (common target). One figure
# per feature set; tissues as in the paper, cell types within a tissue in alphabetical order. Template boxes (central
# 50%, whiskers to 1.5 IQR, median line).
# Inputs: tables/supplementary/same_cells_common_target/same_cells_common_target_per_gene.csv (02_main_benchmark/13_same_cells_common_target.R)
# Outputs: <out>/figS_tissue_vs_celltype_same_cells_<rna_only|atac_only|rna_atac>.pdf/png
#          (FIG_OUT when set; else figures/supplementary/Figure_2, _3 and _4 for RNA only, ATAC only and RNA + ATAC)
# Usage: Rscript 02_main_benchmark/14_tissue_vs_celltype_same_cells.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Base font size (pt)
BASE <- 8
# Output folder per feature set: FIG_OUT when set (test runs), else the supplementary folder of its main figure
SET_FIGURE <- c(`RNA only` = 2, `ATAC only` = 3, `RNA + ATAC` = 4)
out_dir <- function(s) if (nzchar(Sys.getenv("FIG_OUT"))) Sys.getenv("FIG_OUT") else supp_dir(SET_FIGURE[[s]])
# File-name tag of each feature set; box fills of the two models
FILE_TAG <- c(`RNA only` = "rna_only", `ATAC only` = "atac_only", `RNA + ATAC` = "rna_atac")
MODEL_FILLS <- c(`Cell-type model` = "#b3cde3", `Whole-tissue model` = "#fdd9a8")

# Per-gene scores of the main-analysis cell types; long form with the two models scored against the cell-type target
d <- read.csv(file.path(FIG_ROOT, "tables", "supplementary", "same_cells_common_target", "same_cells_common_target_per_gene.csv")) %>%
  dplyr::filter(Study == "Internal", Sample %in% INTERNAL_TISSUES) %>%
  mutate(Tissue = factor(Sample, levels = INTERNAL_TISSUES))
long <- bind_rows(
  d %>% transmute(Set, Tissue, Label, Gene, Model = "Cell-type model", Spearman = Cell_type),
  d %>% transmute(Set, Tissue, Label, Gene, Model = "Whole-tissue model", Spearman = Tissue_on_celltype_target)) %>%
  dplyr::filter(is.finite(Spearman))

# One figure per feature set
for (s in unique(long$Set)) {
  x <- long %>% dplyr::filter(Set == s)
  # x positions: cell types in alphabetical order within each tissue, the two models side by side
  pos <- x %>% distinct(Tissue, Label) %>% arrange(Tissue, Label) %>% group_by(Tissue) %>% mutate(i = row_number()) %>% ungroup()
  stats <- template_box_stats(x, Spearman, Tissue, Label, Model) %>% left_join(pos, by = c("Tissue", "Label")) %>%
    mutate(x = i + ifelse(Model == "Cell-type model", -0.2, 0.2), fill = Model)
  # Cell-type names drawn as text under each facet (free x facets cannot take per-facet axis labels)
  p <- ggplot() + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    template_box_layers(stats, width = 0.36, fill_values = MODEL_FILLS) +
    geom_text(data = pos, aes(x = i, y = -Inf, label = Label), angle = 40, hjust = 1, vjust = 1, size = (BASE - 0.5) / .pt,
              inherit.aes = FALSE) +
    scale_x_continuous(breaks = NULL, expand = expansion(add = 0.5)) +
    facet_grid(. ~ Tissue, scales = "free_x", space = "free_x") +
    coord_cartesian(ylim = c(-1, 1), clip = "off") +
    labs(x = NULL, y = "Test Spearman per gene", fill = NULL,
         title = sprintf("%s, random forest: cell-type model and whole-tissue model on the cell type's test cells", s),
         subtitle = "Same 1,000 target genes and test cells per cell type, both models scored against the cell type's target") +
    theme_template(BASE) +
    theme(legend.position = "top", plot.title = element_text(face = "bold", size = BASE + 1),
          strip.text = element_text(face = "bold"), plot.margin = margin(5, 5, 85, 40))
  # Page of 200 x 105 mm (bottom margin holds the cell-type names)
  save_panel_to(p, out_dir(s), paste0("figS_tissue_vs_celltype_same_cells_", FILE_TAG[[s]]), 200, 105)
  message(s, ": ", n_distinct(x$Label, x$Tissue), " cell types")
}
message("Done")
