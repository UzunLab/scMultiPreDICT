# Figure 7 panels a, c, d and Supplementary Figures S24, S25 at printed size (placed at 100% in the figure layout), every text 7 pt or
# larger, drawn from the tables of 04_feature_importance/12_atac_peaks.R (ATAC-only random forest SHAP, all targets; nothing is
# recomputed); panel b (motifs) is drawn by 04_feature_importance/16_fig7_motifs.R. Supplementary peak maps of the other cell types.
#   a  fig7_atac_peak_class      ENCODE cCRE class of each gene's rank 1, 2, 3 peaks and of its other peaks, whole tissues
#                                and cell types; the cCRE colour legend shared by panels c and d
#   c  fig7_peak_maps_tissues    per whole tissue, its N_GENES targets with the highest ATAC-only test Spearman, one row
#                                per gene: grey ticks = all peaks in the +/-250 kb window, dots = the gene's TOP_N peaks by
#                                mean |SHAP|, filled by cCRE class and sized by their share of the gene's ATAC importance
#                                (no legend: cCRE colours as in a, size legend in d)
#   d  fig7_peak_maps_featured   the same for the featured cell type of each tissue (FEATURED_CELLTYPES); size legend
#   supplement figS_peak_maps_<tissue>  the same for every other cell type of the tissue, with both legends
# Inputs: tables/shap/atac_peak_class_by_rank.csv, atac_peak_annotation.csv.gz (04_feature_importance/12_atac_peaks.R)
# Outputs: fig7_*.pdf/png in $FIG_OUT (default figures/main/Figure_7_ATAC); figS_peak_maps_*.pdf/png in $SUPP_OUT
#          (default supplementary Figure_7_ATAC)
# Usage: Rscript 04_feature_importance/18_fig7_panels.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Main and supplementary output folders; SHAP tables folder
OUT <- Sys.getenv("FIG_OUT", unset = file.path(FIG_ROOT, "figures", "main", "Figure_7_ATAC"))
SUPP <- Sys.getenv("SUPP_OUT", unset = file.path(FIG_ROOT, "figures", "supplementary", "Figure_7_ATAC"))
SHAP <- file.path(FIG_ROOT, "tables", "shap")
# Base and label font sizes (pt); genes per map; top peaks drawn per gene; half window (kb)
BASE <- 8
LABEL_PT <- 7
N_GENES <- 10
TOP_N <- 5
WINDOW_KB <- 250
# cCRE labels and colours (as in 04_feature_importance/12_atac_peaks.R)
CLASS_COLOURS <- c(`Promoter-like` = "#b35806", `Proximal enhancer-like` = "#f1a340", `Distal enhancer-like` = "#fee0b6",
                   `Accessible + H3K4me3` = "#542788", `Accessible + CTCF` = "#8073ac", `Accessible + TF` = "#b2abd2",
                   `TF only` = "#d8daeb", `Accessible only` = "#969696", `No cCRE` = "#e0e0e0")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SUPP, recursive = TRUE, showWarnings = FALSE)

# a  cCRE class by peak rank, per level; legend on the right
by_rank <- fread(file.path(SHAP, "atac_peak_class_by_rank.csv"))
# Class, rank group and level as ordered factors
by_rank[, `:=`(Class = factor(Class, levels = names(CLASS_COLOURS)),
               Rank_group = factor(Rank_group, levels = c("Rank 1", "Rank 2", "Rank 3", "Other peaks")),
               Level = factor(Level, levels = c("Whole tissues", "Cell types")))]
# Stacked bars of class shares per rank group, one facet per level; saved 135 x 50 mm
save_panel_to(ggplot(by_rank, aes(Rank_group, Share, fill = Class)) + geom_col(width = 0.7) +
                scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, name = "ENCODE cCRE") + facet_wrap(~ Level, nrow = 1) +
                scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
                scale_x_discrete(labels = c(`Other peaks` = "Other\npeaks")) +
                labs(x = "Peak rank within the gene (mean |SHAP|)", y = "Peaks (%)") +
                theme_template(BASE) + theme(legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0)),
              OUT, "fig7_atac_peak_class", 135, 50)  # narrower than the page so the bars sit close together

# c, d  peak maps
peaks <- fread(file.path(SHAP, "atac_peak_annotation.csv.gz"))
peaks[, Class := factor(Class, levels = names(CLASS_COLOURS))]
# Tissue order; whole-tissue populations in that order
TISSUE_ORDER <- names(INTERNAL_TISSUE_COLOURS)
TISSUES <- unique(peaks[Level == "Whole tissues", .(Context, Tissue)])[order(match(Tissue, TISSUE_ORDER)), Context]
# One dot-size scale for every map
SHARE_MAX <- max(peaks[Peak_rank <= TOP_N, Share])
# Facets = populations, rows = the N_GENES best genes of each population (best at the top); legends: "none", "size", "both"
peak_maps <- function(contexts, facet_name, legends) {
  # Peaks of the populations; facet title, facets in the given order
  d <- peaks[Context %in% contexts]
  d[, Facet := factor(facet_name(.SD), levels = unique(facet_name(.SD)[order(match(Context, contexts))]))]
  # The N_GENES best-predicted genes per facet; their peaks; unique y key, best gene on top
  keep <- unique(d[, .(Facet, Gene, ATAC_spearman)])[order(Facet, -ATAC_spearman)][, head(.SD, N_GENES), by = Facet]
  d <- d[keep[, .(Facet, Gene)], on = .(Facet, Gene)]
  d[, Key := factor(paste(Facet, Gene, sep = "|"), levels = rev(keep[, paste(Facet, Gene, sep = "|")]))]
  # Top peaks with any importance
  top <- d[Peak_rank <= TOP_N & SHAP > 0]
  # TSS line, grey tick per peak, top peaks as filled dots
  ggplot(d, aes(Signed_kb, Key)) +
    geom_vline(xintercept = 0, colour = INK_MUTED, linewidth = 0.3) +
    geom_point(shape = "|", size = 1.2, colour = "#bdbdbd") +
    geom_point(data = top, aes(fill = Class, size = Share), shape = 21, colour = INK, stroke = 0.15) +
    # Row label: gene and its ATAC-only test Spearman
    scale_y_discrete(labels = setNames(sprintf("%s (%.2f)", keep$Gene, keep$ATAC_spearman), paste(keep$Facet, keep$Gene, sep = "|"))) +
    scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, name = "ENCODE cCRE",
                      guide = if (legends == "both") guide_legend(nrow = 3, override.aes = list(shape = 21, size = 2.5), order = 1) else "none") +
    scale_size_continuous(range = c(0.6, 3), limits = c(0, SHARE_MAX), breaks = c(0.1, 0.3, 0.5), labels = scales::percent,
                          name = "Share of the gene's ATAC importance", guide = if (legends == "none") "none" else guide_legend(order = 2)) +
    scale_x_continuous(limits = c(-WINDOW_KB, WINDOW_KB), breaks = c(-200, 0, 200), expand = expansion(mult = 0.02)) +
    facet_wrap(~ Facet, scales = "free_y", nrow = 1) +
    labs(x = "Peak position relative to the TSS (kb)", y = NULL) +
    theme_template(BASE) +
    theme(axis.text.y = element_text(face = "italic", size = LABEL_PT), legend.position = "bottom", legend.box = "vertical",
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0),
          strip.text = element_text(size = LABEL_PT), strip.clip = "off",
          panel.grid.major.y = element_line(colour = "#f0f0f0", linewidth = 0.2))
}
# c: whole tissues (no legend), 180 x 52 mm; d: featured cell types (size legend), 180 x 62 mm
save_panel_to(peak_maps(TISSUES, function(x) x$Tissue, "none"), OUT, "fig7_peak_maps_tissues", 180, 52)
save_panel_to(peak_maps(FEATURED_CELLTYPES, function(x) paste0(x$Tissue, "\n", x$Label), "size"), OUT, "fig7_peak_maps_featured", 180, 62)
# Supplement: the other cell types of each tissue (up to five per row)
others <- unique(peaks[Level == "Cell types" & !Context %in% FEATURED_CELLTYPES, .(Context, Tissue, Label)])
for (t in intersect(TISSUE_ORDER, others$Tissue)) {
  # Cell types of the tissue by name; one page per tissue, width 36 mm per cell type (80-180 mm)
  cx <- others[Tissue == t][order(Label), Context]
  save_panel_to(peak_maps(cx, function(x) x$Label, "both") + labs(title = sprintf("%s: other cell types", t)) +
                  theme(plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5)),
                SUPP, paste0("figS_peak_maps_", gsub(" ", "_", tolower(t))), min(180, max(80, 36 * length(cx) + 20)), 82)
}
message("Done: ", OUT)
