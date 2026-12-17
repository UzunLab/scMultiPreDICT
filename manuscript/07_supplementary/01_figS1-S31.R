# Final Supplementary Figures S1-S31, each one page at printed size (300 dpi): the plot objects of the drawing scripts (saved with
# SCMP_PLOT_RDS, see save_panel_to) in the supplementary style (plain titles and strips, text >= 7 pt), assembled with
# bold panel letters. S1, S2, S17 and S28 are copied from 01_data_qc/02_figS_qc.R and 01_data_qc/03_figS_umaps.R.
#   S1 QC, main-analysis tissues (01_data_qc/02_figS_qc.R)  S2 UMAPs, main-analysis tissues (01_data_qc/03_figS_umaps.R)
#   S3 RNA only, each cell type, all models (02_main_benchmark/04_fig2_rna_only.R)
#   S4 RNA only, R2 and RMSE (02_main_benchmark/15_r2_rmse.R)
#   S5 cell-type and whole-tissue models on the same cells: a RNA only, b ATAC only, c RNA + ATAC
#      (02_main_benchmark/14_tissue_vs_celltype_same_cells.R)
#   S6 RNA only, model ranks (02_main_benchmark/10_model_rankings.R)
#   S7 sensitivity to predictor HVGs and k (02_main_benchmark/11_sensitivity.R)
#   S8 per-gene cell-type variation vs performance, whole tissues (02_main_benchmark/04_fig2_rna_only.R)
#   S9 sequencing depth vs performance, cell types and whole tissues (02_main_benchmark/04_fig2_rna_only.R)
#   S10 ATAC only, model ranks (02_main_benchmark/10_model_rankings.R)
#   S11 ATAC only, each cell type, all models (02_main_benchmark/06_fig3_atac_only.R)
#   S12 ATAC only, R2 and RMSE (02_main_benchmark/15_r2_rmse.R)
#   S13 share of cell-type evaluations above 0.30 and 0.50 (02_main_benchmark/16_share_above_threshold.R)
#   S14 peaks minus bins per gene (02_main_benchmark/06_fig3_atac_only.R)
#   S15 whole-tissue ATAC models evaluated within cell types (02_main_benchmark/06_fig3_atac_only.R)
#   S16 peaks per gene and performance by number of peaks (02_main_benchmark/12_peaks_per_gene.R)
#   S17 QC, developmental-stage and cross-sample samples (01_data_qc/02_figS_qc.R)
#   S18 cross-sample, all models per feature set; S19 change on the other sample (03_cross_sample/01_fig5_cross_sample.R)
#   S20 shared predictors, all cell types (04_feature_importance/11_figS_shared_predictors.R)
#   S21 Reactome, GO and Hallmark enrichment of frequent predictors (04_feature_importance/09_msigdb_frequent_predictors.R,
#       04_feature_importance/10_figS_go_grid.R)
#   S22 transcription factors among top predictors (04_feature_importance/06_tf_enrichment.R)
#   S23 CollecTRI regulator recovery, ROC and precision over random (04_feature_importance/07_collectri_roc.R)
#   S24, S25 peak maps of the other cell types (04_feature_importance/18_fig7_panels.R)
#   S26 motifs, three per tissue (04_feature_importance/16_fig7_motifs.R)
#   S27 HOMER motifs of the top peaks against the other peaks of the same windows (04_feature_importance/15_homer_motifs.R)
#   S28 QC, cancer samples (01_data_qc/02_figS_qc.R)        S29 target genes per sample (05_cancer/03_fig8_cancer.R)
#   S30 SCC tumor vs normal mucosa (from 05_cancer/03_fig8_cancer.R's table)
#   S31 druggable predictors per sample (05_cancer/04_druggable_predictors.R)
# Inputs: tables/plot_objects/<panel>.rds; figures/supplementary/Figure_{1,5,8}/figS_*; tables/main/fig8_source_data.csv
# Outputs: figures/supplementary/final/Supplementary_Figure_S<n>.pdf/png
# Usage: Rscript 07_supplementary/01_figS1-S31.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(patchwork))

# Plot objects folder; output folder
OBJ_DIR <- file.path(FIG_ROOT, "tables", "plot_objects")
FINAL_DIR <- file.path(FIG_ROOT, "figures", "supplementary", "final")
dir.create(FINAL_DIR, recursive = TRUE, showWarnings = FALSE)

# Constant the HOMER plot (04_feature_importance/15_homer_motifs.R) reads when drawn: fold enrichment cap of the motif colour scale
FOLD_CAP <- 10
# ENCODE cCRE class colours of the peak maps (as 04_feature_importance/18_fig7_panels.R)
CLASS_COLOURS <- c(`Promoter-like` = "#b35806", `Proximal enhancer-like` = "#f1a340", `Distal enhancer-like` = "#fee0b6",
                   `Accessible + H3K4me3` = "#542788", `Accessible + CTCF` = "#8073ac", `Accessible + TF` = "#b2abd2",
                   `TF only` = "#d8daeb", `Accessible only` = "#969696", `No cCRE` = "#e0e0e0")

# Text layers (geom_text, annotate, ggrepel) raised to at least 7 pt
fix_text <- function(p) {
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, c("GeomText", "GeomTextRepel", "GeomLabel", "GeomLabelRepel"))) {
      s <- p$layers[[i]]$aes_params$size
      if (is.null(s) || s < 7 / .pt) p$layers[[i]]$aes_params$size <- 7 / .pt
    }
  }
  p
}
# Supplementary style: plain titles and strips, axis, legend and caption text 7 pt, axis titles 8 pt
SUPP_THEME <- theme(plot.title = element_text(face = "plain", size = 8, hjust = 0.5),
                    plot.subtitle = element_text(size = 7, hjust = 0.5),
                    strip.text.x = element_text(face = "plain", size = 7), strip.text.y = element_text(face = "plain", size = 7),
                    axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 7),
                    axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8),
                    legend.text = element_text(size = 7), legend.title = element_text(size = 7),
                    plot.caption = element_text(size = 7, hjust = 0), strip.clip = "off")
TAG_THEME <- theme(plot.tag = element_text(size = 10, face = "bold", family = FONT))
# A plot in the supplementary style; patchworks restyled plot by plot, nested ones included
restyle <- function(p) {
  if (inherits(p, "patchwork")) {
    for (i in seq_along(p)) p[[i]] <- restyle(p[[i]])
    p + plot_annotation(theme = theme(plot.title = element_text(face = "plain", size = 8, hjust = 0.5)))
  } else if (inherits(p, "ggplot")) fix_text(p) + SUPP_THEME else p
}
# Saved plot object, restyled
obj <- function(name) restyle(readRDS(file.path(OBJ_DIR, paste0(name, ".rds")))$plot)
# Bold panel letters A, B, ...
lettered <- function(p) p + plot_annotation(tag_levels = "A") & TAG_THEME
# Page S<n> saved at w x h mm, 300 dpi; a finished page (PDF and PNG) copied as S<n>
save_supp <- function(p, n, w, h) save_panel_to(p, FINAL_DIR, sprintf("Supplementary_Figure_S%d", n), w, h, dpi = 300)
copy_supp <- function(dir, name, n) for (ext in c("pdf", "png"))
  file.copy(file.path(dir, paste0(name, ".", ext)), file.path(FINAL_DIR, sprintf("Supplementary_Figure_S%d.%s", n, ext)), overwrite = TRUE)
# x-axis labels removed (panels stacked above one with the same columns)
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
# Shared y-axis title
Y_SPEARMAN <- "Spearman correlation per gene"
# Reactome and Hallmark set names: first letter capitalised, abbreviations restored, wrapped at 45 characters
nice_term <- function(x) {
  x <- sub("^(.)", "\\U\\1", gsub("\n", " ", x), perl = TRUE)
  fixes <- c("Sars cov 2" = "SARS-CoV-2", "tcr" = "TCR", "pd 1" = "PD-1", "Co inhibition" = "Co-inhibition", "Ecm " = "ECM ",
             "non lymphoid" = "non-lymphoid", "Interleukin 4 and interleukin 13" = "Interleukin-4 and interleukin-13",
             "Tnfa signaling via nfkb" = "TNF-α signaling via NF-κB", "Epithelial mesenchymal" = "Epithelial–mesenchymal")
  for (k in names(fixes)) x <- gsub(k, fixes[[k]], x, fixed = TRUE)
  vapply(strwrap(x, 45, simplify = FALSE), paste, "", collapse = "\n")
}
# R2 and RMSE of one feature set: four panels with short titles, no footnote
r2_rmse <- function(tag) {
  p <- obj(paste0("figS_r2_rmse_", tag))
  titles <- c("R² distribution (whole tissues)", "R² distribution (cell types)",
              "RMSE distribution (whole tissues)", "RMSE distribution (cell types)")
  for (i in 1:4) p[[i]] <- p[[i]] + labs(title = titles[i], y = if (i <= 2) "R² per gene" else "RMSE per gene")
  lettered(p + plot_annotation(caption = NULL))
}
# Peak maps: one complete cCRE legend on the last panel of the page; room on the right for the last strip label
pm <- function(t, legend) {
  p <- obj(paste0("figS_peak_maps_", t))
  p$layers[[2]]$show.legend <- TRUE
  p <- p + labs(title = sub(": other cell types", "", p$labels$title)) + theme(plot.margin = margin(5.5, 14, 5.5, 5.5)) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.5, fill = unname(CLASS_COLOURS)), ncol = 3, title.position = "left", order = 1))
  if (legend) p else p + theme(legend.position = "none")
}

# S1, S2: QC and UMAPs of the internal tissues
copy_supp(supp_dir(1), "figS_qc_internal", 1)
copy_supp(supp_dir(1), "figS_umap_internal", 2)
# S3: RNA only, each cell type
save_supp(obj("figS_rna_each_celltype_all_models") +
            labs(title = "Spearman correlation distribution per cell type (RNA only)", y = Y_SPEARMAN), 3, 180, 175)
# S4: RNA only, R2 and RMSE
save_supp(r2_rmse("rna_only"), 4, 180, 230)
# S5: cell-type and whole-tissue models on the same cells, three feature sets (cell-type labels on the bottom row only)
same_cells <- function(tag, label, x_axis) {
  p <- obj(paste0("figS_tissue_vs_celltype_same_cells_", tag)) +
    labs(title = paste0(label, ": cell-type and whole-tissue models on the same cells"), subtitle = NULL, y = Y_SPEARMAN)
  if (x_axis) return(p)
  # Cell-type names are a text layer below the panels (bottom margin 85 pt): layer and margin removed
  p$layers <- p$layers[!vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1))]
  p + theme(plot.margin = margin(5, 5, 5, 40))
}
save_supp(lettered(same_cells("rna_only", "RNA only", FALSE) / same_cells("atac_only", "ATAC only", FALSE) /
                     same_cells("rna_atac", "RNA + ATAC", TRUE) + plot_layout(guides = "collect", heights = c(1, 1, 1))) &
            theme(legend.position = "top"), 5, 180, 190)
# S6, S10: model ranks over samples
save_supp(obj("figS_rna_model_rank_summary") + labs(title = "Model rank across samples (RNA only)"), 6, 180, 75)
# S7: sensitivity to predictor HVGs and k (one legend; the k panel shows all three feature sets)
save_supp(lettered((obj("suppfig_sensitivity_hvg") + labs(title = NULL) + theme(legend.position = "none")) |
                     (obj("suppfig_sensitivity_k") + labs(title = NULL, x = "k (neighbors)") + theme(legend.position = "bottom"))),
          7, 180, 105)
# S8: per-gene cell-type variation in whole tissues
save_supp(obj("figS_rna_tissue_eta2") + labs(title = "Whole tissues: cell-type variation",
                                             y = "Spearman correlation per gene\n(random forest)"), 8, 180, 65)
# S9: sequencing depth (cell types get two thirds of the width)
# Repelled labels spread further apart (more padding, force and iterations)
spread_labels <- function(p) {
  for (i in seq_along(p$layers)) if (inherits(p$layers[[i]]$geom, "GeomTextRepel")) {
    p$layers[[i]]$geom_params$box.padding <- grid::unit(0.45, "lines")
    p$layers[[i]]$geom_params$force <- 8
    p$layers[[i]]$geom_params$max.time <- 5
    p$layers[[i]]$geom_params$max.iter <- 1e5
  }
  p
}
y_depth <- labs(y = "Median Spearman correlation\n(random forest)")
save_supp(lettered(spread_labels(obj("figS_rna_celltype_depth") + y_depth) | spread_labels(obj("figS_rna_tissue_depth") + y_depth)) +
            plot_layout(guides = "collect", widths = c(2, 1)) & theme(legend.position = "top"), 9, 180, 95)
# S10: ATAC only, model ranks
save_supp(obj("figS_atac_model_rank_summary") + labs(title = "Model rank across samples (ATAC only)"), 10, 180, 75)
# S11: ATAC only, each cell type
save_supp(obj("figS_atac_each_celltype_all_models") +
            labs(title = "Spearman correlation distribution per cell type (ATAC only)", y = Y_SPEARMAN), 11, 180, 190)
# S12: ATAC only, R2 and RMSE
save_supp(r2_rmse("atac_only"), 12, 180, 230)
# S13: share of cell-type evaluations above 0.30 and 0.50 (percentages over all cell types in the legend)
p <- obj("figS_share_above_threshold")
p[[1]] <- p[[1]] + labs(title = "Spearman correlation ≥ 0.30")
p[[2]] <- p[[2]] + labs(title = "Spearman correlation ≥ 0.50")
save_supp(lettered(p), 13, 180, 150)
# S14: peaks minus bins
minus <- function(name, level) obj(name) + labs(title = paste0("Peaks − bins (", level, ")"), y = "Peaks − bins\n(Spearman correlation per gene)")
save_supp(lettered(minus("figS_atac_peaks_minus_bins_tissues", "whole tissues") / minus("figS_atac_peaks_minus_bins_celltypes", "cell types")),
          14, 180, 150)
# S15: whole-tissue ATAC models scored on all test cells and within cell types
save_supp(obj("figS_atac_pooled_vs_within") + labs(title = "Pooled vs within-cell-type evaluation (ATAC only)",
                                                   y = "Spearman correlation per gene\n(whole-tissue random forest)"), 15, 120, 80)
# S16: peaks per gene and ATAC-only performance by number of peaks
save_supp(lettered((obj("figS_atac_peaks_per_gene_a") + labs(title = "Peaks per gene", caption = NULL)) /
                     (obj("figS_atac_peaks_per_gene_b") + labs(title = "ATAC-only performance by number of peaks", caption = NULL,
                                                               y = "Median Spearman correlation\n(ATAC only, random forest)"))), 16, 180, 140)
# S17: QC of the time-course and cross-sample samples
copy_supp(supp_dir(5), "figS_qc_generalization", 17)
# S18: cross-sample, all models per feature set
arm <- function(tag) obj(paste0("figS_cross_sample_", tag)) + labs(y = Y_SPEARMAN, caption = NULL)
save_supp(lettered(arm("rna_only") / arm("atac_only") / arm("rna_atac")), 18, 180, 230)
# S19: change on the other sample
save_supp(obj("fig5d_cross_sample_drop") + theme(legend.position = "top") + labs(caption = NULL), 19, 180, 70)
# S20: most shared top predictors in each cell type; non-TF bars in blue (#00AEEF, as Figure 6); tissue names in black bold
save_supp((obj("figS_shared_predictors_celltypes") + plot_annotation(caption = NULL) &
            scale_fill_manual(values = c(TF = "#1b7837", `Not a TF` = "#00AEEF"), name = NULL, drop = FALSE) &
            theme(plot.title = element_text(face = "bold", colour = "black"))) +
            plot_annotation(theme = theme(plot.title = element_text(face = "plain", size = 8, hjust = 0.5))), 20, 180, 230)
# S21: Reactome, GO and Hallmark enrichment of the recurring top predictors (columns labelled on the bottom panel only)
enrich <- function(name, title, x_axis, nice = FALSE) {
  p <- obj(name) + labs(title = title, caption = NULL)
  if (nice) p <- p + scale_y_discrete(labels = nice_term)
  if (x_axis) p else p + no_x
}
save_supp(lettered(enrich("figS_reactome_frequent_predictors_internal_grid", "Reactome pathways of recurring top predictors", FALSE, TRUE) /
                     enrich("figS_go_frequent_predictors_internal_grid", "GO biological processes of recurring top predictors", FALSE) /
                     enrich("figS_hallmark_frequent_predictors_internal_grid", "MSigDB Hallmark gene sets of recurring top predictors", TRUE, TRUE) +
                     plot_layout(heights = c(11, 17, 5))), 21, 180, 235)
# S22: TFs among the top predictors
save_supp(obj("figS_tf_enrichment") + scale_x_log10(breaks = c(0.6, 0.8, 1, 1.25, 1.6, 2)), 22, 120, 125)
# S23: CollecTRI regulator recovery, ROC (A) and precision over random (B)
p <- obj("figS_collectri_roc_internal")
p[[2]] <- p[[2]] + labs(caption = NULL)
save_supp(lettered(p), 23, 160, 160)
# S24, S25: peak maps of the other cell types
save_supp(lettered(pm("mouse_embryo", FALSE) / pm("mouse_brain", FALSE) / pm("human_pbmc", TRUE)), 24, 180, 235)
save_supp(lettered(pm("human_heart", FALSE) / pm("human_lung", TRUE)), 25, 180, 170)
# S26: motifs, three per tissue; its fold-enrichment colour scale reused for S27
p26 <- obj("figS_motifs_3_per_tissue")
save_supp(p26, 26, 180, 110)
# S27: HOMER known motifs against the other peaks of the same windows, colours as S26
p27 <- obj("figS_homer_top_peaks_local") + labs(title = "Known motifs in the top ATAC predictor peaks (local background)", caption = NULL)
# S26 colour and fill scales copied into S27, keeping S27's title and limits
for (a in c("colour", "fill")) {
  s26 <- p26$scales$get_scales(a); s27 <- p27$scales$get_scales(a)
  if (!is.null(s26) && !is.null(s27)) { s <- s26$clone(); s$name <- s27$name; s$limits <- s27$limits; p27 <- p27 + s }
}
save_supp(p27, 27, 180, 195)
# S28: QC of the cancer samples
copy_supp(supp_dir(8), "figS_qc_cancer", 28)
# S29: target genes per sample (HPA unfavorable genes of the cancer, and the modeled ones of the sample)
save_supp(obj("figS_cancer_targets_per_sample") +
            scale_fill_manual(values = c("#dfc27d", "#8c510a"), labels = c("HPA unfavorable", "Modeled"), name = NULL), 29, 120, 75)
# S30: SCC tumor vs normal mucosa, RNA-only random forest per gene on the genes modeled in all four samples; the 8 largest
# differences labelled
scc <- read.csv(file.path(FIG_ROOT, "tables", "main", "fig8_source_data.csv"), check.names = FALSE) %>%
  dplyr::filter(startsWith(Sample_id, "Squamous")) %>%
  mutate(Group = ifelse(Sample_id %in% c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8"), "Tumor", "Normal")) %>%
  group_by(Gene) %>% dplyr::filter(n_distinct(Sample_id) == 4) %>%
  group_by(Gene, Group) %>% summarise(Spearman = mean(`RNA only`), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Group, values_from = Spearman)
# Mean RNA-only score per gene in tumors (CA5, CA8) and normal mucosa (HC1, HC2), genes in all four samples; their correlation
rho <- cor(scc$Tumor, scc$Normal, method = "spearman")
# Diagonal, genes, labels of the 8 largest differences, gene count and correlation
save_supp(ggplot(scc, aes(Normal, Tumor)) +
            geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = INK_MUTED, linewidth = 0.3) +
            geom_point(size = 1.1, alpha = 0.8, colour = FEATURE_ARM_COLOURS[["RNA only"]]) +
            ggrepel::geom_text_repel(data = scc %>% mutate(d = Tumor - Normal) %>% slice_max(abs(d), n = 8), aes(label = Gene),
                                     size = 7 / .pt, family = FONT, fontface = "italic", segment.size = 0.2, min.segment.length = 0,
                                     box.padding = 0.5, point.padding = 0.15, force = 2, seed = 1, max.overlaps = Inf) +
            annotate("text", x = -Inf, y = Inf, label = sprintf("%d genes, Spearman ρ = %.2f", nrow(scc), rho),
                     hjust = -0.1, vjust = 1.5, size = 7 / .pt, family = FONT) +
            coord_equal(xlim = c(-0.3, 1), ylim = c(-0.3, 1)) +
            labs(x = "Normal mucosa (mean of HC1, HC2)", y = "Tumor (mean of CA5, CA8)", title = "SCC: tumor vs normal (RNA only)") +
            theme_template(8) + SUPP_THEME, 30, 90, 90)
# S31: druggable predictors per sample, legend labels as Figure 8
p <- obj("figS_cancer_druggable_predictors")
# Fill scale copied with the shorter legend labels
s <- p$scales$get_scales("fill")$clone()
s$labels <- c(`Anti-cancer drug target` = "Cancer drug target", `Other approved drug` = "Other drug target")
p <- p + s
save_supp(p, 31, 150, 100)
message("Done")
