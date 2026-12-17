# Supplementary QC figures, one column per sample: RNA UMIs vs genes detected (top row) and ATAC counts vs TSS enrichment
# (bottom row) of every cell before QC, kept cells in colour and removed cells in grey, QC thresholds as dashed lines.
# Removed cells inside the drawn thresholds failed % mitochondrial or nucleosome signal (Supplementary Table S1).
#   main-analysis tissues (S1)                 -> figures/supplementary/Figure_1/figS_qc_internal
#   developmental-stage and cross-sample (S17) -> figures/supplementary/Figure_5/figS_qc_generalization
#   cancer samples (S28)                       -> figures/supplementary/Figure_8/figS_qc_cancer
# Inputs: tables/qc/qc_per_cell_metrics.csv.gz, tables/qc/supp_table_qc_thresholds.csv (01_data_qc/01_qc_tables.R)
# Usage: Rscript 01_data_qc/02_figS_qc.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(ggrastr); library(patchwork) })

# Folder of the QC tables written by 01_qc_tables.R
QC_DIR <- file.path(FIG_ROOT, "tables", "qc")
# Colours of kept and removed cells, threshold lines
STATUS_COLOURS <- c(Kept = "#2166ac", Removed = "#bdbdbd")
TH_COLOUR <- "#d7301f"
# Samples of each figure, column labels in order, output folder and name
FIGURES <- list(
  internal = list(samples = c(E7.5_rep2 = "Mouse embryo", MOUSE_BRAIN = "Mouse brain", PBMC_10K_D1 = "Human PBMC",
                              HUMAN_HEART_RV = "Human heart", HUMAN_LUNG = "Human lung"),
                  dir = supp_dir(1), name = "figS_qc_internal"),
  generalization = list(samples = c(E7.5_rep1 = "Embryo E7.5 rep1", PBMC_10K_D2 = "PBMC D2", E8.0_rep1 = "Embryo E8.0",
                                    E8.5_rep1 = "Embryo E8.5", E8.75_rep1 = "Embryo E8.75"),
                        dir = supp_dir(5), name = "figS_qc_generalization"),
  cancer = list(samples = c(Squamous_Carcinoma_CA5 = "SCC tumor CA5", Squamous_Carcinoma_CA8 = "SCC tumor CA8",
                            Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                            LUAD_T255 = "LUAD tumor T255", LUAD_T264 = "LUAD tumor T264"),
                dir = supp_dir(8), name = "figS_qc_cancer"))

# Per-cell QC metrics (kept and removed cells) and the QC thresholds of each sample
cells <- fread(file.path(QC_DIR, "qc_per_cell_metrics.csv.gz"))
th <- fread(file.path(QC_DIR, "supp_table_qc_thresholds.csv"))

# Draws and saves one QC figure (one entry of FIGURES)
qc_figure <- function(f) {
  s <- f$samples
  # Cells of the figure's samples; stop if a sample has only kept cells (its removed cells were not saved)
  d <- cells[Sample %in% names(s)]
  if (d[, any(all(Kept)), by = Sample][, any(V1)]) stop("A sample has no removed cells saved")
  # Column label: sample, cells kept of cells before QC
  n <- d[, .(Kept = sum(Kept), All = .N), by = Sample]
  labs_s <- setNames(sprintf("%s\n%s of %s kept", s[n$Sample], prettyNum(n$Kept, big.mark = ","), prettyNum(n$All, big.mark = ",")), n$Sample)
  lev <- labs_s[names(s)]
  d[, `:=`(Label = factor(labs_s[Sample], levels = lev), Status = factor(fifelse(Kept, "Kept", "Removed"), levels = names(STATUS_COLOURS)))]
  # Removed cells drawn first, kept cells on top
  setorder(d, -Status)
  # Thresholds of the figure's samples, with the column labels
  t <- th[Sample %in% names(s)][, Label := factor(labs_s[Sample], levels = lev)]
  # Threshold lines per column: vertical lines from a min and max column, horizontal lines from the given columns
  vlines <- function(lo, hi) melt(t[, .(Label, lo = get(lo), hi = get(hi))], id.vars = "Label", value.name = "v")[!is.na(v)]
  hlines <- function(cols) melt(t[, c("Label", cols), with = FALSE], id.vars = "Label", value.name = "v")[!is.na(v)]
  # One row of panels: x vs y per sample (log x; log y if log_y), cells coloured kept/removed, threshold lines dashed
  row_plot <- function(x, y, xl, yl, v, h, log_y) {
    p <- ggplot(d[is.finite(get(x)) & is.finite(get(y)) & get(x) > 0], aes(.data[[x]], .data[[y]], colour = Status)) +
      rasterise(geom_point(size = 0.05, alpha = 0.5, stroke = 0), dpi = 300) +
      geom_vline(data = v, aes(xintercept = v), colour = TH_COLOUR, linetype = "dashed", linewidth = 0.3) +
      geom_hline(data = h, aes(yintercept = v), colour = TH_COLOUR, linetype = "dashed", linewidth = 0.3) +
      scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
      scale_colour_manual(values = STATUS_COLOURS, name = NULL) +
      facet_wrap(~ Label, nrow = 1, scales = "free") +
      labs(x = xl, y = yl) +
      guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
      theme_template(8) + theme(axis.text = element_text(size = 7), strip.text = element_text(size = 7, face = "plain"),
                                axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
    if (log_y) p <- p + scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale()))
    p
  }
  # RNA row: UMIs vs genes detected; ATAC row: counts vs TSS enrichment (column labels only on the RNA row)
  rna <- row_plot("RNA_counts", "RNA_genes", "RNA UMIs", "Genes detected", vlines("RNA_counts_min", "RNA_counts_max"),
                  hlines(c("RNA_genes_min", "RNA_genes_max")), TRUE)
  atac <- row_plot("ATAC_counts", "TSS_enrichment", "ATAC counts", "TSS enrichment", vlines("ATAC_counts_min", "ATAC_counts_max"),
                   hlines("TSS_min"), FALSE) + theme(strip.text = element_blank())
  # Rows lettered A (RNA) and B (ATAC); shared legend under the panels
  fig <- rna / atac + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
          plot.tag = element_text(size = 10, face = "bold", family = FONT))
  # Page of 180 x 100 mm; cells kept and before QC per sample in the log
  save_panel_to(fig, f$dir, f$name, 180, 100, dpi = 300)
  print(n)
}
# The three figures (S1, S17, S28)
for (f in FIGURES) qc_figure(f)
message("Done")
