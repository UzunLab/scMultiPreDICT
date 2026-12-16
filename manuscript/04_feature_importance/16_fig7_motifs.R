# Figure 7 panel b: known motifs in the top ATAC peaks, as a dot grid (columns: internal populations grouped by tissue,
# whole tissue first; grey columns: not analysed). Pathways of the shared predictors stay in the supplementary grids
# (04_feature_importance/10_figS_go_grid.R, 04_feature_importance/09_msigdb_frequent_predictors.R).
#   fig6_motifs     HOMER known motifs, GC-matched genomic background (04_feature_importance/15_homer_motifs.R); per tissue the MOTIFS_PER_TISSUE motifs (one per
#                   family) most specific to the tissue: mean log2 fold enrichment over its populations minus the mean over
#                   all other populations, among motifs enriched (q < FDR_MAX) in at least MIN_TISSUE_SHARE of its populations
#                   (MOTIF_RULE=shared: lowest q, motifs enriched in more than MAX_SHARED of populations left out); colour = fold
#                   enrichment (capped at FOLD_CAP), size = -log10 q
# Inputs: tables/shap/homer_top_peaks/known_motifs_genome.csv (04_feature_importance/15_homer_motifs.R)
# Outputs: figures/main/Figure_7_ATAC/fig7_motifs.pdf/png (2 motifs per tissue; or FIG_OUT); supplementary Figure_7_ATAC/
#          figS_motifs_3_per_tissue.pdf/png (or SUPP_OUT)
# Usage: Rscript 04_feature_importance/16_fig7_motifs.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

FDR_MAX <- 0.05
# Motifs per tissue: main figure, supplement
MOTIFS_PER_TISSUE <- c(main = 2, supp = 3)
MAX_SHARED <- 0.5
FOLD_CAP <- 10
# Motif selection: "shared" (lowest q per tissue, motifs enriched in more than MAX_SHARED of populations left out) or
# "specific" (highest tissue specificity of the log2 fold enrichment; see below)
MOTIF_RULE <- Sys.getenv("MOTIF_RULE", unset = "specific")
MIN_TISSUE_SHARE <- 0.5
BASE <- 8
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
FIG <- Sys.getenv("FIG_OUT", unset = file.path(FIG_ROOT, "figures", "main", "Figure_7_ATAC"))
SUPP <- Sys.getenv("SUPP_OUT", unset = file.path(FIG_ROOT, "figures", "supplementary", "Figure_7_ATAC"))
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(SUPP, recursive = TRUE, showWarnings = FALSE)

pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level = as.character(Level), Label = as.character(Label))]
pops[, Tissue := factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS))]
pops <- pops[order(Tissue, Level != "Tissue", Label)]
pops[, Column := ifelse(Level == "Tissue", "Whole tissue", Label)]

# Dot grid: rows Term (factor, top to bottom), columns populations by tissue; analysed = populations with a result
grid_plot <- function(d, analysed, size_name, colour_name, title, caption, colour_limits = NULL) {
  blank <- pops[!Context %in% d$Context, .(Context, Tissue, Term = factor(levels(d$Term)[1], levels = levels(d$Term)))]
  d <- rbind(d[, .(Context, Tissue, Term, Colour, Size)], blank[, `:=`(Colour = NA_real_, Size = NA_real_)])
  d[, Key := factor(Context, levels = pops$Context)]
  pending <- pops[!Context %in% analysed, .(Key = factor(Context, levels = pops$Context), Tissue,
                                            Term = factor(levels(d$Term)[1], levels = levels(d$Term)))]
  ggplot(d, aes(Key, Term)) +
    geom_tile(data = pending, aes(Key, Term), height = Inf, width = 0.9, fill = "grey90", inherit.aes = FALSE) +
    geom_point(aes(colour = Colour, size = Size), na.rm = TRUE) +
    scale_x_discrete(labels = setNames(pops$Column, pops$Context)) +
    scale_size_continuous(range = c(1, 3.8), name = size_name) +
    scale_colour_gradient(low = "#fdcc8a", high = "#b30000", limits = colour_limits, name = colour_name) +
    facet_grid(. ~ Tissue, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL, title = title, caption = caption) +
    theme_template(BASE) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 7),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5),
          legend.position = "right", plot.caption = element_text(hjust = 0, size = 7))
}

# Motifs: HOMER known motifs in the top ATAC peaks, genomic background
mo <- fread(file.path(SHAP_DIR, "homer_top_peaks", "known_motifs_genome.csv"))
n_pop <- uniqueN(mo$Context)
sig <- merge(mo[q < FDR_MAX & Fold > 1], pops[, .(Context, Tissue)], by = "Context")
shared <- sig[, .(Share = uniqueN(Context) / n_pop), by = Motif][Share > MAX_SHARED, Motif]
if (MOTIF_RULE == "specific") {
  # Specificity of a motif to a tissue: mean log2 fold enrichment over the tissue's populations minus the mean over all
  # other populations (every population's HOMER result, significant or not); candidates: enriched (q < FDR_MAX) in at
  # least MIN_TISSUE_SHARE of the tissue's populations
  lf <- merge(mo[Fold > 0, .(Context, Motif, Family, L2 = log2(Fold))], pops[, .(Context, Tissue)], by = "Context")
  spec <- rbindlist(lapply(levels(droplevels(lf$Tissue)), function(t)
    lf[, .(Tissue = t, Specificity = mean(L2[Tissue == t]) - mean(L2[Tissue != t])), by = .(Motif, Family)]))
  spec[, Tissue := factor(Tissue, levels = levels(pops$Tissue))]
  n_tissue <- unique(lf[, .(Context, Tissue)])[, .(N_pop = .N), by = Tissue]
  enriched <- merge(sig[, .(N_sig = uniqueN(Context)), by = .(Tissue, Motif)], n_tissue, by = "Tissue")[N_sig / N_pop >= MIN_TISSUE_SHARE]
  cand <- merge(spec, enriched[, .(Tissue, Motif)], by = c("Tissue", "Motif"))[order(Tissue, -Specificity)]
  shared <- character(0)
} else {
  cand <- sig[!Motif %in% shared][, .(Best = min(q), Fold_best = Fold[which.min(q)]), by = .(Tissue, Motif, Family)][order(Tissue, Best, -Fold_best)]
}
# Row labels: HOMER motif names without the family in brackets
short <- function(m) sub("\\(.*$", "", m)
# Per tissue the n selected motifs, one per family; main panel at printed size (Figure 7 slot of 04_feature_importance/19_fig6_fig7_assemble.R), supplement larger
for (v in names(MOTIFS_PER_TISSUE)) {
  rows <- unique(cand[, .SD[!duplicated(Family)][seq_len(min(.N, MOTIFS_PER_TISSUE[[v]]))], by = Tissue]$Motif)
  dm <- sig[Motif %in% rows][, .SD[which.min(q)], by = .(Context, Motif)]
  dm[, `:=`(Term = factor(short(Motif), levels = rev(short(rows))), Colour = pmin(Fold, FOLD_CAP), Size = -log10(pmax(q, 1e-10)))]
  # No caption: the selection rule goes to the figure legend
  p <- grid_plot(dm, unique(mo$Context), expression(-log[10]~italic(q)), "Fold\nenrichment", NULL, NULL, colour_limits = c(1, FOLD_CAP))
  if (v == "main") save_panel_to(p, FIG, "fig7_motifs", 180, 38 + 3.4 * length(rows)) else
    save_panel_to(p, SUPP, "figS_motifs_3_per_tissue", 180, 38 + 4 * length(rows))
  message(v, ": ", length(rows), " motifs")
}
message("Shared motifs left out: ", paste(shared, collapse = ", "))
message("Done")
