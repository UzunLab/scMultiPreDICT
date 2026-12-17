# Supplementary Figure S27 and the motif table of Figure 7 (16_fig7_motifs.R): HOMER known-motif enrichment of the top ATAC predictor peaks (04_feature_importance/13_homer_prepare.R, 04_feature_importance/14_homer_run.sbatch):
# collected over the main-analysis populations, per background (local: other peaks of the targets' windows; genome: HOMER's
# GC-matched genomic background).
# Fold = % of top peaks with the motif / % of background peaks with it; q = HOMER Benjamini q-value.
# Figure (local background): grid as in 04_feature_importance/10_figS_go_grid.R (columns populations grouped by tissue, rows the TOP_MOTIFS motifs with the lowest
# q of each population, one motif per motif family (HOMER's label in parentheses) per population; colour = fold capped at
# FOLD_CAP (motifs absent from the background have an infinite fold), size = -log10 q; empty columns: no motif at q < Q_MAX).
# Inputs: tables/shap/homer_top_peaks/<population>/homer_<background>/knownResults.txt, populations.tsv
# Outputs: tables/shap/homer_top_peaks/known_motifs_<background>.csv;
#          supplementary Figure_6/figS_homer_top_peaks_local.pdf/png (or FIG_OUT)
# Usage: Rscript 04_feature_importance/15_homer_motifs.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# q threshold, motifs shown per population, fold color cap, base font size (pt)
Q_MAX <- 0.05
TOP_MOTIFS <- 3
FOLD_CAP <- 10
BASE <- 8
# HOMER results folder; figure output folder; background labels for the title
ROOT <- file.path(FIG_ROOT, "tables", "shap", "homer_top_peaks")
FIG <- Sys.getenv("FIG_OUT", unset = supp_dir(6))
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
BG_LABELS <- c(local = "other peaks of the targets' windows", genome = "GC-matched genomic background")

# Populations in figure order (tissue, whole tissue first) with their column label
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level = as.character(Level), Label = as.character(Label))]
pops[, Tissue := factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS))]
pops <- pops[order(Tissue, Level != "Tissue", Label)]
pops[, Column := factor(ifelse(Level == "Tissue", "Whole tissue", Label), levels = unique(ifelse(Level == "Tissue", "Whole tissue", Label)))]
# Number from a HOMER percentage string ("12.5%")
pct <- function(x) as.numeric(sub("%", "", x))

for (bg in names(BG_LABELS)) {
  # Populations with a finished HOMER result for this background
  files <- file.path(ROOT, pops$Context, paste0("homer_", bg), "knownResults.txt")
  done <- pops$Context[file.exists(files)]
  if (!length(done)) next
  # One table over populations: motif name, family, q-value and fold
  res <- rbindlist(lapply(done, function(ctx) {
    k <- fread(file.path(ROOT, ctx, paste0("homer_", bg), "knownResults.txt"), sep = "\t", check.names = FALSE)
    setnames(k, c("Motif_full", "Consensus", "P", "LogP", "q", "N_target", "Pct_target", "N_bg", "Pct_bg"))
    k[, `:=`(Context = ctx, Background = bg, Motif = sub("/.*$", "", Motif_full),
             Family = sub("^[^(]*\\(([^)]*)\\).*$", "\\1", Motif_full), Pct_target = pct(Pct_target), Pct_bg = pct(Pct_bg))]
    k[, Fold := Pct_target / Pct_bg]
  }))
  # Table saved; count of populations with a significant motif in the log
  fwrite(res, file.path(ROOT, sprintf("known_motifs_%s.csv", bg)))
  message(bg, ": ", length(done), " populations, ", res[q < Q_MAX, uniqueN(Context)], " with a motif at q < ", Q_MAX)
  # Figure: local background only (the genomic-background table is read by 16_fig7_motifs.R)
  if (bg != "local") next
  # Significant, enriched motifs
  sig <- res[q < Q_MAX & Fold > 1]
  if (!nrow(sig)) next
  # Rows: each population's TOP_MOTIFS motifs with the lowest q, one per family
  cand <- sig[order(q, -Fold)][, .SD[!duplicated(Family)], by = Context][, head(.SD, TOP_MOTIFS), by = Context]
  # Row order by population then q; dots: the lowest-q entry of each shown motif in every population
  rows <- unique(cand[order(match(Context, pops$Context), q)]$Motif)
  d <- sig[Motif %in% rows][, .SD[which.min(q)], by = .(Context, Motif)]
  d <- merge(d, pops[, .(Context, Tissue)], by = "Context")
  d[, Term := factor(Motif, levels = rev(rows))]
  # Populations without a motif: empty column; populations not run: grey column
  blank <- pops[!Context %in% d$Context, .(Context, Tissue, Term = factor(rows[1], levels = levels(d$Term)))]
  d <- rbind(d[, .(Context, Tissue, Term, Fold, q)], blank[, `:=`(Fold = NA_real_, q = NA_real_)])
  d[, Key := factor(Context, levels = pops$Context)]
  pending <- pops[!Context %in% done, .(Key = factor(Context, levels = pops$Context), Tissue, Term = factor(rows[1], levels = levels(d$Term)))]
  # Dot grid: colour = capped fold, size = -log10 q (q floored at 1e-10), one facet per tissue
  g <- ggplot(d, aes(Key, Term)) +
    geom_tile(data = pending, aes(Key, Term), height = Inf, width = 0.9, fill = "grey90", inherit.aes = FALSE) +
    geom_point(aes(colour = pmin(Fold, FOLD_CAP), size = -log10(pmax(q, 1e-10))), na.rm = TRUE) +
    scale_x_discrete(labels = setNames(as.character(pops$Column), pops$Context)) +
    scale_size_continuous(range = c(1.2, 4.5), name = expression(-log[10]~italic(q))) +
    scale_colour_gradient(low = "#c6dbef", high = "#08306b", limits = c(1, FOLD_CAP), name = sprintf("Fold\nenrichment\n(capped at %d)", FOLD_CAP)) +
    facet_grid(. ~ Tissue, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL, title = sprintf("Known motifs in the top ATAC predictor peaks (background: %s)", BG_LABELS[bg]),
         caption = sprintf(paste0("Top 5 peaks by mean |SHAP| of each target (ATAC-only random forest, all targets of the population), 200 bp around the peak centre; HOMER known motifs.\n",
                                  "Up to %d motifs per population, one per motif family. Empty columns: no motif at q < %.2f; grey columns: not run."),
                           TOP_MOTIFS, Q_MAX)) +
    theme_template(BASE) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = BASE + 1), legend.position = "right")
  # Saved 230 mm wide; height grows with the number of rows
  save_panel_to(g, FIG, sprintf("figS_homer_top_peaks_%s", bg), 230, 50 + 6.5 * length(rows))
  message("  ", length(rows), " motifs shown")
}
message("Done")
