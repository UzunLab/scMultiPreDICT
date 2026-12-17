# Supplementary Figure S16 (ATAC only): how many peaks each target has in its +/-250 kb window, and whether the number
# of peaks explains ATAC-only predictability.
#   a  peaks per gene in each population: central 50%, 80% and 95% of genes as nested bands, median as a point (log
#      scale), whole tissues and cell types; tissue colours
#   b  median ATAC-only random forest test Spearman per bin of peaks per gene, one line per tissue, whole tissues and cell
#      types (bins with fewer than MIN_GENES genes left out)
# Inputs: n_peaks of the ATAC-only feature metadata (called peaks, 250 kb window, default parameters);
#         tables/main/fig3_source_data.csv (02_main_benchmark/06_fig3_atac_only.R; peaks, random forest)
# Outputs: figures/supplementary/Figure_3/figS_atac_peaks_per_gene_a, figS_atac_peaks_per_gene_b (.pdf/.png);
#          tables/supplementary/atac_peaks_per_gene.csv (per gene), atac_peaks_per_gene_summary.csv (per population:
#          median peaks, Spearman correlation of peaks with the score)
# Usage: Rscript 02_main_benchmark/12_peaks_per_gene.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Base font size (pt); fewest genes a bin needs to be drawn in b
BASE <- 7
MIN_GENES <- 30
# Bins of peaks per gene and their labels
BINS <- c(0, 5, 10, 20, 40, 80, Inf)
BIN_LABELS <- c("1-5", "6-10", "11-20", "21-40", "41-80", ">80")
# ATAC-only feature folders of the main runs; display names of the two levels; bold panel titles
FEAT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22", "scATAC_only/data/processed/features_extracted")
LEVELS <- c(Tissue = "Whole tissues", `Cell type` = "Cell types")
title_theme <- theme(plot.title = element_text(face = "bold", size = BASE + 1))

# Peaks per gene of every population, with the gene's ATAC-only random forest test Spearman (peaks)
ctx <- as.data.table(INTERNAL_CONTEXTS)[, .(Dataset, Tissue = factor(as.character(Tissue), levels = levels(INTERNAL_CONTEXTS$Tissue)), Level, Label)]
peaks <- rbindlist(lapply(ctx$Dataset, function(ds) {
  f <- file.path(FEAT, ds, "lsi/k20/w250kb/HVG/gene_features_metadata.csv")
  if (!file.exists(f)) { message("missing: ", f); return(NULL) }
  fread(f, select = c("gene_name", "n_peaks"))[, .(Dataset = ds, Gene = as.character(gene_name), N_peaks = as.numeric(n_peaks))]
}))
# ATAC-only random forest test Spearman with peaks (genes without a score kept with NA)
scores <- fread(file.path(FIG_ROOT, "tables", "main", "fig3_source_data.csv"))[Approach == "Peaks" & Model == "RandomForest",
                                                                                .(Dataset, Gene = as.character(Gene), Spearman)]
d <- merge(merge(peaks, ctx, by = "Dataset"), scores, by = c("Dataset", "Gene"), all.x = TRUE)
d[, `:=`(Level = factor(LEVELS[Level], levels = LEVELS), Name = ifelse(Level == "Tissue", as.character(Tissue), Label))]
fwrite(d, file.path(FIG_ROOT, "tables", "supplementary", "atac_peaks_per_gene.csv"))
# Per population: genes, median peaks, median score and Spearman correlation of peaks with score
summ <- d[, .(Genes = .N, Median_peaks = median(N_peaks), Median_spearman = median(Spearman, na.rm = TRUE),
              Rho_peaks_spearman = cor(N_peaks, Spearman, method = "spearman", use = "complete.obs")), by = .(Level, Tissue, Name, Dataset)]
fwrite(summ[order(Level, Tissue, Name)], file.path(FIG_ROOT, "tables", "supplementary", "atac_peaks_per_gene_summary.csv"))

# a  peaks per gene per population (bands of the central 50/80/95% of genes, median point)
q <- d[, .(q025 = quantile(N_peaks, 0.025), q10 = quantile(N_peaks, 0.10), q25 = quantile(N_peaks, 0.25), q50 = median(N_peaks),
           q75 = quantile(N_peaks, 0.75), q90 = quantile(N_peaks, 0.90), q975 = quantile(N_peaks, 0.975)), by = .(Level, Tissue, Name, Dataset)]
# Populations ordered by level, tissue and name; x labels show the name only
q[, Key := factor(paste(Level, Dataset, sep = "|"), levels = q[order(Level, Tissue, Name), paste(Level, Dataset, sep = "|")])]
labels_a <- setNames(q$Name, as.character(q$Key))
pa <- ggplot(q, aes(Key, colour = Tissue)) +
  geom_linerange(aes(ymin = pmax(q025, 1), ymax = q975), linewidth = 0.9, alpha = 0.35) +
  geom_linerange(aes(ymin = pmax(q10, 1), ymax = q90), linewidth = 2.1, alpha = 0.6) +
  geom_linerange(aes(ymin = pmax(q25, 1), ymax = q75), linewidth = 3.4) +
  geom_point(aes(y = q50), shape = 21, fill = "white", colour = INK, size = 1, stroke = 0.3) +
  scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, name = NULL) +
  scale_x_discrete(labels = labels_a) + scale_y_log10(breaks = c(1, 3, 10, 30, 100, 300)) +
  facet_grid(. ~ Level, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Peaks per gene (±250 kb, log scale)", title = "a  Peaks in each gene's window",
       caption = "Bands: central 50%, 80% and 95% of genes (darkest = 50%); point: median") +
  theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
                               plot.caption = element_text(size = BASE - 1.5)) + title_theme

# b  ATAC-only score by peak-count bin, one line per tissue
d[, Bin := factor(BIN_LABELS[findInterval(N_peaks, BINS, left.open = TRUE)], levels = BIN_LABELS)]
# Median score per level, tissue and bin (bins with at least MIN_GENES genes); Spearman of peaks with score per level
b <- d[is.finite(Spearman), .(Median = median(Spearman), Genes = .N), by = .(Level, Tissue, Bin)][Genes >= MIN_GENES]
rho_lab <- d[is.finite(Spearman), .(rho = cor(N_peaks, Spearman, method = "spearman")), by = Level][
  , label := sprintf("Spearman ρ (peaks, score) = %.2f", rho)]
pb <- ggplot(b, aes(Bin, Median, colour = Tissue, group = Tissue)) +
  geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.1) +
  geom_text(data = rho_lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE, hjust = -0.05, vjust = 1.4, size = 2,
            family = FONT, colour = INK) +
  scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, name = NULL) +
  facet_wrap(~ Level, nrow = 1, scales = "free_y") +
  labs(x = "Peaks per gene (±250 kb)", y = "Median ATAC-only test Spearman\n(random forest, peaks)",
       title = "b  ATAC-only predictability by number of peaks",
       caption = sprintf("Bins with at least %d genes", MIN_GENES)) +
  theme_template(BASE) + theme(legend.position = "top", plot.caption = element_text(size = BASE - 1.5)) + title_theme

# Both panels saved; population summary and correlations in the log
save_panel_to(pa, supp_dir(3), "figS_atac_peaks_per_gene_a", 180, 75)
save_panel_to(pb, supp_dir(3), "figS_atac_peaks_per_gene_b", 150, 65)
print(summ[order(Level, Tissue, Name), .(Level, Name, Median_peaks, Median_spearman = round(Median_spearman, 3), Rho = round(Rho_peaks_spearman, 2))])
print(rho_lab)
message("Done")
