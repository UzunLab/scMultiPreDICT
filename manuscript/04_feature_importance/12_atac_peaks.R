# ATAC-only feature importance (random forest SHAP) of the internal contexts: every target with an ATAC-only SHAP result
# (all-target run of 2026-11-25). Peaks of a gene = all peaks in its +/-250 kb
# window, ranked by mean |SHAP|; share = the peak's part of the gene's total mean |SHAP|.
#   cCRE class   ENCODE SCREEN cCRE of each peak (a peak overlapping several takes the most specific class, CLASS_ORDER);
#                genome hg38 (human) or mm10 (mouse)
#   Position     signed distance of the peak centre to the gene's TSS (strand-aware, negative = upstream; EnsDb)
# Figures:
#   (Figure 7 panel a, cCRE class by peak rank: 04_feature_importance/18_fig7_panels.R, from atac_peak_class_by_rank.csv)
#   Supplement figS_atac_peak_class_shares  per cCRE class: % of all peaks, % of the genes' top peaks and % of the ATAC
#                                       importance (table atac_peak_class_shares.csv, with the top-peak over-representation)
#             (atac_concentration.csv: share of the gene's ATAC importance in its top peak and its top 3 peaks, against an
#                                       even split over all its peaks (1/n and 3/n); table only, not plotted)
#   Supplement figS_atac_top_peak_distance  signed distance to the TSS of the rank-1 peaks and of all peaks
#             peak_maps/<context>.pdf/png   the MAP_GENES genes with the highest ATAC-only Spearman, one row per gene,
#                                           all peaks as ticks, top TOP_N peaks coloured by cCRE class and sized by share
# Inputs: tables/shap/shap_atac_peaks.csv.gz (04_feature_importance/02_shap_collect.R), tables/main/fig3_source_data.csv (02_main_benchmark/06_fig3_atac_only.R: per-gene
#         ATAC-only random forest Spearman, peaks),
#         ENCODE SCREEN cCRE BEDs (downsrteam_analysis_script/annotation_beds/ENCODE_cCRE)
# Outputs: tables/shap/atac_peak_annotation.csv.gz (every peak), atac_peak_class_by_rank.csv, atac_concentration.csv
# Usage: Rscript 04_feature_importance/12_atac_peaks.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(ensembldb); library(ggrepel) })

TOP_N <- 5
MAP_GENES <- 50
WINDOW_KB <- 250
BASE <- 8
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
SUPP <- supp_dir(6)
MAP_DIR <- file.path(SUPP, "peak_maps")
CCRE_DIR <- file.path(RESULTS_ROOT, "downsrteam_analysis_script/annotation_beds/ENCODE_cCRE")
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
# SCREEN classes from most to least specific, their labels and colours (orange-purple scale, no red with green)
CLASS_ORDER <- c("PLS", "pELS", "dELS", "CA-H3K4me3", "CA-CTCF", "CA-TF", "TF", "CA")
CLASS_LABELS <- c(PLS = "Promoter-like", pELS = "Proximal enhancer-like", dELS = "Distal enhancer-like",
                  `CA-H3K4me3` = "Accessible + H3K4me3", `CA-CTCF` = "Accessible + CTCF", `CA-TF` = "Accessible + TF",
                  TF = "TF only", CA = "Accessible only", none = "No cCRE")
CLASS_COLOURS <- setNames(c("#b35806", "#f1a340", "#fee0b6", "#542788", "#8073ac", "#b2abd2", "#d8daeb", "#969696", "#e0e0e0"),
                          CLASS_LABELS)
CCRE_FILES <- c(hg38 = "hg38/GRCh38-cCREs.bed", mm10 = "mm10/mm10-cCREs.bed")
ENSDB <- list(hg38 = EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, mm10 = EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)
title_theme <- theme(plot.title = element_text(face = "plain", size = BASE + 2, hjust = 0.5))

# Peaks of every target with SHAP values, ATAC-only arm, internal contexts, with the gene's ATAC-only random forest Spearman
sel <- fread(file.path(FIG_ROOT, "tables", "main", "fig3_source_data.csv"))[
  Model == "RandomForest" & Approach == "Peaks", .(Context = Dataset, Gene = as.character(Gene), ATAC_spearman = Spearman)]
peaks <- fread(file.path(SHAP_DIR, "shap_atac_peaks.csv.gz"))[Study == "Internal" & Arm == "ATAC only"]
peaks <- merge(peaks, sel, by = c("Context", "Gene"))
peaks[, c("chr", "start", "end") := tstrsplit(Feature, "-", type.convert = TRUE)]
peaks[, `:=`(Genome = ifelse(startsWith(Context, MOUSE[1]) | startsWith(Context, MOUSE[2]), "mm10", "hg38"), Centre = (start + end) / 2,
             N_peaks = .N), by = .(Context, Gene)]

# TSS and strand of every gene; cCRE class of every peak
for (g in names(ENSDB)) {
  gn <- genes(ENSDB[[g]]); gn <- gn[gn$gene_name != "" & !duplicated(gn$gene_name)]
  info <- data.table(Gene = gn$gene_name, Strand = as.character(strand(gn)), TSS = ifelse(as.character(strand(gn)) == "-", end(gn), start(gn)))
  peaks[Genome == g, c("Strand", "TSS") := info[.SD, on = "Gene", .(Strand, TSS)]]
  b <- fread(file.path(CCRE_DIR, CCRE_FILES[[g]]), header = FALSE, select = c(1:3, 6), col.names = c("chr", "s", "e", "class"))
  idx <- which(peaks$Genome == g)
  hits <- as.data.table(findOverlaps(GRanges(peaks$chr[idx], IRanges(peaks$start[idx], peaks$end[idx])), GRanges(b$chr, IRanges(b$s + 1, b$e))))
  hits[, class := b$class[subjectHits]]
  cls <- hits[, .(Class = CLASS_ORDER[min(match(class, CLASS_ORDER), na.rm = TRUE)]), by = queryHits]
  peaks[idx, Class := "none"]; peaks[idx[cls$queryHits], Class := cls$Class]
}
peaks[, `:=`(Signed_kb = ifelse(Strand == "-", TSS - Centre, Centre - TSS) / 1000,
             Class = factor(CLASS_LABELS[Class], levels = CLASS_LABELS))]
ctx <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level, Label)]
peaks <- merge(peaks, ctx, by = "Context")
peaks[, Level := factor(ifelse(Level == "Tissue", "Whole tissues", "Cell types"), levels = c("Whole tissues", "Cell types"))]
fwrite(peaks[, .(Context, Tissue, Level, Label, Gene, ATAC_spearman, Feature, Peak_rank, SHAP, Share, N_peaks, Signed_kb, Class)],
       file.path(SHAP_DIR, "atac_peak_annotation.csv.gz"))
message(uniqueN(peaks[, paste(Context, Gene)]), " genes, ", nrow(peaks), " peaks in ", uniqueN(peaks$Context), " contexts")

# A  cCRE class by peak rank (rank 1-3 and the other peaks), per level
by_rank <- peaks[SHAP > 0 | Peak_rank > 3][, Rank_group := factor(ifelse(Peak_rank <= 3, paste("Rank", Peak_rank), "Other peaks"),
                                                                  levels = c("Rank 1", "Rank 2", "Rank 3", "Other peaks"))][
  , .N, by = .(Level, Rank_group, Class)][, Share := 100 * N / sum(N), by = .(Level, Rank_group)]
fwrite(by_rank, file.path(SHAP_DIR, "atac_peak_class_by_rank.csv"))

# B  per cCRE class and level: % of all peaks, % of the genes' top peaks (rank 1, genes with any ATAC importance) and
#    % of the ATAC importance (each gene's peak shares summed per class over the number of genes, so every gene weighs
#    the same); plus the over-representation among top peaks (% top peaks / % peaks)
MEASURE_FILLS <- c(`All peaks` = "#fee0b6", `Top peak of the gene` = "#b35806", `ATAC importance` = "#542788")
n_genes <- peaks[, .(Genes = uniqueN(paste(Context, Gene))), by = Level]
cls <- merge(merge(peaks[, .(`All peaks` = .N), by = .(Level, Class)][, `All peaks` := 100 * `All peaks` / sum(`All peaks`), by = Level],
                   peaks[Peak_rank == 1 & SHAP > 0, .(`Top peak of the gene` = .N), by = .(Level, Class)][
                     , `Top peak of the gene` := 100 * `Top peak of the gene` / sum(`Top peak of the gene`), by = Level],
                   by = c("Level", "Class"), all = TRUE),
             merge(peaks[, .(Share_sum = sum(Share)), by = .(Level, Class)], n_genes, by = "Level")[
               , .(Level, Class, `ATAC importance` = 100 * Share_sum / Genes)], by = c("Level", "Class"), all = TRUE)
for (m in names(MEASURE_FILLS)) cls[is.na(get(m)), (m) := 0]
cls[, Top_peak_over_representation := `Top peak of the gene` / `All peaks`]
fwrite(cls[order(Level, Class)], file.path(SHAP_DIR, "atac_peak_class_shares.csv"))
d <- melt(cls, id.vars = c("Level", "Class"), measure.vars = names(MEASURE_FILLS), variable.name = "Measure", value.name = "Pct")
d[, `:=`(Class = factor(Class, levels = rev(levels(peaks$Class))), Measure = factor(Measure, levels = rev(names(MEASURE_FILLS))))]
save_panel_to(ggplot(d, aes(Pct, Class, fill = Measure)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
                geom_text(aes(label = ifelse(Pct >= 1, sprintf("%.0f", Pct), "")), position = position_dodge(width = 0.8),
                          hjust = -0.2, size = 7 / .pt, family = FONT) +
                scale_fill_manual(values = MEASURE_FILLS, breaks = names(MEASURE_FILLS), name = NULL) +
                scale_x_continuous(expand = expansion(mult = c(0, 0.12))) + facet_wrap(~ Level, nrow = 1) +
                labs(x = "%", y = NULL, title = "Which peaks carry the ATAC information (ATAC only)",
                     caption = "Importance: each gene's peak shares of mean |SHAP|, summed per class and averaged over genes") +
                theme_template(BASE) + theme(legend.position = "top") + title_theme,
              SUPP, "figS_atac_peak_class_shares", 150, 85)

# C  concentration: share of the gene's ATAC importance in its top peak and top 3, against an even split
conc <- peaks[, .(Top1 = 100 * max(Share), Top3 = 100 * sum(sort(Share, decreasing = TRUE)[1:min(3, .N)]), N_peaks = .N),
              by = .(Level, Context, Gene)][, `:=`(Even1 = 100 / N_peaks, Even3 = 100 * pmin(3, N_peaks) / N_peaks)]
fwrite(conc, file.path(SHAP_DIR, "atac_concentration.csv"))
cl <- rbind(conc[, .(Level, What = "Top peak", Source = "Observed", Share = Top1)], conc[, .(Level, What = "Top peak", Source = "Even split", Share = Even1)],
            conc[, .(Level, What = "Top 3 peaks", Source = "Observed", Share = Top3)], conc[, .(Level, What = "Top 3 peaks", Source = "Even split", Share = Even3)])
# (table only since 2026-11-10: the concentration plot is not used in the figures)

# Supplement: signed distance of rank-1 peaks and of all peaks
dist <- rbind(peaks[Peak_rank == 1, .(Level, Set = "Rank-1 peak", Signed_kb)], peaks[, .(Level, Set = "All peaks", Signed_kb)])
save_panel_to(ggplot(dist, aes(Signed_kb, after_stat(density), fill = Set)) +
                geom_histogram(binwidth = 10, boundary = 0, position = "identity", alpha = 0.6) +
                scale_fill_manual(values = c(`Rank-1 peak` = "#b35806", `All peaks` = "#8073ac"), name = NULL) +
                facet_wrap(~ Level, nrow = 1) + scale_x_continuous(limits = c(-WINDOW_KB, WINDOW_KB)) +
                labs(x = "Peak position relative to the gene's TSS (kb; negative = upstream)", y = "Density",
                     title = "Position of the most predictive peak (ATAC only)") +
                theme_template(BASE) + theme(legend.position = "top") + title_theme,
              SUPP, "figS_atac_top_peak_distance", 150, 65)

# Supplement: peak map per context
dir.create(MAP_DIR, recursive = TRUE, showWarnings = FALSE)
for (cx in unique(peaks$Context)) {
  # The MAP_GENES genes with the highest ATAC-only Spearman
  keep <- unique(peaks[Context == cx, .(Gene, ATAC_spearman)])[order(-ATAC_spearman)][seq_len(min(MAP_GENES, .N))]
  d <- peaks[Context == cx & Gene %in% keep$Gene]
  d[, Gene_label := factor(sprintf("%s (%.2f)", Gene, ATAC_spearman), levels = rev(sprintf("%s (%.2f)", keep$Gene, keep$ATAC_spearman)))]
  topd <- d[Peak_rank <= TOP_N & SHAP > 0]
  p <- ggplot(d, aes(Signed_kb, Gene_label)) +
    geom_vline(xintercept = 0, colour = INK_MUTED, linewidth = 0.4) +
    geom_point(shape = "|", size = 2.2, colour = "#bdbdbd") +
    geom_point(data = topd, aes(fill = Class, size = Share), shape = 21, colour = INK, stroke = 0.25) +
    geom_text_repel(data = topd, aes(label = Peak_rank), size = 2.4, family = FONT, colour = INK, nudge_y = 0.38,
                    direction = "x", min.segment.length = Inf, box.padding = 0.08, force = 0.5, seed = 1) +
    scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, name = "ENCODE cCRE") +
    scale_size_continuous(range = c(1.5, 5), name = "Share of the\ngene's ATAC SHAP", labels = scales::percent) +
    scale_x_continuous(limits = c(-WINDOW_KB, WINDOW_KB), breaks = seq(-250, 250, 50), expand = expansion(mult = 0.01)) +
    labs(title = sprintf("%s%s: ATAC-only random forest, top %d peaks per gene", d$Tissue[1],
                         ifelse(d$Level[1] == "Whole tissues", " (whole tissue)", paste0(": ", d$Label[1])), TOP_N),
         subtitle = "Rows: genes by ATAC-only test Spearman. Grey ticks: all peaks in the window. Numbers: SHAP rank.",
         x = "Peak position relative to the gene's TSS (kb; negative = upstream)", y = NULL) +
    theme_pub(11) + theme(panel.grid.major.y = element_line(colour = "#f0f0f0", linewidth = 0.3), legend.position = "right",
                          plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = rel(0.8), colour = INK_SECONDARY)) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.5, fill = unname(CLASS_COLOURS)), order = 1))
  save_panel_to(p, MAP_DIR, cx, 260, 40 + 4.6 * nrow(keep))
}
print(by_rank[Rank_group %in% c("Rank 1", "Other peaks") & Class %in% c("Promoter-like", "Distal enhancer-like")][order(Level, Rank_group)])
print(conc[, .(Top1 = median(Top1), Even1 = median(Even1), Top3 = median(Top3), Even3 = median(Even3), N_peaks = median(N_peaks)), by = Level])
message("Done")
