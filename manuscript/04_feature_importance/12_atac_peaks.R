# Tables for Figure 7 and Supplementary Figures S24, S25 (drawn by 04_feature_importance/18_fig7_panels.R): ATAC-only
# feature importance (random forest SHAP) of the main-analysis populations, every target with an ATAC-only SHAP result.
# Peaks of a gene = all peaks in its +/-250 kb window, ranked by mean |SHAP|; share = the peak's part of the gene's total
# mean |SHAP|.
#   cCRE class     ENCODE SCREEN cCRE of each peak (a peak overlapping several takes the most specific class,
#                  CLASS_ORDER); genome hg38 (human) or mm10 (mouse)
#   Position       signed distance of the peak centre to the gene's TSS (strand-aware, negative = upstream; EnsDb)
#   By rank        cCRE class of the rank-1, -2, -3 peaks and of the other peaks, per level
#   Class shares   per cCRE class: % of all peaks, % of the genes' top peaks and % of the ATAC importance, with the
#                  top-peak over-representation
#   Concentration  share of the gene's ATAC importance in its top peak and its top 3 peaks, against an even split over
#                  all its peaks (1/n and 3/n)
# Inputs: tables/shap/shap_atac_peaks.csv.gz (04_feature_importance/02_shap_collect.R), tables/main/fig3_source_data.csv
#         (02_main_benchmark/06_fig3_atac_only.R: per-gene ATAC-only random forest Spearman, peaks),
#         ENCODE SCREEN cCRE BEDs (downsrteam_analysis_script/annotation_beds/ENCODE_cCRE)
# Outputs: tables/shap/atac_peak_annotation.csv.gz (every peak), atac_peak_class_by_rank.csv, atac_peak_class_shares.csv,
#          atac_concentration.csv
# Usage: Rscript 04_feature_importance/12_atac_peaks.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(ensembldb) })

# SHAP tables folder (input and output), cCRE BED folder, prefixes of the mouse populations
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
CCRE_DIR <- file.path(RESULTS_ROOT, "downsrteam_analysis_script/annotation_beds/ENCODE_cCRE")
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
# SCREEN classes from most to least specific, and their labels
CLASS_ORDER <- c("PLS", "pELS", "dELS", "CA-H3K4me3", "CA-CTCF", "CA-TF", "TF", "CA")
CLASS_LABELS <- c(PLS = "Promoter-like", pELS = "Proximal enhancer-like", dELS = "Distal enhancer-like",
                  `CA-H3K4me3` = "Accessible + H3K4me3", `CA-CTCF` = "Accessible + CTCF", `CA-TF` = "Accessible + TF",
                  TF = "TF only", CA = "Accessible only", none = "No cCRE")
# cCRE BED and Ensembl gene annotation of each genome
CCRE_FILES <- c(hg38 = "hg38/GRCh38-cCREs.bed", mm10 = "mm10/mm10-cCREs.bed")
ENSDB <- list(hg38 = EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, mm10 = EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)

# Peaks of every target with SHAP values, ATAC-only arm, main-analysis populations, with the gene's ATAC-only random forest Spearman
sel <- fread(file.path(FIG_ROOT, "tables", "main", "fig3_source_data.csv"))[
  Model == "RandomForest" & Approach == "Peaks", .(Context = Dataset, Gene = as.character(Gene), ATAC_spearman = Spearman)]
peaks <- fread(file.path(SHAP_DIR, "shap_atac_peaks.csv.gz"))[Study == "Internal" & Arm == "ATAC only"]
peaks <- merge(peaks, sel, by = c("Context", "Gene"))
# Coordinates from the peak name; genome, peak center and number of peaks per gene
peaks[, c("chr", "start", "end") := tstrsplit(Feature, "-", type.convert = TRUE)]
peaks[, `:=`(Genome = ifelse(startsWith(Context, MOUSE[1]) | startsWith(Context, MOUSE[2]), "mm10", "hg38"), Centre = (start + end) / 2,
             N_peaks = .N), by = .(Context, Gene)]

# TSS and strand of every gene; cCRE class of every peak
for (g in names(ENSDB)) {
  # One record per gene name; TSS = start (+ strand) or end (- strand); added to the peaks of this genome
  gn <- genes(ENSDB[[g]]); gn <- gn[gn$gene_name != "" & !duplicated(gn$gene_name)]
  info <- data.table(Gene = gn$gene_name, Strand = as.character(strand(gn)), TSS = ifelse(as.character(strand(gn)) == "-", end(gn), start(gn)))
  peaks[Genome == g, c("Strand", "TSS") := info[.SD, on = "Gene", .(Strand, TSS)]]
  # cCREs (BED 0-based start, so +1) overlapping each peak; most specific class per peak, "none" without overlap
  b <- fread(file.path(CCRE_DIR, CCRE_FILES[[g]]), header = FALSE, select = c(1:3, 6), col.names = c("chr", "s", "e", "class"))
  idx <- which(peaks$Genome == g)
  hits <- as.data.table(findOverlaps(GRanges(peaks$chr[idx], IRanges(peaks$start[idx], peaks$end[idx])), GRanges(b$chr, IRanges(b$s + 1, b$e))))
  hits[, class := b$class[subjectHits]]
  cls <- hits[, .(Class = CLASS_ORDER[min(match(class, CLASS_ORDER), na.rm = TRUE)]), by = queryHits]
  peaks[idx, Class := "none"]; peaks[idx[cls$queryHits], Class := cls$Class]
}
# Signed TSS distance (kb, negative upstream) and class label
peaks[, `:=`(Signed_kb = ifelse(Strand == "-", TSS - Centre, Centre - TSS) / 1000,
             Class = factor(CLASS_LABELS[Class], levels = CLASS_LABELS))]
# Tissue, level and label of each population; annotation table saved
ctx <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level, Label)]
peaks <- merge(peaks, ctx, by = "Context")
peaks[, Level := factor(ifelse(Level == "Tissue", "Whole tissues", "Cell types"), levels = c("Whole tissues", "Cell types"))]
fwrite(peaks[, .(Context, Tissue, Level, Label, Gene, ATAC_spearman, Feature, Peak_rank, SHAP, Share, N_peaks, Signed_kb, Class)],
       file.path(SHAP_DIR, "atac_peak_annotation.csv.gz"))
message(uniqueN(peaks[, paste(Context, Gene)]), " genes, ", nrow(peaks), " peaks in ", uniqueN(peaks$Context), " contexts")

# By rank: cCRE class by peak rank (rank 1-3 and the other peaks), per level
by_rank <- peaks[SHAP > 0 | Peak_rank > 3][, Rank_group := factor(ifelse(Peak_rank <= 3, paste("Rank", Peak_rank), "Other peaks"),
                                                                  levels = c("Rank 1", "Rank 2", "Rank 3", "Other peaks"))][
  , .N, by = .(Level, Rank_group, Class)][, Share := 100 * N / sum(N), by = .(Level, Rank_group)]
fwrite(by_rank, file.path(SHAP_DIR, "atac_peak_class_by_rank.csv"))

# Class shares per cCRE class and level: % of all peaks, % of the genes' top peaks (rank 1, genes with any ATAC importance) and
#    % of the ATAC importance (each gene's peak shares summed per class over the number of genes, so every gene weighs
#    the same); plus the over-representation among top peaks (% top peaks / % peaks)
MEASURES <- c("All peaks", "Top peak of the gene", "ATAC importance")
# Genes per level (denominator of the importance share)
n_genes <- peaks[, .(Genes = uniqueN(paste(Context, Gene))), by = Level]
cls <- merge(merge(peaks[, .(`All peaks` = .N), by = .(Level, Class)][, `All peaks` := 100 * `All peaks` / sum(`All peaks`), by = Level],
                   peaks[Peak_rank == 1 & SHAP > 0, .(`Top peak of the gene` = .N), by = .(Level, Class)][
                     , `Top peak of the gene` := 100 * `Top peak of the gene` / sum(`Top peak of the gene`), by = Level],
                   by = c("Level", "Class"), all = TRUE),
             merge(peaks[, .(Share_sum = sum(Share)), by = .(Level, Class)], n_genes, by = "Level")[
               , .(Level, Class, `ATAC importance` = 100 * Share_sum / Genes)], by = c("Level", "Class"), all = TRUE)
# Classes missing from a measure set to 0; over-representation; table saved
for (m in MEASURES) cls[is.na(get(m)), (m) := 0]
cls[, Top_peak_over_representation := `Top peak of the gene` / `All peaks`]
fwrite(cls[order(Level, Class)], file.path(SHAP_DIR, "atac_peak_class_shares.csv"))

# Concentration: share of the gene's ATAC importance in its top peak and top 3, against an even split
conc <- peaks[, .(Top1 = 100 * max(Share), Top3 = 100 * sum(sort(Share, decreasing = TRUE)[1:min(3, .N)]), N_peaks = .N),
              by = .(Level, Context, Gene)][, `:=`(Even1 = 100 / N_peaks, Even3 = 100 * pmin(3, N_peaks) / N_peaks)]
fwrite(conc, file.path(SHAP_DIR, "atac_concentration.csv"))
# Log: promoter and distal enhancer shares at rank 1 vs other peaks; median concentration per level
print(by_rank[Rank_group %in% c("Rank 1", "Other peaks") & Class %in% c("Promoter-like", "Distal enhancer-like")][order(Level, Rank_group)])
print(conc[, .(Top1 = median(Top1), Even1 = median(Even1), Top3 = median(Top3), Even3 = median(Even3), N_peaks = median(N_peaks)), by = Level])
message("Done")
