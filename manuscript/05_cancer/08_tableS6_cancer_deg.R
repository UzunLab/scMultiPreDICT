# Supplementary Table S6: differential expression (pseudobulk DESeq2, sinonasal SCC tumours CA5 + CA8 vs normals HC1 + HC2,
# 05_cancer/02_scc_pseudobulk_deg.R) of the RNA predictors in Figure 8c (SCC panels: tumor-1, tumor-2, combined) and 8d, and of all tested genes.
#   predictors  one row per panel and predictor: figure panel, sample, rank, predictor (as labelled in the figure) and its
#               gene name in the count matrices, drug status, log2 fold change (tumour/normal), adjusted P, DEG (padj < 0.05
#               and |log2FC| > 1), direction, mean normalised counts in tumours and normals
#   all genes   the full DESeq2 table
# Printed: DEGs per panel and direction; tumour-specific or tumour-enriched predictors present in both tumours that are
# anti-cancer drug targets (for the Results text).
# Inputs: tables/cancer_deg/scc_tumor_vs_normal_pseudobulk_deseq2.csv (05_cancer/02_scc_pseudobulk_deg.R), tables/main/fig8c_tumors_combined.csv (05_cancer/06_fig8c_tumors_combined.R),
#         tables/shap/cancer_scc_tumour_vs_normal_predictors.csv (05_cancer/05_tumor_specific_druggable.R)
# Outputs: tables/supplementary/final/Supplementary_Table_S6_cancer_deg_predictors.csv, Supplementary_Table_S6_cancer_deg_all_genes.csv
# Usage: Rscript 05_cancer/08_tableS6_cancer_deg.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# SHAP tables and output folders; predictors in Figure 8d
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
OUT_DIR <- file.path(FIG_ROOT, "tables", "supplementary", "final")
N_PANEL <- 10
# Figure 8c SCC panels and their sample labels in the table
SCC <- c(`tumor-1` = "SCC tumor CA5", `tumor-2` = "SCC tumor CA8", combined = "SCC combined (CA5 and CA8)")
# Drug status labels of 05_cancer/05_tumor_specific_druggable.R renamed to those of the figures
DRUG_LABELS <- c(`Anti-cancer drug target` = "Cancer drug target", `Other approved drug` = "Other drug target",
                 `No approved drug` = "No known drugs")

# DESeq2 table with mean normalized counts per condition; tumor-vs-normal predictor table
res <- fread(file.path(FIG_ROOT, "tables", "cancer_deg", "scc_tumor_vs_normal_pseudobulk_deseq2.csv"))
res[, `:=`(Mean_norm_tumor = (Norm_CA5 + Norm_CA8) / 2, Mean_norm_normal = (Norm_HC1 + Norm_HC2) / 2)]
fa <- fread(file.path(SHAP_DIR, "cancer_scc_tumour_vs_normal_predictors.csv"))

# Figure 8c SCC panels: predictors, ranks, labels and drug status as drawn (05_cancer/06_fig8c_tumors_combined.R)
c8 <- fread(file.path(FIG_ROOT, "tables", "main", "fig8c_tumors_combined.csv"))[Type == "SCC"][
  , .(Panel = "8c", Sample = SCC[Panel], Rank, Gene = Predictor, Predictor = Shown_as, Drug)]
# Figure 8d: tumour-specific or tumour-enriched predictors in both tumours (as 05_cancer/05_tumor_specific_druggable.R); drug status from 05_cancer/05_tumor_specific_druggable.R's table
d8 <- fa[Class %in% c("Tumour-specific", "Tumour-enriched") & CA5 > 0 & CA8 > 0][order(-Tumour_mean, Feature)][seq_len(N_PANEL),
  .(Panel = "8d", Sample = "SCC tumors vs normals", Rank = seq_len(N_PANEL), Gene = Feature, Predictor = Feature,
    Drug = unname(DRUG_LABELS[as.character(Drug)]))]
# Both panels; missing drug status = no known drugs; DESeq2 columns added
p <- rbind(c8, d8)
p[is.na(Drug), Drug := "No known drugs"]
p <- merge(p, res[, .(Gene, log2FC = log2FoldChange, lfcSE, padj, DEG, Direction, Mean_norm_tumor, Mean_norm_normal)],
           by = "Gene", all.x = TRUE)
# Direction: not tested (no DESeq2 row), not DEG, or up/down; rows in panel order
p[is.na(DEG), `:=`(DEG = FALSE, Direction = "Not tested")]
p[DEG == FALSE & Direction != "Not tested", Direction := "Not DEG"]
p <- p[order(Panel, factor(Sample, levels = c(SCC, "SCC tumors vs normals")), Rank)]
# Rounded values (3 decimals; padj 3 significant digits); both tables saved
num <- c("log2FC", "lfcSE", "Mean_norm_tumor", "Mean_norm_normal")
p[, (num) := lapply(.SD, round, 3), .SDcols = num][, padj := signif(padj, 3)]
fwrite(p[, .(Panel, Sample, Rank, Predictor, Gene_in_count_matrix = Gene, Drug, log2FC, lfcSE, padj, DEG, Direction, Mean_norm_tumor, Mean_norm_normal)],
       file.path(OUT_DIR, "Supplementary_Table_S6_cancer_deg_predictors.csv"))
fwrite(res[order(padj), .(Gene, Base_mean = round(baseMean, 3), log2FC = round(log2FoldChange, 3), lfcSE = round(lfcSE, 3),
                          Stat = round(stat, 3), P = signif(pvalue, 3), padj = signif(padj, 3), DEG, Direction,
                          Norm_CA5 = round(Norm_CA5, 2), Norm_CA8 = round(Norm_CA8, 2), Norm_HC1 = round(Norm_HC1, 2), Norm_HC2 = round(Norm_HC2, 2))],
       file.path(OUT_DIR, "Supplementary_Table_S6_cancer_deg_all_genes.csv"))

# Log: DEGs per panel, down-regulated predictors, overall DEG counts
print(p[, .(Predictors = .N, DEG = sum(DEG), Up = sum(Direction == "Up in tumor"), Down = sum(Direction == "Down in tumor"),
            Not_DEG = paste(Predictor[!DEG], collapse = ", ")), by = .(Panel, Sample)])
print(p[DEG == TRUE & Direction == "Down in tumor", .(Panel, Sample, Predictor, log2FC)])
cat(sprintf("Tested %d genes; DEGs %d (up %d, down %d)\n", nrow(res), sum(res$DEG), sum(res$DEG & res$log2FoldChange > 0), sum(res$DEG & res$log2FoldChange < 0)))
# Log: tumor-specific or -enriched predictors (in both tumors, and all) that are anti-cancer drug targets
tb <- fa[Class %in% c("Tumour-specific", "Tumour-enriched") & CA5 > 0 & CA8 > 0]
cat(sprintf("Tumour-specific or -enriched predictors in both tumours: %d; anti-cancer drug targets: %d (%s)\n", nrow(tb),
            tb[Anti_cancer %in% TRUE, .N], tb[Anti_cancer %in% TRUE][order(-Tumour_mean), paste(Feature, collapse = ", ")]))
cat(sprintf("All tumour-specific or -enriched: %d; anti-cancer: %d\n", fa[Class %in% c("Tumour-specific", "Tumour-enriched"), .N],
            fa[Class %in% c("Tumour-specific", "Tumour-enriched") & Anti_cancer %in% TRUE, .N]))
