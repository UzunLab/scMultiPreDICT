# Example genes shown in Figure 4D and Figure 6f (same genes in both), random forest, three arms on the same genes and
# test cells. Main set (KNOWN): well-known cell-type markers with a strong ATAC-only score and SHAP in all three arms;
# backup set (GAIN): genes with a known function in the cell type, among the context's top 50 by ATAC-only score,
# that gain >= 0.05 from adding ATAC: WWTR1, Fgf4, Cdh2, RAB27B, Acvr2b.
#   fig4d_examples_<set>   observed against predicted test expression per arm (values inverse-normal quantile
#                          transformed for display; Spearman of the untransformed values)
#   fig6f_examples_<set>   the gene's top N_FEAT features by mean |SHAP| per arm, as their share of the gene's total
#                          importance; RNA predictors blue, ATAC peaks red and named by position to the TSS and cCRE class
# Inputs: predictions_test.csv of the three arms (TARGETS1000), tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R),
#         tables/shap/atac_peak_annotation.csv.gz (04_feature_importance/12_atac_peaks.R)
# Outputs: figures/main/Figure_4/fig4d_examples_known.pdf/png, fig4d_examples_gain.pdf/png;
#          figures/main/Figure_6/fig6f_examples_known.pdf/png, fig6f_examples_gain.pdf/png; tables/shap/example_genes.csv
# Usage: Rscript 02_main_benchmark/08_fig4_example_genes.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

N_FEAT <- 8
BASE <- 7
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
FIG4 <- file.path(FIG_ROOT, "figures", "main", "Figure_4")
FIG6 <- file.path(FIG_ROOT, "figures", "main", "Figure_6")
ARM_TITLES <- c(rna = "RNA only", atac = "ATAC only", combined = "RNA + ATAC")
TYPE_COLOURS <- c(`RNA predictor` = "#2166ac", `ATAC peak` = "#b2182b")
EXAMPLES <- rbind(
  data.table(Set = "known", Context = c("PBMC_10K_D1_Tcells", "E7.5_rep2_Nascent_mesoderm", "MOUSE_BRAIN_Neurons", "HUMAN_HEART_RV_Ventricular_cardiomyocytes"),
             Gene = c("CCL5", "Fst", "Slc17a7", "MYH7")),
  data.table(Set = "gain", Context = c("HUMAN_LUNG_AT1", "E7.5_rep2_Nascent_mesoderm", "E7.5_rep2_Mesenchyme",
                                       "PBMC_10K_D1_NK", "E7.5_rep2_ExE_endoderm"),
             Gene = c("WWTR1", "Fgf4", "Cdh2", "RAB27B", "Acvr2b")))
ctx <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Label)]
EXAMPLES <- merge(EXAMPLES, ctx, by = "Context", sort = FALSE)
EXAMPLES[, Row := sprintf("%s\n%s: %s", Gene, Tissue, Label)]
# Row label for the scatter grid: gene in italics over its context (plotmath)
SHORT_TISSUE <- c(`Mouse embryo` = "Embryo", `Human PBMC` = "PBMC", `Mouse brain` = "Brain", `Human heart` = "Heart", `Human lung` = "Lung")
EXAMPLES[, Row_label := sprintf('atop(italic("%s"), scriptstyle("%s: %s"))', Gene, SHORT_TISSUE[Tissue],
                                ifelse(grepl("^[A-Z]{2,}|^ExE", Label), Label, tolower(Label)))]
ARM_POINT_COLOURS <- setNames(FEATURE_ARM_COLOURS[c("RNA only", "ATAC only", "RNA + ATAC")], ARM_TITLES)

# Test predictions of one arm, context and gene: observed, random forest prediction
read_rf <- function(arm, ds, gene) {
  dir <- Sys.glob(file.path(T1000_ROOT, ARM_DIR[[arm]], "results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath(arm)))[1]
  p <- fread(file.path(dir, gene, "predictions_test.csv"))
  data.table(Observed = p[[2]], Predicted = p[["RandomForest"]])
}
# Inverse-normal quantile transform (average ranks for ties)
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
points <- rbindlist(lapply(seq_len(nrow(EXAMPLES)), function(i) {
  g <- EXAMPLES[i]
  rbindlist(lapply(names(ARM_TITLES), function(a) {
    p <- read_rf(a, g$Context, g$Gene)
    p[, `:=`(Set = g$Set, Row = g$Row, Arm = ARM_TITLES[[a]], Rho = cor(Observed, Predicted, method = "spearman"),
             Observed_int = int(Observed), Predicted_int = int(Predicted))]
  }))
}))
points[, Arm := factor(Arm, levels = ARM_TITLES)]
fwrite(dcast(unique(points[, .(Set, Row, Arm, Rho)]), Set + Row ~ Arm, value.var = "Rho"), file.path(SHAP_DIR, "example_genes.csv"))

# Figure 4D: observed against predicted, genes (rows) by arm (columns); points and rho in the arm colour, gene (italic)
# and context as row labels on the left
scatter_grid <- function(set) {
  labs_row <- EXAMPLES[Set == set, setNames(Row_label, Row)]
  d <- points[Set == set][, Row := factor(labs_row[Row], levels = labs_row)]
  rho <- unique(d[, .(Row, Arm, Rho)])
  ggplot(d, aes(Observed_int, Predicted_int, colour = Arm)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_point(size = 0.9, alpha = 0.55, stroke = 0) +
    geom_text(data = rho, aes(x = -3, y = 3, label = sprintf("ρ = %.2f", Rho)), hjust = 0, vjust = 1,
              size = 2.1, family = FONT, fontface = "bold") +
    scale_colour_manual(values = ARM_POINT_COLOURS, guide = "none") +
    scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
    facet_grid(Row ~ Arm, switch = "y", labeller = labeller(Row = label_parsed)) +
    coord_equal(xlim = c(-3.2, 3.2), ylim = c(-3.2, 3.2), expand = FALSE) +
    labs(x = "Observed expression (quantile normalized)", y = "Predicted (quantile normalized)") +
    theme_template(BASE) + theme(strip.placement = "outside",
                                 strip.text.y.left = element_text(angle = 0, hjust = 1, size = BASE),
                                 strip.text.x = element_text(face = "bold"),
                                 panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.3),
                                 panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
                                 panel.spacing = unit(1.5, "mm"))
}

# Figure 6f: top features per arm; peaks named by position to the TSS and cCRE class (annotation of 04_feature_importance/12_atac_peaks.R)
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == "Internal" & Rank <= N_FEAT]
top <- merge(top, EXAMPLES[, .(Set, Context, Gene, Row)], by = c("Context", "Gene"))
ann <- unique(fread(file.path(SHAP_DIR, "atac_peak_annotation.csv.gz"))[, .(Context, Gene, Feature, Signed_kb, Class)])
top <- merge(top, ann, by = c("Context", "Gene", "Feature"), all.x = TRUE)
top[, `:=`(Kind = ifelse(Type == "RNA", "RNA predictor", "ATAC peak"),
           Name = ifelse(Type == "RNA", Feature, ifelse(is.na(Signed_kb), Feature, sprintf("peak %+.0f kb, %s", Signed_kb, tolower(Class)))))]
importance_bars <- function(set) {
  d <- top[Set == set][, `:=`(Arm = factor(Arm, levels = ARM_TITLES), Row = factor(Row, levels = EXAMPLES[Set == set, Row]))]
  d[, Key := factor(paste(Row, Arm, Rank, sep = "|"), levels = rev(unique(paste(Row, Arm, Rank, sep = "|")[order(Row, Arm, Rank)])))]
  ggplot(d, aes(100 * Share, Key, fill = Kind)) + geom_col(width = 0.75) +
    scale_y_discrete(labels = setNames(d$Name, as.character(d$Key))) +
    scale_fill_manual(values = TYPE_COLOURS, name = NULL) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(~ Row + Arm, scales = "free", ncol = 3, labeller = function(l) list(paste(sub("\n.*", "", l$Row), "|", l$Arm))) +
    labs(x = "Share of the gene's importance (%, mean |SHAP|)", y = NULL,
         title = sprintf("Top %d features per arm (random forest SHAP)", N_FEAT)) +
    theme_template(BASE) + theme(legend.position = "top", axis.text.y = element_text(size = BASE - 1.5),
                                 strip.text = element_text(size = BASE - 0.5), plot.title = element_text(face = "bold", size = BASE + 1))
}

for (s in unique(EXAMPLES$Set)) {
  n <- nrow(EXAMPLES[Set == s])
  save_panel_to(scatter_grid(s), FIG4, paste0("fig4d_examples_", s), 105, 16 + 27 * n)
  save_panel_to(importance_bars(s), FIG6, paste0("fig6f_examples_", s), 180, 15 + 38 * n)
}
# Figure 6 (main): RNA + ATAC arm only, top N_FEAT features of eight genes with an ATAC peak among their top N_FEAT
# predictors (CD8A, CCL4, GNLY, GNAQ, Abcb4, BAHD1, Mpzl1, Id1; every tissue); peaks shown by their coordinates, RNA predictors in italics; distance to the TSS and ENCODE
# cCRE class of each peak (as in 04_feature_importance/12_atac_peaks.R) written to the table
SHAP6 <- data.table(Context = c("PBMC_10K_D1_Tcells", "PBMC_10K_D1_Mono", "PBMC_10K_D1_NK", "HUMAN_HEART_RV_Pericytes",
                                "MOUSE_BRAIN_Microglia", "HUMAN_LUNG_Macrophages", "E7.5_rep2_Rostral_neurectoderm", "E7.5_rep2_ExE_endoderm"),
                    Gene = c("CD8A", "CCL4", "GNLY", "GNAQ", "Abcb4", "BAHD1", "Mpzl1", "Id1"))
SHAP6 <- merge(SHAP6, ctx, by = "Context", sort = FALSE)
SHAP6[, Panel := sprintf('italic("%s")~"(%s: %s)"', Gene, SHORT_TISSUE[Tissue], Label)]
CCRE_DIR <- file.path(RESULTS_ROOT, "downsrteam_analysis_script/annotation_beds/ENCODE_cCRE")
CCRE_FILES <- c(hg38 = "hg38/GRCh38-cCREs.bed", mm10 = "mm10/mm10-cCREs.bed")
CLASS_ORDER <- c("PLS", "pELS", "dELS", "CA-H3K4me3", "CA-CTCF", "CA-TF", "TF", "CA")
CLASS_LABELS <- c(PLS = "promoter-like", pELS = "proximal enhancer-like", dELS = "distal enhancer-like", `CA-H3K4me3` = "accessible + H3K4me3",
                  `CA-CTCF` = "accessible + CTCF", `CA-TF` = "accessible + TF", TF = "TF only", CA = "accessible only", none = "no cCRE")
t6 <- merge(fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == "Internal" & Arm == "RNA + ATAC" & Rank <= N_FEAT],
            SHAP6[, .(Context, Gene, Panel)], by = c("Context", "Gene"))
# Peak position to the gene's TSS (strand-aware, negative = upstream) and most specific overlapping cCRE class
pk <- t6[Type == "ATAC"]
pk[, c("chr", "start", "end") := tstrsplit(Feature, "-", type.convert = TRUE)]
pk[, Genome := ifelse(startsWith(Context, "E7.5") | startsWith(Context, "MOUSE"), "mm10", "hg38")]
for (g in unique(pk$Genome)) {
  db <- if (g == "mm10") EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79 else EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86
  gn <- ensembldb::genes(db); gn <- gn[gn$gene_name != "" & !duplicated(gn$gene_name)]
  info <- data.table(Gene = gn$gene_name, Strand = as.character(BiocGenerics::strand(gn)),
                     TSS = ifelse(as.character(BiocGenerics::strand(gn)) == "-", BiocGenerics::end(gn), BiocGenerics::start(gn)))
  pk[Genome == g, c("Strand", "TSS") := info[.SD, on = "Gene", .(Strand, TSS)]]
  b <- fread(file.path(CCRE_DIR, CCRE_FILES[[g]]), header = FALSE, select = c(1:3, 6), col.names = c("chr", "s", "e", "class"))
  idx <- which(pk$Genome == g)
  hits <- as.data.table(GenomicRanges::findOverlaps(GenomicRanges::GRanges(pk$chr[idx], IRanges::IRanges(pk$start[idx], pk$end[idx])),
                                                     GenomicRanges::GRanges(b$chr, IRanges::IRanges(b$s + 1, b$e))))
  hits[, class := b$class[subjectHits]]
  cls <- hits[, .(Class = CLASS_ORDER[min(match(class, CLASS_ORDER), na.rm = TRUE)]), by = queryHits]
  pk[idx, Class := "none"]; pk[idx[cls$queryHits], Class := cls$Class]
}
pk[, Signed_kb := ifelse(Strand == "-", TSS - (start + end) / 2, (start + end) / 2 - TSS) / 1000]
t6 <- merge(t6, pk[, .(Context, Gene, Feature, Signed_kb, Class)], by = c("Context", "Gene", "Feature"), all.x = TRUE)
t6[, `:=`(Kind = ifelse(Type == "RNA", "RNA predictor", "ATAC peak"),
          Name = ifelse(Type == "RNA", Feature, sprintf("peak %+.0f kb, %s", Signed_kb, CLASS_LABELS[Class])),
          # Axis label: RNA predictors in italics (gene names), peaks by their coordinates (plotmath)
          Axis_label = ifelse(Type == "RNA", sprintf('italic("%s")', Feature), sprintf('"%s"', Feature)),
          Panel = factor(Panel, levels = SHAP6$Panel))]
t6[, Key := factor(paste(Panel, Rank, sep = "|"), levels = rev(paste(rep(levels(Panel), each = N_FEAT), seq_len(N_FEAT), sep = "|")))]
fwrite(t6[order(Panel, Rank), .(Context, Gene, Rank, Type, Feature, Name, Share, Signed_kb, Class)], file.path(SHAP_DIR, "fig6_shap_example_features.csv"))
save_panel_to(ggplot(t6, aes(100 * Share, Key, fill = Kind)) + geom_col(width = 0.75) +
                scale_y_discrete(labels = function(k) parse(text = setNames(t6$Axis_label, as.character(t6$Key))[k])) +
                scale_fill_manual(values = TYPE_COLOURS, name = NULL) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
                facet_wrap(~ Panel, ncol = 2, scales = "free", labeller = label_parsed) +
                labs(x = "Share of the gene's importance (%, mean |SHAP|)", y = NULL) +
                theme_template(BASE) + theme(legend.position = "top", axis.text.y = element_text(size = BASE - 1.5),
                                             strip.text = element_text(size = BASE - 0.5), strip.clip = "off", plot.margin = margin(5, 22, 5, 5)),
              FIG6, "fig6f_shap_examples_combined", 130, 175)
print(t6[order(Panel, Rank), .(Gene, Rank, Name, Share = round(100 * Share, 1))], nrows = 60)

print(dcast(unique(points[, .(Set, Row = sub("\n", " ", Row), Arm, Rho = round(Rho, 2))]), Set + Row ~ Arm, value.var = "Rho"))
message("Done")
