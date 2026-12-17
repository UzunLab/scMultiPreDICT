# Differentially expressed genes between sinonasal SCC tumours (CA5, CA8) and normals (HC1, HC2): pseudobulk DESeq2.
# Counts of all genes from the raw 10x matrices (GSE277797), summed over the cells kept after QC in each sample (the
# cells of the split objects); design ~ condition (2 tumours vs 2 normals). Genes with at least MIN_COUNT counts in at
# least two samples are tested. DEG: padj < PADJ and |log2 fold change| > LFC (log2FC > 0 = higher in tumours).
# The Figure 8c (SCC panels) and 8d predictors that are DEGs are printed.
# Inputs: raw matrices DATA_ROOT/HUMAN_SQUAMOUS_CELL_CARCINOMA_GSE277797/h5_to_mtx/<sample>/; split objects
#         RESULTS_ROOT/scRNA_scATAC/data/processed/splits/; tables/shap/shared_predictors_frequency.csv (04_feature_importance/05_shared_predictors.R),
#         cancer_scc_tumour_vs_normal_predictors.csv (05_cancer/05_tumor_specific_druggable.R)
# Outputs: tables/cancer_deg/scc_tumor_vs_normal_pseudobulk_deseq2.csv (all tested genes),
#          scc_pseudobulk_counts.csv (summed counts per sample)
# Usage: Rscript 05_cancer/02_scc_pseudobulk_deg.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(DESeq2) })

# DEG thresholds (adjusted P, |log2 fold change|); counts a gene needs in two samples
PADJ <- 0.05
LFC <- 1
MIN_COUNT <- 10
# Sample = condition
SAMPLES <- c(CA5 = "tumor", CA8 = "tumor", HC1 = "normal", HC2 = "normal")
# Raw matrices, split objects and output folders; stop if the output exists
RAW <- file.path(DATA_ROOT, "HUMAN_SQUAMOUS_CELL_CARCINOMA_GSE277797", "h5_to_mtx")
SPLITS <- file.path(RESULTS_ROOT, "scRNA_scATAC", "data", "processed", "splits")
OUT <- file.path(FIG_ROOT, "tables", "cancer_deg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(OUT, "scc_tumor_vs_normal_pseudobulk_deseq2.csv"))) stop("Output exists; move it before rerunning")

# Summed counts of the QC-kept cells per sample (gene symbols made unique as in Read10X)
pb <- sapply(names(SAMPLES), function(s) {
  # Raw matrix, features and barcodes; gene expression rows only
  m <- readMM(file.path(RAW, s, "matrix.mtx.gz"))
  f <- fread(file.path(RAW, s, "features.tsv.gz"), header = FALSE)
  b <- fread(file.path(RAW, s, "barcodes.tsv.gz"), header = FALSE)$V1
  rna <- if (ncol(f) >= 3) f$V3 == "Gene Expression" else rep(TRUE, nrow(f))
  rownames(m) <- make.unique(f$V2); colnames(m) <- b
  m <- m[rna, , drop = FALSE]
  # QC-kept barcodes from the split object; stop unless all are in the raw matrix; row sums over them
  keep <- colnames(readRDS(file.path(SPLITS, paste0("Squamous_Carcinoma_", s), paste0("Squamous_Carcinoma_", s, "_seurat_obj_with_splits.rds"))))
  hit <- intersect(keep, b)
  message(sprintf("%s: %d raw genes, %d QC cells, %d matched", s, nrow(m), length(keep), length(hit)))
  if (length(hit) != length(keep)) stop(s, ": not all QC cells found in the raw barcodes")
  Matrix::rowSums(m[, hit])
})
# Integer counts; table saved
pb <- round(pb)
fwrite(data.table(Gene = rownames(pb), pb), file.path(OUT, "scc_pseudobulk_counts.csv"))

# DESeq2: tumour vs normal
# Genes with MIN_COUNT in two samples; condition table (normal = reference); DESeq2 fit and tumor-vs-normal results
pb <- pb[rowSums(pb >= MIN_COUNT) >= 2, ]
cd <- data.frame(condition = factor(SAMPLES, levels = c("normal", "tumor")), row.names = names(SAMPLES))
dds <- DESeq(DESeqDataSetFromMatrix(pb, cd, ~ condition), quiet = TRUE)
res <- as.data.table(as.data.frame(results(dds, contrast = c("condition", "tumor", "normal"))), keep.rownames = "Gene")
# DEG flag and direction
res[, `:=`(DEG = !is.na(padj) & padj < PADJ & abs(log2FoldChange) > LFC,
           Direction = fifelse(log2FoldChange > 0, "Up in tumor", "Down in tumor"))]
# Normalized counts per sample added; sorted by adjusted P; table saved; DEG counts in the log
norm <- as.data.table(counts(dds, normalized = TRUE), keep.rownames = "Gene")
setnames(norm, names(SAMPLES), paste0("Norm_", names(SAMPLES)))
res <- merge(res, norm, by = "Gene")[order(padj)]
fwrite(res, file.path(OUT, "scc_tumor_vs_normal_pseudobulk_deseq2.csv"))
message(sprintf("Tested %d genes; DEGs %d (up %d, down %d)", nrow(res), sum(res$DEG),
                sum(res$DEG & res$log2FoldChange > 0), sum(res$DEG & res$log2FoldChange < 0)))

# Figure 8c SCC panels (top 10 per sample, as in 05_cancer/04_druggable_predictors.R) and 8d (as in 05_cancer/05_tumor_specific_druggable.R): which predictors are DEGs
# Top 10 shared predictors of each SCC sample
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
sh <- fread(file.path(SHAP_DIR, "shared_predictors_frequency.csv"))[Study == "Cancer" & grepl("Squamous", Context)][
  order(Context, -Frequency, -Total)][, head(.SD, 10), by = Context]
# Figure 8d predictors: tumor-specific or tumor-enriched, in both tumors, top 10 by tumor mean
fa <- fread(file.path(SHAP_DIR, "cancer_scc_tumour_vs_normal_predictors.csv"))
d8 <- fa[Class %in% c("Tumour-specific", "Tumour-enriched") & CA5 > 0 & CA8 > 0][order(-Tumour_mean, Feature)][seq_len(min(10, .N))]
# DESeq2 result of each listed gene, printed for both panels
show <- function(g) res[match(g, Gene), .(Gene = g, log2FC = round(log2FoldChange, 2), padj = signif(padj, 2), DEG)]
cat("\nFigure 8c (SCC panels)\n"); print(sh[, cbind(Context = Context, show(Feature))])
cat("\nFigure 8d\n"); print(show(d8$Feature))
