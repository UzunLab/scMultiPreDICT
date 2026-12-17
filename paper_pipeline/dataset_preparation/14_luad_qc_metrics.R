# Lung adenocarcinoma (GSE304587, tumours T255 and T264, one shared 10x multiome library): joins the authors' RNA and
# ATAC objects per tumour, links the ATAC assay to the local indexed fragment file, and computes per-cell QC metrics
# (RNA counts, genes, mitochondrial %, ATAC counts in peaks, nucleosome signal, TSS enrichment). No cells are removed;
# the metrics are used to choose QC thresholds for build_input_object.R.
# Usage: Rscript 14_luad_qc_metrics.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({ library(Seurat); library(Signac); library(dplyr); library(tidyr); library(ggplot2) })

# Input folder, fragment file, output folder and tumours
DATA_DIR <- file.path(DATA_ROOT, "HUMAN_LUNG_ADENOCARCINOMA_GSE304587")
FRAGMENTS <- file.path(DATA_DIR, "GSM9153532_atac_fragments.tsv.gz")
OUT_DIR <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-19/luad")
SAMPLES <- c("T255", "T264")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Join, compute and save the QC metrics of each tumour
metrics <- list()
for (s in SAMPLES) {
  rna <- readRDS(file.path(DATA_DIR, sprintf("GSE304587_%s_RNA.rds", s)))
  atac <- readRDS(file.path(DATA_DIR, sprintf("GSE304587_%s_ATAC.rds", s)))
  # Stop unless both objects have the same cells
  stopifnot(identical(colnames(rna), colnames(atac)))
  # RNA counts with the authors' cell barcodes
  obj <- CreateSeuratObject(counts = GetAssayData(rna, assay = "RNA", layer = "counts"), assay = "RNA")
  obj$Sample <- s
  # ATAC counts in the authors' peaks, linked to the local fragment file for this tumour's cells
  fragments <- CreateFragmentObject(path = FRAGMENTS, cells = colnames(obj), validate.fragments = TRUE)
  obj[["ATAC"]] <- CreateChromatinAssay(counts = GetAssayData(atac, assay = "ATAC", layer = "counts"),
                                        fragments = fragments, annotation = Annotation(atac[["ATAC"]]))
  # QC metrics
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-", assay = "RNA")
  DefaultAssay(obj) <- "ATAC"
  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj, fast = TRUE)
  # Save the unfiltered object and keep its per-cell metrics
  saveRDS(obj, file.path(OUT_DIR, sprintf("LUAD_%s_unfiltered.rds", s)))
  metrics[[s]] <- obj@meta.data %>% tibble::rownames_to_column("Cell") %>%
    select(Cell, Sample, nCount_RNA, nFeature_RNA, percent.mt, nCount_ATAC, nFeature_ATAC, nucleosome_signal, TSS.enrichment)
  rm(rna, atac, obj); invisible(gc())
}
# Per-cell metrics of both tumours
metrics <- bind_rows(metrics)
write.csv(metrics, file.path(OUT_DIR, "LUAD_qc_metrics_per_cell.csv"), row.names = FALSE)

# Quantiles of every metric per tumour
long <- metrics %>% pivot_longer(-c(Cell, Sample), names_to = "Metric", values_to = "Value")
quantiles <- long %>% group_by(Sample, Metric) %>%
  summarise(q01 = quantile(Value, 0.01, na.rm = TRUE), q05 = quantile(Value, 0.05, na.rm = TRUE),
            q50 = median(Value, na.rm = TRUE), q95 = quantile(Value, 0.95, na.rm = TRUE),
            q99 = quantile(Value, 0.99, na.rm = TRUE), .groups = "drop")
write.csv(quantiles, file.path(OUT_DIR, "LUAD_qc_metric_quantiles.csv"), row.names = FALSE)
print(as.data.frame(quantiles), digits = 3)

# Distribution of every metric per tumour, log scale for counts
p <- ggplot(long, aes(x = Sample, y = Value)) +
  geom_violin(fill = "#c9c8c3", colour = NA, scale = "width") +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
  scale_y_continuous(trans = "log1p") +
  labs(x = NULL, y = "Value (log1p scale)") +
  theme_bw(base_size = 9)
ggsave(file.path(OUT_DIR, "LUAD_qc_metrics.png"), p, width = 9, height = 5, dpi = 200)
