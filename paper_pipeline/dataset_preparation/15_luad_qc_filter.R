# Lung adenocarcinoma (GSE304587): applies QC thresholds to the per-cell metrics from 14_luad_qc_metrics.R, writes the
# QC-passing barcodes of each tumour, and writes the manifest used by build_input_object.R (peaks re-called with
# MACS2 on the library's fragments, counts in those peaks, genes detected in >= 10% of cells).
# Thresholds (chosen from LUAD_qc_metric_quantiles.csv): genes 500-8000, RNA counts 500-50000, mitochondrial < 15%,
# ATAC counts in peaks 500-30000, nucleosome signal < 1.5, TSS enrichment >= 2.
# Usage: Rscript 15_luad_qc_filter.R

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages(library(dplyr))

# Output folders and the QC thresholds
PREP_DIR <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-19")
LUAD_DIR <- file.path(PREP_DIR, "luad")
QC <- list(min_genes = 500, max_genes = 8000, min_rna = 500, max_rna = 50000, max_mt = 15,
           min_atac = 500, max_atac = 30000, max_nucleosome = 1.5, min_tss = 2)

# Cells passing every threshold
metrics <- read.csv(file.path(LUAD_DIR, "LUAD_qc_metrics_per_cell.csv"))
metrics$Pass <- with(metrics,
  nFeature_RNA >= QC$min_genes & nFeature_RNA <= QC$max_genes & nCount_RNA >= QC$min_rna & nCount_RNA <= QC$max_rna &
  percent.mt < QC$max_mt & nCount_ATAC >= QC$min_atac & nCount_ATAC <= QC$max_atac &
  nucleosome_signal < QC$max_nucleosome & TSS.enrichment >= QC$min_tss)
# Cells with a missing metric fail
metrics$Pass[is.na(metrics$Pass)] <- FALSE

# QC-passing barcodes per tumour, one per line
for (s in unique(metrics$Sample)) {
  writeLines(metrics$Cell[metrics$Sample == s & metrics$Pass], file.path(LUAD_DIR, sprintf("LUAD_%s_qc_cells.txt", s)))
}
# Cells and QC-passing cells per tumour
summary <- metrics %>% group_by(Sample) %>% summarise(Cells = n(), Passing_QC = sum(Pass), .groups = "drop")
write.csv(summary, file.path(LUAD_DIR, "LUAD_qc_summary.csv"), row.names = FALSE)
print(as.data.frame(summary))

# Manifest for build_input_object.R: source object with RNA counts, ATAC fragments and annotation; QC cells
manifest <- tibble(dataset = paste0("LUAD_", summary$Sample), sibling_config = "Squamous_Carcinoma_CA5", genome = "hg38",
                   n_cells = summary$Passing_QC,
                   source_rds = file.path(LUAD_DIR, sprintf("LUAD_%s_unfiltered.rds", summary$Sample)),
                   cells_file = file.path(LUAD_DIR, sprintf("LUAD_%s_qc_cells.txt", summary$Sample)),
                   labels_file = "", raw_mtx = "", raw_features = "", raw_barcodes = "")
write.table(manifest, file.path(PREP_DIR, "luad_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote", file.path(PREP_DIR, "luad_manifest.tsv"), "\n")
