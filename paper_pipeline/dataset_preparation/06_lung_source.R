# Source object, cell-type labels and input manifest of the ENCODE adult lung sample (donor ENCDO528BHB).
# QC metrics of all cells are saved with their distributions; with --metrics-only the script stops there, so the
# thresholds in QC can be chosen from them, and a later run reuses the saved metrics.
# Labels: per-cell SingleR labels against the Human Lung Cell Atlas subset (05_lung_reference_export.py), merged into
# LABEL_GROUPS; each RNA cluster takes its majority group, or Unassigned (whole tissue only) below MIN_MAJORITY.
# MARKERS and each cluster's top genes check the labels and do not set them.
# Manifest rows (for build_input_object.R): one whole-tissue row and one row per cell type with >= MIN_CELLS cells.
# Outputs: <PREP_DIR>/lung/HUMAN_LUNG_qc_metrics.tsv, _qc_quantiles.csv, _qc_distributions.png, _singler_per_cell.tsv,
#          _cluster_labels.csv, _cluster_top_genes.csv, _marker_dotplot.png, _source.rds,
#          <PREP_DIR>/labels/HUMAN_LUNG_celltype_labels.tsv, <PREP_DIR>/cells/<context>.txt, <PREP_DIR>/lung_manifest.tsv
# Usage: Rscript 06_lung_source.R [--metrics-only]   (R with Seurat, Signac, SingleR, EnsDb.Hsapiens.v86)

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

# Packages for Seurat/Signac, SingleR, the hg38 annotation, and tables and plots
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(SingleR); library(GenomeInfoDb); library(EnsDb.Hsapiens.v86); library(readr)
  library(dplyr); library(tidyr); library(ggplot2)
})

# TRUE when the script should stop after the QC metrics
METRICS_ONLY <- "--metrics-only" %in% commandArgs(trailingOnly = TRUE)

# Fragment file, output folders, whole-tissue name, smallest cell type kept, and smallest population used for peak calling
FRAGMENTS <- file.path(DATA_ROOT, "HUMAN_LUNG_ENCODE/fragments_atac_barcodes.tsv.gz")
RESULTS <- RESULTS_ROOT
PREP_DIR <- file.path(RESULTS, "DATASET_PREP_2026-11-06")
PROCESSED_DIR <- file.path(RESULTS, "TARGETS1000_2026-10-22/scRNA_scATAC/data/processed")
TISSUE <- "HUMAN_LUNG_All"
MIN_CELLS <- 450
PEAK_CALL_MIN_CELLS <- 100
# Lung QC thresholds, chosen from the saved QC distributions
# nCount_ATAC here counts Tn5 insertions in 5 kb tiles, about 2 per fragment
QC <- list(min_features_rna = 500, max_features_rna = 9000, max_percent_mt = 5, min_count_rna = 1000, max_count_rna = 40000,
           min_count_atac = 2000, max_count_atac = 200000, max_nucleosome = 1.5, min_tss = 2)
REFERENCE_DIR <- file.path(DATA_ROOT, "REFERENCES/HLCA/subset_500_per_label")
# Smallest share of a cluster's cells in its top group for the cluster to take that group
MIN_MAJORITY <- 0.5
# Atlas finest labels merged into the populations used as cell types; every other label is Other_<ann_level_1>
LABEL_GROUPS <- list(
  AT2 = c("AT0", "AT2", "AT2 proliferating"),
  AT1 = "AT1",
  Fibroblasts = c("Adventitial fibroblasts", "Alveolar fibroblasts", "Peribronchial fibroblasts", "Subpleural fibroblasts", "Myofibroblasts"),
  Pericytes_smooth_muscle = c("Pericytes", "Smooth muscle", "Smooth muscle FAM83D+", "SM activated stress response"),
  Endothelial = c("EC general capillary", "EC aerocyte capillary", "EC arterial", "EC venous systemic", "EC venous pulmonary"),
  Lymphatic_endothelial = c("Lymphatic EC mature", "Lymphatic EC differentiating", "Lymphatic EC proliferating"),
  Macrophages = c("Alveolar macrophages", "Alveolar Mph CCL3+", "Alveolar Mph MT-positive", "Alveolar Mph proliferating",
                  "Interstitial Mph perivascular", "Monocyte-derived Mph"),
  Monocytes = c("Classical monocytes", "Non-classical monocytes"),
  T_cells = c("CD4 T cells", "CD8 T cells", "T cells proliferating"),
  NK_cells = "NK cells",
  B_cells = c("B cells", "Plasma cells"),
  Secretory = c("Club (non-nasal)", "Goblet (bronchial)", "Goblet (subsegmental)", "pre-TB secretory"),
  Basal = c("Basal resting", "Suprabasal", "Hillock-like"),
  Multiciliated = c("Multiciliated (non-nasal)", "Deuterosomal")
)
# Canonical markers of the lung populations, for the dot plot
MARKERS <- list(
  AT2 = c("SFTPB", "SFTPC", "ABCA3", "LAMP3"),
  AT1 = c("AGER", "RTKN2", "CLIC5", "EMP2"),
  Secretory = c("SCGB1A1", "SCGB3A1", "MUC5B"),
  Basal = c("KRT5", "KRT15", "TP63"),
  Multiciliated = c("FOXJ1", "CAPS", "PIFO"),
  Fibroblasts = c("COL1A2", "COL3A1", "FBLN1", "DCN"),
  Pericytes_smooth_muscle = c("ACTA2", "PDGFRB", "CARMN"),
  Mesothelium = "MSLN",
  Endothelial = c("PECAM1", "VWF", "FLT1"),
  Lymphatic_endothelial = c("CCL21", "MMRN1"),
  Macrophages = c("MRC1", "MARCO", "CD163"),
  Monocytes = c("VCAN", "FCN1"),
  T_cells = c("CD3E", "BCL11B", "IL7R"),
  NK_cells = c("NKG7", "GNLY"),
  B_cells = c("MS4A1", "BANK1"),
  Mast_cells = c("TPSAB1", "KIT")
)
# Create the output folders
for (d in c("lung", "labels", "cells")) dir.create(file.path(PREP_DIR, d), recursive = TRUE, showWarnings = FALSE)

# Matrix Market export of 04_lung_matrix_export.py as a sparse matrix with feature and cell names
read_export <- function(folder) {
  counts <- Matrix::readMM(file.path(PREP_DIR, "lung", folder, "matrix.mtx.gz"))
  dimnames(counts) <- list(readLines(file.path(PREP_DIR, "lung", folder, "features.tsv.gz")),
                           readLines(file.path(PREP_DIR, "lung", folder, "barcodes.tsv.gz")))
  as(counts, "CsparseMatrix")
}
# RNA counts and ATAC tile counts of the same cells
rna_counts <- read_export("rna")
tile_counts <- read_export("atac_tiles")[, colnames(rna_counts)]

# Multiome object with the fragments and Ensembl v86 gene annotation in UCSC chromosome style
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotation) <- paste0("chr", seqlevels(annotation))
genome(annotation) <- "hg38"
obj <- CreateSeuratObject(counts = rna_counts, assay = "RNA")
# Chromosome sizes from the local BSgenome package (compute nodes cannot download them from UCSC)
genome_info <- seqinfo(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38)
obj[["ATAC"]] <- CreateChromatinAssay(counts = tile_counts, sep = c(":", "-"), genome = genome_info, annotation = annotation,
                                      fragments = CreateFragmentObject(FRAGMENTS, cells = colnames(rna_counts)))

# QC metrics of every cell, computed once and reused
metrics_file <- file.path(PREP_DIR, "lung", "HUMAN_LUNG_qc_metrics.tsv")
# Reuse the saved metrics, else compute and save them
if (file.exists(metrics_file)) {
  qc_metrics <- read_tsv(metrics_file, show_col_types = FALSE)
  obj$percent.mt <- qc_metrics$percent.mt[match(colnames(obj), qc_metrics$barcode)]
  obj$nucleosome_signal <- qc_metrics$nucleosome_signal[match(colnames(obj), qc_metrics$barcode)]
  obj$TSS.enrichment <- qc_metrics$TSS.enrichment[match(colnames(obj), qc_metrics$barcode)]
} else {
  DefaultAssay(obj) <- "RNA"
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^MT-")
  DefaultAssay(obj) <- "ATAC"
  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj, fast = TRUE)
  qc_metrics <- tibble(barcode = colnames(obj), nCount_RNA = obj$nCount_RNA, nFeature_RNA = obj$nFeature_RNA,
                       percent.mt = obj$percent.mt, nCount_ATAC = obj$nCount_ATAC,
                       nucleosome_signal = obj$nucleosome_signal, TSS.enrichment = obj$TSS.enrichment)
  write_tsv(qc_metrics, metrics_file)
}
# Quantiles and distributions of each metric
long <- qc_metrics %>% pivot_longer(c(nCount_RNA, nFeature_RNA, percent.mt, nCount_ATAC, nucleosome_signal, TSS.enrichment),
                                    names_to = "metric", values_to = "value")
write_csv(long %>% group_by(metric) %>% summarise(as_tibble(as.list(quantile(value, c(0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1),
                                                                                 na.rm = TRUE))), .groups = "drop"),
          file.path(PREP_DIR, "lung", "HUMAN_LUNG_qc_quantiles.csv"))
p_qc <- ggplot(long, aes(value)) + geom_histogram(bins = 60) + facet_wrap(~ metric, scales = "free") +
  labs(x = NULL, y = "Cells") + theme_bw()
ggsave(file.path(PREP_DIR, "lung", "HUMAN_LUNG_qc_distributions.png"), p_qc, width = 12, height = 7, dpi = 150, bg = "white")
# With --metrics-only, stop after the metrics
if (METRICS_ONLY) {
  cat("QC metrics saved:", metrics_file, "\n")
  quit(save = "no", status = 0)
}
# Stop if a QC threshold is unset
if (anyNA(unlist(QC))) stop("Set the lung QC thresholds in QC before filtering")

# Keep the cells that pass every QC threshold
pass <- with(obj@meta.data,
             nFeature_RNA >= QC$min_features_rna & nFeature_RNA <= QC$max_features_rna & percent.mt <= QC$max_percent_mt &
             nCount_RNA >= QC$min_count_rna & nCount_RNA <= QC$max_count_rna & nCount_ATAC >= QC$min_count_atac &
             nCount_ATAC <= QC$max_count_atac & nucleosome_signal <= QC$max_nucleosome & TSS.enrichment >= QC$min_tss)
cat(sprintf("QC: %d of %d cells pass\n", sum(pass), ncol(obj)))
obj <- subset(obj, cells = colnames(obj)[pass])

# RNA clusters of the QC cells
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, random.seed = 123, verbose = FALSE)

# Atlas subset, log-normalised to 10,000 counts per cell; repeated gene symbols summed under one name
ref_counts <- Matrix::readMM(file.path(REFERENCE_DIR, "matrix.mtx.gz"))
ref_counts <- as(ref_counts, "CsparseMatrix")
ref_genes <- readLines(file.path(REFERENCE_DIR, "features.tsv.gz"))
ref_counts <- Matrix::fac2sparse(factor(ref_genes)) %*% ref_counts
ref_labels <- read_tsv(file.path(REFERENCE_DIR, "labels.tsv"), show_col_types = FALSE)
ref_log <- log1p(ref_counts %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(ref_counts)))
rownames(ref_log) <- rownames(ref_counts)

# Per-cell SingleR labels on the shared genes
query <- GetAssayData(obj, assay = "RNA", layer = "data")
shared <- intersect(rownames(query), rownames(ref_log))
cat(sprintf("Reference: %d cells, %d labels; shared genes: %d\n", ncol(ref_log), length(unique(ref_labels$ann_finest_level)), length(shared)))
pred <- SingleR(test = query[shared, ], ref = ref_log[shared, ], labels = ref_labels$ann_finest_level)

# Fine labels merged into groups; labels outside LABEL_GROUPS named by their atlas compartment
group_of <- setNames(rep(names(LABEL_GROUPS), lengths(LABEL_GROUPS)), unlist(LABEL_GROUPS))
level_1 <- setNames(ref_labels$ann_level_1, ref_labels$ann_finest_level)
cell_group <- ifelse(pred$labels %in% names(group_of), group_of[pred$labels], paste0("Other_", level_1[pred$labels]))
write_tsv(tibble(barcode = colnames(obj), cluster = obj$seurat_clusters, singler_label = pred$labels, group = cell_group,
                 delta_next = pred$delta.next), file.path(PREP_DIR, "lung", "HUMAN_LUNG_singler_per_cell.tsv"))

# Each cluster takes its majority group, or Unassigned below MIN_MAJORITY or when the majority is an Other_ group
cluster_labels <- tibble(cluster = obj$seurat_clusters, group = cell_group) %>% count(cluster, group) %>%
  group_by(cluster) %>% mutate(share = n / sum(n), cells = sum(n)) %>% arrange(desc(n), .by_group = TRUE) %>%
  summarise(cells = first(cells), top_group = first(group), top_share = first(share),
            composition = paste(sprintf("%s %.0f%%", group, 100 * share)[seq_len(min(3, n()))], collapse = "; "), .groups = "drop") %>%
  mutate(label = ifelse(top_share >= MIN_MAJORITY & !startsWith(top_group, "Other_"), top_group, "Unassigned"))
write_csv(cluster_labels, file.path(PREP_DIR, "lung", "HUMAN_LUNG_cluster_labels.csv"))
print(as.data.frame(cluster_labels))
obj$celltype <- cluster_labels$label[match(obj$seurat_clusters, cluster_labels$cluster)]

# Top genes of each cluster, to check the labels independently of the markers and the reference
Idents(obj) <- paste(obj$seurat_clusters, obj$celltype)
top_genes <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, max.cells.per.ident = 500, verbose = FALSE) %>%
  group_by(cluster) %>% slice_max(avg_log2FC, n = 15, with_ties = FALSE) %>% ungroup()
write_csv(top_genes, file.path(PREP_DIR, "lung", "HUMAN_LUNG_cluster_top_genes.csv"))

# Marker expression per cluster, to check the labels
p_markers <- DotPlot(obj, features = unique(unlist(MARKERS))) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(PREP_DIR, "lung", "HUMAN_LUNG_marker_dotplot.png"), p_markers, width = 14, height = 7, dpi = 150, bg = "white")

# Save the source object and the per-cell labels
source_rds <- file.path(PREP_DIR, "lung", "HUMAN_LUNG_source.rds")
saveRDS(obj, source_rds)
labels <- tibble(barcode = colnames(obj), celltype = obj$celltype)
labels_file <- file.path(PREP_DIR, "labels", "HUMAN_LUNG_celltype_labels.tsv")
write_tsv(labels, labels_file)

# Manifest: whole tissue (peaks called on all fragments and per population) and cell types with >= MIN_CELLS cells
sizes <- sort(table(labels$celltype[labels$celltype != "Unassigned"]), decreasing = TRUE)
types <- names(sizes)[sizes >= MIN_CELLS]
cat("Cell types with >=", MIN_CELLS, "cells after QC:", paste(sprintf("%s (%d)", types, sizes[types]), collapse = ", "), "\n")
tissue_peaks <- file.path(PROCESSED_DIR, "seurat_obj", TISSUE, "macs2", paste0(TISSUE, "_peaks.rds"))
# Whole-tissue row: all QC cells, with the cell types used for the gene filter
rows <- list(tibble(dataset = TISSUE, genome = "hg38", n_cells = as.character(nrow(labels)), source_rds = source_rds,
                    cells_file = "", labels_file = labels_file, raw_mtx = "", raw_features = "", raw_barcodes = "",
                    gene_filter_celltypes = paste(types, collapse = ","),
                    peak_call_min_cells = as.character(PEAK_CALL_MIN_CELLS), peaks_file = ""))
# One row per cell type, with its barcode file and the whole-tissue peaks
for (ct in types) {
  context <- paste0("HUMAN_LUNG_", ct)
  cells_file <- file.path(PREP_DIR, "cells", paste0(context, ".txt"))
  writeLines(labels$barcode[labels$celltype == ct], cells_file)
  rows[[length(rows) + 1]] <- tibble(dataset = context, genome = "hg38", n_cells = as.character(sizes[[ct]]),
                                     source_rds = source_rds, cells_file = cells_file, labels_file = labels_file,
                                     raw_mtx = "", raw_features = "", raw_barcodes = "", gene_filter_celltypes = "",
                                     peak_call_min_cells = "", peaks_file = tissue_peaks)
}
# Save and print the manifest
manifest <- bind_rows(rows)
write_tsv(manifest, file.path(PREP_DIR, "lung_manifest.tsv"))
print(as.data.frame(manifest %>% select(dataset, n_cells, gene_filter_celltypes)))
