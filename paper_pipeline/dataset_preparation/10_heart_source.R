# Source object, cell-type labels and input manifest of the ENCODE heart right ventricle (settings in 09_heart_settings.R).
# QC metrics of all cells are saved with their distributions; with --metrics-only the script stops there, so the
# thresholds can be chosen from them, and a later run reuses the saved metrics.
# Labels: per-cell SingleR labels against the tissue's atlas subset (08_heart_reference_export.py), merged into label groups;
# each RNA cluster takes its majority group, or Unassigned (whole tissue only) below MIN_MAJORITY.
# Markers and each cluster's top genes check the labels and do not set them.
# Manifest rows (for build_input_object.R): one whole-tissue row and one row per cell type with >= MIN_CELLS cells.
# Outputs: <PREP_DIR>/<tissue>/<NAME>_qc_metrics.tsv, _qc_quantiles.csv, _qc_distributions.png, _singler_per_cell.tsv,
#          _cluster_labels.csv, _cluster_top_genes.csv, _marker_dotplot.png, _source.rds,
#          <PREP_DIR>/labels/<NAME>_celltype_labels.tsv, <PREP_DIR>/cells/<context>.txt, <PREP_DIR>/<tissue>_manifest.tsv
# Usage: Rscript 10_heart_source.R heart_rv [--metrics-only]
#        (R with Seurat, Signac, SingleR, EnsDb.Hsapiens.v86)

# Packages for Seurat/Signac, SingleR, the hg38 annotation, and tables and plots
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(SingleR); library(GenomeInfoDb); library(EnsDb.Hsapiens.v86); library(readr)
  library(dplyr); library(tidyr); library(ggplot2)
})

# Tissue key (e.g. heart_rv) and whether to stop after the QC metrics
args <- commandArgs(trailingOnly = TRUE)
TISSUE_KEY <- args[1]
METRICS_ONLY <- "--metrics-only" %in% args

# Folder of this script, to read the settings file beside it
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R beside it
source(file.path(dirname(sub("^--file=", "", script_arg)), "paths.R"))
source(file.path(dirname(sub("^--file=", "", script_arg)), "09_heart_settings.R"))
# Settings of this tissue: sample name and QC thresholds
SETTINGS <- TISSUE_SETTINGS[[TISSUE_KEY]]
NAME <- SETTINGS$name
QC <- SETTINGS$qc

# Fragment file, output folders, whole-tissue name, smallest cell type kept, and smallest population used for peak calling
FRAGMENTS <- file.path(SETTINGS$data_dir, "fragments_atac_barcodes.tsv.gz")
RESULTS <- RESULTS_ROOT
PREP_DIR <- file.path(RESULTS, "DATASET_PREP_2026-11-06")
TISSUE_DIR <- file.path(PREP_DIR, TISSUE_KEY)
PROCESSED_DIR <- file.path(RESULTS, "TARGETS1000_2026-10-22/scRNA_scATAC/data/processed")
TISSUE <- paste0(NAME, "_All")
MIN_CELLS <- 450
PEAK_CALL_MIN_CELLS <- 100
# Smallest share of a cluster's cells in its top group for the cluster to take that group
MIN_MAJORITY <- 0.5
# Create the output folders
for (d in c(TISSUE_KEY, "labels", "cells")) dir.create(file.path(PREP_DIR, d), recursive = TRUE, showWarnings = FALSE)

# Matrix Market export of 07_heart_matrix_export.py as a sparse matrix with feature and cell names
read_export <- function(folder) {
  counts <- Matrix::readMM(file.path(TISSUE_DIR, folder, "matrix.mtx.gz"))
  dimnames(counts) <- list(readLines(file.path(TISSUE_DIR, folder, "features.tsv.gz")),
                           readLines(file.path(TISSUE_DIR, folder, "barcodes.tsv.gz")))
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
metrics_file <- file.path(TISSUE_DIR, paste0(NAME, "_qc_metrics.tsv"))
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
          file.path(TISSUE_DIR, paste0(NAME, "_qc_quantiles.csv")))
p_qc <- ggplot(long, aes(value)) + geom_histogram(bins = 60) + facet_wrap(~ metric, scales = "free") +
  labs(x = NULL, y = "Cells") + theme_bw()
ggsave(file.path(TISSUE_DIR, paste0(NAME, "_qc_distributions.png")), p_qc, width = 12, height = 7, dpi = 150, bg = "white")
# With --metrics-only, stop after the metrics
if (METRICS_ONLY) {
  cat("QC metrics saved:", metrics_file, "\n")
  quit(save = "no", status = 0)
}
# Stop if a QC threshold is unset
if (anyNA(unlist(QC))) stop("Set the QC thresholds of ", TISSUE_KEY, " in 09_heart_settings.R before filtering")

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
ref_counts <- as(Matrix::readMM(file.path(SETTINGS$reference_dir, "matrix.mtx.gz")), "CsparseMatrix")
ref_genes <- readLines(file.path(SETTINGS$reference_dir, "features.tsv.gz"))
ref_counts <- Matrix::fac2sparse(factor(ref_genes)) %*% ref_counts
ref_labels <- read_tsv(file.path(SETTINGS$reference_dir, "labels.tsv"), show_col_types = FALSE)
ref_log <- log1p(ref_counts %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(ref_counts)))
rownames(ref_log) <- rownames(ref_counts)

# Per-cell SingleR labels on the shared genes
query <- GetAssayData(obj, assay = "RNA", layer = "data")
shared <- intersect(rownames(query), rownames(ref_log))
cat(sprintf("Reference: %d cells, %d labels; shared genes: %d\n", ncol(ref_log), length(unique(ref_labels$label)), length(shared)))
pred <- SingleR(test = query[shared, ], ref = ref_log[shared, ], labels = ref_labels$label)

# Fine labels merged into groups; labels outside the groups named by their coarse atlas label
group_of <- setNames(rep(names(SETTINGS$label_groups), lengths(SETTINGS$label_groups)), unlist(SETTINGS$label_groups))
coarse_of <- setNames(ref_labels$coarse, ref_labels$label)
cell_group <- ifelse(pred$labels %in% names(group_of), group_of[pred$labels], paste0("Other_", coarse_of[pred$labels]))
write_tsv(tibble(barcode = colnames(obj), cluster = obj$seurat_clusters, singler_label = pred$labels, group = cell_group,
                 delta_next = pred$delta.next), file.path(TISSUE_DIR, paste0(NAME, "_singler_per_cell.tsv")))

# Each cluster takes its majority group, or Unassigned below MIN_MAJORITY or when the majority is an Other_ group
cluster_labels <- tibble(cluster = obj$seurat_clusters, group = cell_group) %>% count(cluster, group) %>%
  group_by(cluster) %>% mutate(share = n / sum(n), cells = sum(n)) %>% arrange(desc(n), .by_group = TRUE) %>%
  summarise(cells = first(cells), top_group = first(group), top_share = first(share),
            composition = paste(sprintf("%s %.0f%%", group, 100 * share)[seq_len(min(3, n()))], collapse = "; "), .groups = "drop") %>%
  mutate(label = ifelse(top_share >= MIN_MAJORITY & !startsWith(top_group, "Other_"), top_group, "Unassigned"))
write_csv(cluster_labels, file.path(TISSUE_DIR, paste0(NAME, "_cluster_labels.csv")))
print(as.data.frame(cluster_labels))
obj$celltype <- cluster_labels$label[match(obj$seurat_clusters, cluster_labels$cluster)]

# Top genes of each cluster, to check the labels independently of the markers and the reference
Idents(obj) <- paste(obj$seurat_clusters, obj$celltype)
top_genes <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, max.cells.per.ident = 500, verbose = FALSE) %>%
  group_by(cluster) %>% slice_max(avg_log2FC, n = 15, with_ties = FALSE) %>% ungroup()
write_csv(top_genes, file.path(TISSUE_DIR, paste0(NAME, "_cluster_top_genes.csv")))

# Marker expression per cluster, to check the labels
p_markers <- DotPlot(obj, features = unique(unlist(SETTINGS$markers))) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(TISSUE_DIR, paste0(NAME, "_marker_dotplot.png")), p_markers, width = 14, height = 7, dpi = 150, bg = "white")

# Save the source object and the per-cell labels
source_rds <- file.path(TISSUE_DIR, paste0(NAME, "_source.rds"))
saveRDS(obj, source_rds)
labels <- tibble(barcode = colnames(obj), celltype = obj$celltype)
labels_file <- file.path(PREP_DIR, "labels", paste0(NAME, "_celltype_labels.tsv"))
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
  context <- paste0(NAME, "_", ct)
  cells_file <- file.path(PREP_DIR, "cells", paste0(context, ".txt"))
  writeLines(labels$barcode[labels$celltype == ct], cells_file)
  rows[[length(rows) + 1]] <- tibble(dataset = context, genome = "hg38", n_cells = as.character(sizes[[ct]]),
                                     source_rds = source_rds, cells_file = cells_file, labels_file = labels_file,
                                     raw_mtx = "", raw_features = "", raw_barcodes = "", gene_filter_celltypes = "",
                                     peak_call_min_cells = "", peaks_file = tissue_peaks)
}
# Save and print the manifest
manifest <- bind_rows(rows)
write_tsv(manifest, file.path(PREP_DIR, paste0(TISSUE_KEY, "_manifest.tsv")))
print(as.data.frame(manifest %>% select(dataset, n_cells, gene_filter_celltypes)))
