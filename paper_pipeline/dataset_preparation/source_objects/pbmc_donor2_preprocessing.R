# PBMC donor 2 source object (cross-sample analysis): QC of the 10x PBMC granulocyte-sorted 10k multiome sample,
# clustering, SingleR labels (HumanPrimaryCellAtlas hpca.main), and the T-cell subset with peaks called by MACS2.
# Outputs (SCMP_SOURCE_ROOT/Human_PBMC_Dataset/...): PBMC_10K_D2_Tcells_fullPBMC_with_cell_annotations_multiome_processed.rds,
#   QC plots and tables, cell-type barcodes, and the T-cell object, also written to the pipeline input folder of SCMP_RUNS_ROOT
# Usage: Rscript pbmc_donor2_preprocessing.R   (needs SCMP_PBMC_RAW_DIR, SCMP_SOURCE_ROOT, SCMP_RUNS_ROOT; MACS2 from SCMP_MACS2)

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R one folder up
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "paths.R"))

# Packages for Seurat/Signac, plotting, the hg38 genome and annotation, and SingleR
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(Matrix)
  library(GenomeInfoDb)
  library(GenomicRanges)
  library(EnsDb.Hsapiens.v86)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(SingleR)
  library(celldex)
  library(SingleCellExperiment)
})

# Sample and project names
str.sample_name = "PBMC_10K_D2_Tcells"
str.project_name = "PBMC_10K_D2"

# D2 input dataset from 10x:
# PBMC from a Healthy Donor - Granulocytes Removed Through Cell Sorting (10k)
str.h5_file = file.path(PBMC_RAW_DIR, "pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5")
str.fragments_path = file.path(PBMC_RAW_DIR, "pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz")

# Output folders and the T-cell object path in the pipeline input folder
str.output_root = file.path(SOURCE_ROOT, "Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed")
str.seurat_dir = file.path(str.output_root, "seurat_obj", "Human_PBMC_Dataset")
str.plot_dir = file.path(str.output_root, "preprocessing_plots")
str.barcode_dir = file.path(str.output_root, "celltype_specific_barcodes")
str.peak_dir = file.path(str.output_root, "peaks_cells_output")

str.pipeline_out = file.path(
  file.path(RUNS_ROOT, "scRNA_scATAC/data/processed/seurat_obj"),
  str.sample_name,
  paste0(str.sample_name, "_seurat_multiome_processed.rds")
)

# Create the output folders
dir.create(str.seurat_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(str.plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(str.barcode_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(str.peak_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(str.pipeline_out), recursive = TRUE, showWarnings = FALSE)

# QC thresholds on RNA and ATAC counts, nucleosome signal and TSS enrichment
int.min_ncount_rna = 1000
int.max_ncount_rna = 25000
int.min_ncount_atac = 1800
int.max_ncount_atac = 100000
dbl.max_nucleosome_signal = 2
dbl.min_tss_enrichment = 1

# Optional filters on the number of detected features (NA = not applied)
int.min_nfeature_rna = 500
int.max_nfeature_rna = 6000
int.min_nfeature_atac = NA
int.max_nfeature_atac = NA
dbl.max_percent_mt = 15

# HVGs, PCs used for clustering, cluster resolution, minimum fraction of cells expressing a kept gene, T-cell label and MACS2 path
int.n_hvg = 3000
int.pca_dims = 10
dbl.cluster_resolution = 0.5
dbl.gene_fraction_cutoff = 0.10
str.tcell_label = "T_cells"
str.macs2_path = Sys.getenv("SCMP_MACS2", "macs2")

# Save a plot as PDF
save_plot_pdf = function(gg, str.file, dbl.width = 12, dbl.height = 8) {
  ggplot2::ggsave(filename = str.file, plot = gg, width = dbl.width, height = dbl.height, units = "in")
}

# Faceted violins and box plots of the QC metrics present in the object
save_qc_violin_plot = function(obj, str.file, str.title) {
  vec.features = c(
    "nCount_RNA", "nFeature_RNA", "percent.mt",
    "nCount_ATAC", "nFeature_ATAC", "TSS.enrichment", "nucleosome_signal"
  )
  vec.features = vec.features[vec.features %in% colnames(obj@meta.data)]
  df = FetchData(obj, vars = vec.features)
  df$cell = rownames(df)
  df.long = tidyr::pivot_longer(df, cols = -cell, names_to = "metric", values_to = "value")

  gg = ggplot(df.long, aes(x = metric, y = value)) +
    geom_violin(trim = TRUE, scale = "width", fill = "lightsteelblue") +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", alpha = 0.9) +
    facet_wrap(~ metric, scales = "free_y", ncol = 4) +
    labs(title = str.title, x = NULL, y = NULL) +
    theme_bw() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      strip.text = element_text(face = "bold")
    )

  save_plot_pdf(gg, str.file, dbl.width = 14, dbl.height = 8)
}

# Scatter plots of depth vs features, TSS enrichment and nucleosome signal
save_qc_scatter_plot = function(obj, str.file, str.title) {
  df = obj@meta.data
  list.gg = list()

  if (all(c("nCount_RNA", "nFeature_RNA") %in% colnames(df))) {
    list.gg[[length(list.gg) + 1]] =
      ggplot(df, aes(x = nCount_RNA, y = nFeature_RNA)) +
      geom_point(size = 0.25, alpha = 0.35) +
      theme_bw() +
      labs(title = "RNA depth vs features", x = "nCount_RNA", y = "nFeature_RNA")
  }

  if (all(c("nCount_ATAC", "TSS.enrichment") %in% colnames(df))) {
    list.gg[[length(list.gg) + 1]] =
      ggplot(df, aes(x = nCount_ATAC, y = TSS.enrichment)) +
      geom_point(size = 0.25, alpha = 0.35) +
      theme_bw() +
      labs(title = "ATAC depth vs TSS", x = "nCount_ATAC", y = "TSS.enrichment")
  }

  if (all(c("nCount_ATAC", "nucleosome_signal") %in% colnames(df))) {
    list.gg[[length(list.gg) + 1]] =
      ggplot(df, aes(x = nCount_ATAC, y = nucleosome_signal)) +
      geom_point(size = 0.25, alpha = 0.35) +
      theme_bw() +
      labs(title = "ATAC depth vs nucleosome signal", x = "nCount_ATAC", y = "nucleosome_signal")
  }

  if (length(list.gg) == 0) {
    return(invisible(NULL))
  }

  gg = wrap_plots(list.gg, ncol = min(3, length(list.gg))) +
    plot_annotation(title = str.title)

  save_plot_pdf(gg, str.file, dbl.width = 14, dbl.height = 4 + 1.5 * ceiling(length(list.gg) / 3))
}

# UMAP colored by one metadata column, cells with a value only
save_annotation_dimplot = function(obj, str.group.by, str.file, str.title, label = TRUE, repel = TRUE, dbl.width = 8, dbl.height = 6) {
  if (!(str.group.by %in% colnames(obj@meta.data))) {
    stop(paste("Metadata column not found:", str.group.by))
  }

  vec.cells = colnames(obj)[!is.na(obj@meta.data[[str.group.by]])]
  obj.sub = subset(obj, cells = vec.cells)

  gg = DimPlot(obj.sub, reduction = "umap", group.by = str.group.by, label = label, repel = repel) +
    ggtitle(str.title)

  save_plot_pdf(gg, str.file, dbl.width = dbl.width, dbl.height = dbl.height)
}

# Cells kept and removed, and the QC thresholds, as a CSV
write_qc_summary = function(obj.before, obj.after, str.file) {
  df = data.frame(
    metric = c(
      "cells_before_qc",
      "cells_after_qc",
      "cells_removed",
      "fraction_retained",
      "min_ncount_rna",
      "max_ncount_rna",
      "min_ncount_atac",
      "max_ncount_atac",
      "max_nucleosome_signal",
      "min_tss_enrichment",
      "min_nfeature_rna",
      "max_nfeature_rna",
      "min_nfeature_atac",
      "max_nfeature_atac",
      "max_percent_mt"
    ),
    value = c(
      ncol(obj.before),
      ncol(obj.after),
      ncol(obj.before) - ncol(obj.after),
      ncol(obj.after) / ncol(obj.before),
      int.min_ncount_rna,
      int.max_ncount_rna,
      int.min_ncount_atac,
      int.max_ncount_atac,
      dbl.max_nucleosome_signal,
      dbl.min_tss_enrichment,
      int.min_nfeature_rna,
      int.max_nfeature_rna,
      int.min_nfeature_atac,
      int.max_nfeature_atac,
      dbl.max_percent_mt
    ),
    stringsAsFactors = FALSE
  )
  write.csv(df, str.file, row.names = FALSE)
}

# Keep cells that pass the count, nucleosome and TSS thresholds and the feature and mitochondrial filters that are set
subset_with_optional_filters = function(obj) {
  vec.keep = rep(TRUE, ncol(obj))
  md = obj@meta.data

  vec.keep = vec.keep & md$nCount_RNA >= int.min_ncount_rna & md$nCount_RNA <= int.max_ncount_rna
  vec.keep = vec.keep & md$nCount_ATAC >= int.min_ncount_atac & md$nCount_ATAC <= int.max_ncount_atac
  vec.keep = vec.keep & md$nucleosome_signal < dbl.max_nucleosome_signal
  vec.keep = vec.keep & md$TSS.enrichment > dbl.min_tss_enrichment

  if (!is.na(int.min_nfeature_rna)) {
    vec.keep = vec.keep & md$nFeature_RNA >= int.min_nfeature_rna
  }
  if (!is.na(int.max_nfeature_rna)) {
    vec.keep = vec.keep & md$nFeature_RNA <= int.max_nfeature_rna
  }
  if (!is.na(int.min_nfeature_atac) && "nFeature_ATAC" %in% colnames(md)) {
    vec.keep = vec.keep & md$nFeature_ATAC >= int.min_nfeature_atac
  }
  if (!is.na(int.max_nfeature_atac) && "nFeature_ATAC" %in% colnames(md)) {
    vec.keep = vec.keep & md$nFeature_ATAC <= int.max_nfeature_atac
  }
  if (!is.na(dbl.max_percent_mt)) {
    vec.keep = vec.keep & md$percent.mt <= dbl.max_percent_mt
  }

  subset(obj, cells = colnames(obj)[vec.keep])
}

cat("Loading 10x multiome counts from H5\n")
# Read the 10x H5 file; stop unless it has both modalities
counts_all = Read10X_h5(str.h5_file)

if (!all(c("Gene Expression", "Peaks") %in% names(counts_all))) {
  stop("Expected both 'Gene Expression' and 'Peaks' modalities in the H5 file.")
}

# RNA and ATAC count matrices
rna_counts = counts_all[["Gene Expression"]]
atac_counts = counts_all[["Peaks"]]

cat("Creating full RNA Seurat object\n")
# Seurat object with the RNA counts
obj.full = CreateSeuratObject(
  counts = rna_counts,
  assay = "RNA",
  project = str.project_name
)

cat("Preparing gene annotations\n")
# hg38 gene annotation from Ensembl v86 with UCSC chromosome names, standard chromosomes only
annotations = GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) = "UCSC"
annotations = keepStandardChromosomes(annotations, pruning.mode = "coarse")
genome(annotations) = "hg38"

cat("Attaching ATAC assay\n")
# ATAC assay from the peak counts and the fragment file
frags = CreateFragmentObject(
  path = str.fragments_path,
  cells = colnames(obj.full),
  validate.fragments = TRUE
)

obj.full[["ATAC"]] = CreateChromatinAssay(
  counts = atac_counts,
  fragments = frags,
  genome = "hg38",
  sep = c(":", "-"),
  annotation = annotations
)

# Nucleosome signal and TSS enrichment per cell
DefaultAssay(obj.full) = "ATAC"
cat("Computing ATAC QC metrics\n")
obj.full = NucleosomeSignal(obj.full)
obj.full = TSSEnrichment(obj.full)

# Percentage of mitochondrial reads
DefaultAssay(obj.full) = "RNA"
obj.full[["percent.mt"]] = PercentageFeatureSet(obj.full, pattern = "^MT-")

# QC plots before filtering
str.qc_before_violin = file.path(str.plot_dir, paste0(str.sample_name, "_QC_before_violin.pdf"))
str.qc_before_scatter = file.path(str.plot_dir, paste0(str.sample_name, "_QC_before_scatter.pdf"))
save_qc_violin_plot(obj.full, str.qc_before_violin, paste0(str.sample_name, ": QC before filtering"))
save_qc_scatter_plot(obj.full, str.qc_before_scatter, paste0(str.sample_name, ": QC before filtering"))

cat("Filtering low-quality cells\n")
# Filter the cells, then plot the QC after filtering
obj.filtered = subset_with_optional_filters(obj.full)

str.qc_after_violin = file.path(str.plot_dir, paste0(str.sample_name, "_QC_after_violin.pdf"))
str.qc_after_scatter = file.path(str.plot_dir, paste0(str.sample_name, "_QC_after_scatter.pdf"))
save_qc_violin_plot(obj.filtered, str.qc_after_violin, paste0(str.sample_name, ": QC after filtering"))
save_qc_scatter_plot(obj.filtered, str.qc_after_scatter, paste0(str.sample_name, ": QC after filtering"))

# Save the QC summary and the per-cell metadata before and after QC
str.qc_summary = file.path(str.seurat_dir, paste0(str.sample_name, "_qc_summary.csv"))
write_qc_summary(obj.full, obj.filtered, str.qc_summary)

write.csv(
  obj.full@meta.data,
  file.path(str.seurat_dir, paste0(str.sample_name, "_metadata_before_qc.csv")),
  row.names = TRUE
)
write.csv(
  obj.filtered@meta.data,
  file.path(str.seurat_dir, paste0(str.sample_name, "_metadata_after_qc.csv")),
  row.names = TRUE
)

cat("Running RNA normalization and clustering\n")
# Log-normalize, find the variable genes, scale all genes, run PCA, then cluster and run UMAP (cosine) on the first int.pca_dims PCs
DefaultAssay(obj.filtered) = "RNA"
obj.filtered = NormalizeData(obj.filtered)
obj.filtered = FindVariableFeatures(obj.filtered, selection.method = "vst", nfeatures = int.n_hvg)
obj.filtered = ScaleData(obj.filtered, features = rownames(obj.filtered))
obj.filtered = RunPCA(obj.filtered, features = VariableFeatures(obj.filtered))
obj.filtered = FindNeighbors(obj.filtered, dims = 1:int.pca_dims)
obj.filtered = FindClusters(obj.filtered, resolution = dbl.cluster_resolution)
obj.filtered = RunUMAP(
  obj.filtered,
  dims = 1:int.pca_dims,
  umap.method = "uwot",
  metric = "cosine",
  verbose = FALSE
)

# Elbow plot of the PCs and UMAP colored by cluster
gg = ElbowPlot(obj.filtered, ndims = 30) + ggtitle(paste0(str.sample_name, ": PCA elbow plot"))
save_plot_pdf(gg, file.path(str.plot_dir, paste0(str.sample_name, "_PCA_elbow.pdf")), dbl.width = 8, dbl.height = 5)

gg = DimPlot(obj.filtered, reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle(paste0(str.sample_name, ": UMAP by cluster"))
save_plot_pdf(gg, file.path(str.plot_dir, paste0(str.sample_name, "_UMAP_clusters.pdf")), dbl.width = 8, dbl.height = 6)

# Cells per cluster
write.csv(
  data.frame(cluster = names(table(obj.filtered$seurat_clusters)), count = as.integer(table(obj.filtered$seurat_clusters))),
  file.path(str.seurat_dir, paste0(str.sample_name, "_cluster_counts.csv")),
  row.names = FALSE
)

cat("Running SingleR annotation\n")
# SingleR main and fine labels from the HPCA, DICE and Monaco references
sce = as.SingleCellExperiment(obj.filtered)
hpca.ref = celldex::HumanPrimaryCellAtlasData()
dice.ref = celldex::DatabaseImmuneCellExpressionData()
monaco.ref = celldex::MonacoImmuneData()

hpca.main = SingleR(test = sce, assay.type.test = 1, ref = hpca.ref, labels = hpca.ref$label.main)
hpca.fine = SingleR(test = sce, assay.type.test = 1, ref = hpca.ref, labels = hpca.ref$label.fine)
dice.main = SingleR(test = sce, assay.type.test = 1, ref = dice.ref, labels = dice.ref$label.main)
dice.fine = SingleR(test = sce, assay.type.test = 1, ref = dice.ref, labels = dice.ref$label.fine)
monaco.main = SingleR(test = sce, assay.type.test = 1, ref = monaco.ref, labels = monaco.ref$label.main)
monaco.fine = SingleR(test = sce, assay.type.test = 1, ref = monaco.ref, labels = monaco.ref$label.fine)

# Store the pruned labels
obj.filtered$hpca.main = hpca.main$pruned.labels
obj.filtered$hpca.fine = hpca.fine$pruned.labels
obj.filtered$dice.main = dice.main$pruned.labels
obj.filtered$dice.fine = dice.fine$pruned.labels
obj.filtered$monaco.main = monaco.main$pruned.labels
obj.filtered$monaco.fine = monaco.fine$pruned.labels

# Cells per main label of each reference
write.csv(
  data.frame(label = names(table(obj.filtered$hpca.main)), count = as.integer(table(obj.filtered$hpca.main))),
  file.path(str.seurat_dir, paste0(str.sample_name, "_hpca_main_counts.csv")),
  row.names = FALSE
)
write.csv(
  data.frame(label = names(table(obj.filtered$dice.main)), count = as.integer(table(obj.filtered$dice.main))),
  file.path(str.seurat_dir, paste0(str.sample_name, "_dice_main_counts.csv")),
  row.names = FALSE
)
write.csv(
  data.frame(label = names(table(obj.filtered$monaco.main)), count = as.integer(table(obj.filtered$monaco.main))),
  file.path(str.seurat_dir, paste0(str.sample_name, "_monaco_main_counts.csv")),
  row.names = FALSE
)

# UMAPs colored by each reference's labels
save_annotation_dimplot(
  obj.filtered,
  str.group.by = "hpca.main",
  str.file = file.path(str.plot_dir, paste0(str.sample_name, "_UMAP_annotation_hpca_main.pdf")),
  str.title = paste0(str.sample_name, ": HPCA main labels")
)
save_annotation_dimplot(
  obj.filtered,
  str.group.by = "dice.main",
  str.file = file.path(str.plot_dir, paste0(str.sample_name, "_UMAP_annotation_dice_main.pdf")),
  str.title = paste0(str.sample_name, ": DICE main labels")
)
save_annotation_dimplot(
  obj.filtered,
  str.group.by = "monaco.main",
  str.file = file.path(str.plot_dir, paste0(str.sample_name, "_UMAP_annotation_monaco_main.pdf")),
  str.title = paste0(str.sample_name, ": Monaco main labels")
)
save_annotation_dimplot(
  obj.filtered,
  str.group.by = "hpca.fine",
  str.file = file.path(str.plot_dir, paste0(str.sample_name, "_UMAP_annotation_hpca_fine.pdf")),
  str.title = paste0(str.sample_name, ": HPCA fine labels"),
  label = FALSE,
  repel = FALSE,
  dbl.width = 11,
  dbl.height = 8
)

# T cells by the HPCA main label, highlighted on the UMAP
obj.plot.hpca = subset(obj.filtered, cells = colnames(obj.filtered)[!is.na(obj.filtered$hpca.main)])
vec.tcells = colnames(obj.filtered)[!is.na(obj.filtered$hpca.main) & obj.filtered$hpca.main == str.tcell_label]

gg.tcell = DimPlot(obj.plot.hpca, reduction = "umap", cells.highlight = intersect(vec.tcells, colnames(obj.plot.hpca)), cols = "grey80") +
  ggtitle(paste0(str.sample_name, ": HPCA T cells highlighted"))
save_plot_pdf(
  gg.tcell,
  file.path(str.plot_dir, paste0(str.sample_name, "_UMAP_T_cells_highlight.pdf")),
  dbl.width = 8,
  dbl.height = 6
)

# Save the full annotated object and the T-cell barcodes
str.full_annotated_rds = file.path(
  str.seurat_dir,
  paste0(str.sample_name, "_fullPBMC_with_cell_annotations_multiome_processed.rds")
)
saveRDS(obj.filtered, str.full_annotated_rds)

write.table(
  vec.tcells,
  file = file.path(str.barcode_dir, paste0("Tcells_barcodes_", str.sample_name, ".txt")),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

cat("Preparing clean T-cell multiome object\n")
# Join the RNA layers when SeuratObject supports it
if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
  obj.filtered[["RNA"]] = SeuratObject::JoinLayers(obj.filtered[["RNA"]])
}

# New Seurat object with the RNA counts and metadata of the T cells
rna_counts_t = GetAssayData(obj.filtered, assay = "RNA", layer = "counts")
valid_cells = intersect(colnames(rna_counts_t), vec.tcells)
subset_counts = rna_counts_t[, valid_cells, drop = FALSE]

obj.tcell = CreateSeuratObject(
  counts = subset_counts,
  meta.data = obj.filtered@meta.data[valid_cells, , drop = FALSE]
)

# ATAC assay of the T cells with their fragments; add the gene annotation if it is missing
atac_counts_t = GetAssayData(obj.filtered, assay = "ATAC", layer = "counts")
subset_atac = atac_counts_t[, valid_cells, drop = FALSE]

frags_subset = CreateFragmentObject(
  path = str.fragments_path,
  cells = valid_cells,
  validate.fragments = TRUE
)

chrom_assay = CreateChromatinAssay(
  counts = subset_atac,
  fragments = frags_subset,
  sep = c(":", "-"),
  genome = "hg38",
  annotation = annotations
)

if (length(Annotation(chrom_assay)) == 0) {
  Annotation(chrom_assay) = annotations
}

obj.tcell[["ATAC"]] = chrom_assay
DefaultAssay(obj.tcell) = "ATAC"

cat("Calling peaks on T-cell subset\n")
# Call peaks on the T cells with MACS2
peaks_subset = CallPeaks(
  object = obj.tcell,
  assay = "ATAC",
  name = "tcell",
  macs2.path = str.macs2_path,
  outdir = normalizePath(str.peak_dir, mustWork = FALSE)
)

# Keep standard chromosomes; drop blacklist regions when a blacklist_hg38_unified object exists
peaks_subset = keepStandardChromosomes(peaks_subset, pruning.mode = "coarse")
if (exists("blacklist_hg38_unified")) {
  peaks_subset = subsetByOverlaps(peaks_subset, blacklist_hg38_unified, invert = TRUE)
}

# Save the peaks
saveRDS(
  peaks_subset,
  file.path(str.peak_dir, paste0("peaks_subset_", str.sample_name, ".rds"))
)

# Count fragments in the new peaks and save the matrix
frag = Fragments(obj.tcell[["ATAC"]])[[1]]
peak_counts = FeatureMatrix(
  fragments = frag,
  features = peaks_subset,
  cells = colnames(obj.tcell)
)

saveRDS(
  peak_counts,
  file.path(str.peak_dir, paste0("peak_counts_", str.sample_name, ".rds"))
)

# Replace the ATAC assay with the new peak counts
obj.tcell[["ATAC"]] = CreateChromatinAssay(
  counts = peak_counts,
  fragments = frag,
  annotation = annotations
)
if (length(Annotation(obj.tcell[["ATAC"]])) == 0) {
  Annotation(obj.tcell[["ATAC"]]) = annotations
}

cat("Filtering low-expression genes after T-cell extraction\n")
# Keep genes detected in at least dbl.gene_fraction_cutoff of the T cells
DefaultAssay(obj.tcell) = "RNA"
gene_counts = GetAssayData(obj.tcell, assay = "RNA", layer = "counts")
gene_frac = Matrix::rowSums(gene_counts > 0) / ncol(obj.tcell)
genes_keep = names(gene_frac[gene_frac >= dbl.gene_fraction_cutoff])
obj.tcell[["RNA"]] = subset(obj.tcell[["RNA"]], features = genes_keep)

# Cells, genes and peaks of the T-cell object, saved as a CSV
df.tcell_summary = data.frame(
  metric = c(
    "full_pbmc_cells_after_qc",
    "tcell_count",
    "tcell_fraction_of_filtered_pbmc",
    "rna_genes_after_tcell_gene_filter",
    "atac_peak_count"
  ),
  value = c(
    ncol(obj.filtered),
    ncol(obj.tcell),
    ncol(obj.tcell) / ncol(obj.filtered),
    nrow(obj.tcell[["RNA"]]),
    nrow(obj.tcell[["ATAC"]])
  ),
  stringsAsFactors = FALSE
)

write.csv(
  df.tcell_summary,
  file.path(str.seurat_dir, paste0(str.sample_name, "_tcell_extraction_summary.csv")),
  row.names = FALSE
)

# Save the T-cell object, also as the pipeline input
str.tcell_rds = file.path(
  str.seurat_dir,
  paste0(str.sample_name, "_seurat_multiome_processed.rds")
)
saveRDS(obj.tcell, str.tcell_rds)
saveRDS(obj.tcell, str.pipeline_out)

# Reload and check that the ATAC gene annotation was kept
obj.check = readRDS(str.pipeline_out)
stopifnot(length(Annotation(obj.check[["ATAC"]])) > 0)

cat("Done\n")
cat("Full annotated object:", str.full_annotated_rds, "\n")
cat("T-cell object:", str.tcell_rds, "\n")
cat("Pipeline object:", str.pipeline_out, "\n")
