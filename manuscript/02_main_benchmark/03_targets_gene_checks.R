# Sequencing depth and subcluster structure of each cell type (main analysis), per target gene and per cell type; the
# per-cell-type table gives the depth and subcluster measures of Figure 2d and Supplementary Figure S9.
#   UMI depth: each target's mean count in the training cells where it is detected, and each cell type's median UMI per
#              training cell
#   Subclusters: Seurat clusters of each cell type (resolution 0.5) and each target's share of variance between clusters
# Inputs: tables/targets1000_preliminary/targets1000_D_gene_scores_and_properties.csv
#         (02_main_benchmark/02_targets_gene_groups.R); split objects of the cell types
# Outputs: tables/targets1000_preliminary/targets1000_G_gene_checks.csv, targets1000_G_context_checks.csv
# Usage: Rscript 02_main_benchmark/03_targets_gene_checks.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(Seurat))

# Results of the main runs and the folders this script reads and writes
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
PROCESSED <- file.path(T1000_ROOT, "scRNA_scATAC/data/processed")
# Gene scores of 02_targets_gene_groups.R (defines the cell types and targets checked here)
scores <- read.csv(file.path(TABLE_DIR, "targets1000_D_gene_scores_and_properties.csv"), colClasses = c(Gene = "character"))

# Share of each gene's variance (rows of X) that lies between the groups of cells in cluster
between_cluster_share <- function(X, cluster) {
  total <- rowSums((X - rowMeans(X))^2)
  means <- sapply(split(seq_len(ncol(X)), cluster), function(i) rowMeans(X[, i, drop = FALSE]))
  sizes <- as.numeric(table(cluster)[colnames(means)])
  between <- rowSums(sweep((means - rowMeans(X))^2, 2, sizes, "*"))
  ifelse(total > 0, between / total, NA_real_)
}

# One pass per cell type: its split object, RNA counts of its targets and its training cells
gene_rows <- list(); context_rows <- list()
for (ds in unique(scores$Dataset)) {
  obj <- readRDS(file.path(PROCESSED, "splits", ds, paste0(ds, "_seurat_obj_with_splits.rds")))
  DefaultAssay(obj) <- "RNA"
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
  targets <- intersect(scores$Gene[scores$Dataset == ds], rownames(counts))
  train <- colnames(obj)[obj$data_split == "train"]
  # Mean UMI count of each target in the training cells where it is detected
  tc <- counts[targets, train, drop = FALSE]
  umi_detected <- Matrix::rowSums(tc) / pmax(Matrix::rowSums(tc > 0), 1)
  # Clusters of all cells of the cell type from its own variable genes
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, random.seed = 123, verbose = FALSE)
  # Share of each target's normalised expression variance between clusters
  X <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[targets, , drop = FALSE])
  share <- between_cluster_share(X, obj$seurat_clusters)
  # Per-gene row; per-cell-type row with cells, clusters, median UMI per training cell and median between-cluster share
  gene_rows[[ds]] <- data.frame(Dataset = ds, Gene = targets, UMI_when_detected = umi_detected, Between_cluster_share = share)
  context_rows[[ds]] <- data.frame(Dataset = ds, n_cells = ncol(obj), n_clusters = nlevels(obj$seurat_clusters),
                                   Median_UMI_per_cell = median(Matrix::colSums(counts[, train, drop = FALSE])),
                                   Median_between_cluster_share = median(share, na.rm = TRUE))
  message(ds, ": ", nlevels(obj$seurat_clusters), " clusters, median UMI/cell ", context_rows[[ds]]$Median_UMI_per_cell)
  rm(obj, counts, X); gc()
}
# Per-gene checks joined to the gene scores; both tables saved
genes <- bind_rows(gene_rows) %>% left_join(scores, by = c("Dataset", "Gene"))
save_table(genes, "targets1000_G_gene_checks")
save_table(bind_rows(context_rows), "targets1000_G_context_checks")
