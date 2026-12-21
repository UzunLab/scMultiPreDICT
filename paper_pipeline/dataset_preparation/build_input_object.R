# Builds the step-02 input Seurat object for one manifest dataset, following the cell-type preprocessing
# used for the existing PBMC and mouse brain subsets: select cells, call peaks with MACS2 on all fragments
# of the sample (Signac CallPeaks uses the whole fragment file), count the selected cells' fragments in
# those peaks, and keep genes detected in >= GENE_FRACTION of the cells.
# Optional manifest columns:
#   gene_filter_celltypes  comma-separated cell types of labels_file; keep genes detected in >= GENE_FRACTION
#                          of the cells of at least one of them (instead of all selected cells)
#   reuse_source_peaks     TRUE: use the source object's peaks and peak counts instead of calling MACS2
#   peak_call_min_cells    N: peaks = union of a MACS2 call on all fragments and one MACS2 call per labelled
#                          population with >= N selected cells (labels_file; unlabelled cells excluded)
#   peaks_file             path to a saved peak set (.rds GRanges) to count instead of calling MACS2
#   keep_genes_file        genes (one per line) kept regardless of the detection filter
# Output: <BASE_OUTPUT_DIR>/seurat_obj/<dataset>/<dataset>_seurat_multiome_processed.rds
#   (BASE_OUTPUT_DIR from SCMP_PROCESSED_DIR when set)
# Usage: Rscript build_input_object.R <manifest.tsv> <dataset> [--check]
#   --check loads the inputs and reports cell and gene counts without calling peaks or saving

# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R next to this script
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "paths.R"))

suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(GenomicRanges); library(GenomeInfoDb); library(readr); library(dplyr)
})

# Manifest path, dataset name and check-only flag
args <- commandArgs(trailingOnly = TRUE)
MANIFEST <- args[1]
DATASET <- args[2]
CHECK_ONLY <- "--check" %in% args

# Output folder, MACS2 path, detection cutoff, and genome size and blacklist per genome
BASE_OUTPUT_DIR <- Sys.getenv("SCMP_PROCESSED_DIR", file.path(RESULTS_ROOT, "scRNA_scATAC/data/processed"))
MACS2_PATH <- Sys.getenv("SCMP_MACS2", "macs2")
GENE_FRACTION <- 0.10
GENOME_SIZE <- c(hg38 = 2.7e9, mm10 = 1.87e9)
BLACKLIST <- list(hg38 = Signac::blacklist_hg38_unified, mm10 = Signac::blacklist_mm10)
# Chromosome sizes from the local BSgenome packages (compute nodes cannot download them from UCSC)
GENOME_PACKAGE <- c(hg38 = "BSgenome.Hsapiens.UCSC.hg38", mm10 = "BSgenome.Mmusculus.UCSC.mm10")

# Manifest row for this dataset, all fields as text
row <- read_tsv(MANIFEST, col_types = cols(.default = "c"), na = character()) %>% filter(dataset == DATASET)
if (nrow(row) != 1) stop("Dataset not found once in manifest: ", DATASET)
# Value of an optional manifest column ("" when the column is absent)
field <- function(name) if (name %in% names(row)) row[[name]] else ""
genome <- row$genome
out_dir <- file.path(BASE_OUTPUT_DIR, "seurat_obj", DATASET)
cat(sprintf("Dataset: %s | genome: %s | source: %s\n", DATASET, genome, row$source_rds))

# Source object: QC cells, QC metrics, fragment path and gene annotation
source_obj <- readRDS(row$source_rds)
source_obj[["RNA"]] <- JoinLayers(source_obj[["RNA"]])
fragment_path <- Fragments(source_obj[["ATAC"]])[[1]]@path
gene_annotation <- Annotation(source_obj[["ATAC"]])

# Cells: the listed barcodes, or all cells of the source object
cells <- if (nzchar(row$cells_file)) readLines(row$cells_file) else colnames(source_obj)
missing_cells <- setdiff(cells, colnames(source_obj))
if (length(missing_cells) > 0) stop(length(missing_cells), " listed cells are not in the source object")
cat(sprintf("Cells: %d\n", length(cells)))

# RNA counts: raw matrix (all genes) when given, otherwise the source object's counts
if (nzchar(row$raw_mtx)) {
  raw <- ReadMtx(mtx = row$raw_mtx, features = row$raw_features, cells = row$raw_barcodes)
  feature_types <- read_tsv(row$raw_features, col_names = FALSE, show_col_types = FALSE)$X3
  rna_counts <- raw[feature_types == "Gene Expression", , drop = FALSE]
  if (!all(cells %in% colnames(rna_counts))) stop("Some cells are missing from the raw matrix")
  rna_counts <- rna_counts[, cells, drop = FALSE]
  rm(raw)
} else {
  rna_counts <- GetAssayData(source_obj, assay = "RNA", layer = "counts")[, cells, drop = FALSE]
}

if (nzchar(field("gene_filter_celltypes"))) {
  # Genes detected in >= GENE_FRACTION of the cells of at least one listed cell type
  filter_types <- trimws(strsplit(field("gene_filter_celltypes"), ",")[[1]])
  cell_labels <- read_tsv(row$labels_file, show_col_types = FALSE)
  cell_type <- cell_labels$celltype[match(cells, cell_labels$barcode)]
  missing_types <- setdiff(filter_types, cell_type)
  if (length(missing_types) > 0) stop("Cell types not in labels_file: ", paste(missing_types, collapse = ", "))
  genes_keep <- unique(unlist(lapply(filter_types, function(ct) {
    in_type <- which(cell_type == ct)
    frac <- Matrix::rowSums(rna_counts[, in_type, drop = FALSE] > 0) / length(in_type)
    names(frac)[frac >= GENE_FRACTION]
  })))
  genes_keep <- rownames(rna_counts)[rownames(rna_counts) %in% genes_keep]
  cat(sprintf("Genes: %d before, %d detected in >= %.0f%% of the cells of at least one of %d cell types\n",
              nrow(rna_counts), length(genes_keep), 100 * GENE_FRACTION, length(filter_types)))
} else {
  # Genes detected in >= GENE_FRACTION of the selected cells
  gene_frac <- Matrix::rowSums(rna_counts > 0) / length(cells)
  genes_keep <- names(gene_frac)[gene_frac >= GENE_FRACTION]
  cat(sprintf("Genes: %d before, %d after the %.0f%% detection filter\n", nrow(rna_counts), length(genes_keep), 100 * GENE_FRACTION))
}
# Genes kept regardless of detection (e.g. a reference sample's targets and RNA predictors for cross-sample tests)
if (nzchar(field("keep_genes_file"))) {
  extra <- intersect(readLines(field("keep_genes_file")), rownames(rna_counts))
  added <- setdiff(extra, genes_keep)
  genes_keep <- rownames(rna_counts)[rownames(rna_counts) %in% c(genes_keep, extra)]
  cat(sprintf("Genes: %d kept from keep_genes_file (%d below the detection filter), %d in total\n",
              length(extra), length(added), length(genes_keep)))
}

# QC metadata of the selected cells, without the old split and ATAC counts (recomputed below)
meta <- source_obj@meta.data[cells, setdiff(colnames(source_obj@meta.data), c("data_split", "nCount_ATAC", "nFeature_ATAC")), drop = FALSE]
# Authors' cell-type label when a label file is given
if (nzchar(row$labels_file)) {
  labels <- read_tsv(row$labels_file, show_col_types = FALSE)
  meta$celltype <- labels$celltype[match(cells, labels$barcode)]
}
# Peak options from the manifest
reuse_peaks <- toupper(field("reuse_source_peaks")) == "TRUE"
call_min_cells <- suppressWarnings(as.integer(field("peak_call_min_cells")))
call_by_population <- !is.na(call_min_cells)
if (reuse_peaks || call_by_population) {
  # Peak counts of the selected cells in the source object's peaks
  source_peak_counts <- GetAssayData(source_obj, assay = "ATAC", layer = "counts")[, cells, drop = FALSE]
}
# Free the source object
rm(source_obj); invisible(gc())

# With --check, print the inputs and stop
if (CHECK_ONLY) {
  cat(sprintf("[CHECK] fragments: %s (exists: %s)\n", fragment_path, file.exists(fragment_path)))
  cat(sprintf("[CHECK] annotation ranges: %d\n", length(gene_annotation)))
  if ("celltype" %in% colnames(meta)) print(table(meta$celltype))
  quit(save = "no", status = 0)
}

# Seurat object with the kept genes
seurat_obj <- CreateSeuratObject(counts = rna_counts[genes_keep, , drop = FALSE], assay = "RNA", meta.data = meta)

# Fragments of the selected cells
fragments <- CreateFragmentObject(path = fragment_path, cells = cells, validate.fragments = TRUE)
if (reuse_peaks) {
  # Source object's peaks and counts
  peak_counts <- source_peak_counts
  cat(sprintf("Peaks from the source object: %d\n", nrow(peak_counts)))
} else {
  # Peaks called with MACS2 on all fragments of the sample; filtered peaks from an earlier run are reused
  dir.create(file.path(out_dir, "macs2"), recursive = TRUE, showWarnings = FALSE)
  peaks_file <- file.path(out_dir, "macs2", paste0(DATASET, "_peaks.rds"))
  if (nzchar(field("peaks_file"))) {
    # Saved peak set given in the manifest
    peaks <- readRDS(field("peaks_file"))
    cat(sprintf("Peaks from %s\n", field("peaks_file")))
  } else if (file.exists(peaks_file)) {
    peaks <- readRDS(peaks_file)
    cat(sprintf("Reusing filtered peaks: %s\n", peaks_file))
  } else {
    peaks <- CallPeaks(object = fragments, macs2.path = MACS2_PATH, outdir = file.path(out_dir, "macs2"),
                       name = DATASET, effective.genome.size = GENOME_SIZE[[genome]])
    if (call_by_population) {
      # Labelled populations with at least call_min_cells selected cells
      sizes <- table(meta$celltype)
      populations <- setdiff(names(sizes)[sizes >= call_min_cells], "unlabelled")
      cat(sprintf("Population peak calls (>= %d cells): %s\n", call_min_cells, paste(populations, collapse = ", ")))
      # Chromatin assay on the source peaks, used only to split the fragments by population
      split_obj <- CreateSeuratObject(counts = CreateChromatinAssay(counts = source_peak_counts, fragments = fragments),
                                      assay = "ATAC", meta.data = meta)
      population_peaks <- CallPeaks(object = split_obj, group.by = "celltype", idents = populations,
                                    macs2.path = MACS2_PATH, outdir = file.path(out_dir, "macs2"),
                                    effective.genome.size = GENOME_SIZE[[genome]])
      rm(split_obj); invisible(gc())
      # Union of the all-fragment peaks and the population peaks, overlapping peaks merged
      cat(sprintf("Peaks: %d from all fragments, %d from populations\n", length(peaks), length(population_peaks)))
      peaks <- reduce(c(granges(peaks), granges(population_peaks)))
    }
    # Standard chromosomes only, blacklist regions removed
    peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
    peaks <- subsetByOverlaps(peaks, BLACKLIST[[genome]], invert = TRUE)
    saveRDS(peaks, peaks_file)
  }
  cat(sprintf("Peaks after filtering: %d\n", length(peaks)))
  # Fragment counts in the new peaks for the selected cells
  peak_counts <- FeatureMatrix(fragments = fragments, features = peaks, cells = cells)
}
# ATAC assay with the peak counts, gene annotation and chromosome sizes
genome_info <- GenomeInfoDb::seqinfo(getExportedValue(GENOME_PACKAGE[[genome]], GENOME_PACKAGE[[genome]]))
seurat_obj[["ATAC"]] <- CreateChromatinAssay(counts = peak_counts, fragments = fragments,
                                             annotation = gene_annotation, genome = genome_info)
# ATAC library size and detected peaks per cell
seurat_obj$nCount_ATAC <- Matrix::colSums(peak_counts)
seurat_obj$nFeature_ATAC <- Matrix::colSums(peak_counts > 0)

# Save the object
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(seurat_obj, file.path(out_dir, paste0(DATASET, "_seurat_multiome_processed.rds")))
# Summary of the built object
write_csv(tibble(dataset = DATASET, cells = ncol(seurat_obj), genes = nrow(seurat_obj[["RNA"]]),
                 peaks = nrow(seurat_obj[["ATAC"]]), fragments = fragment_path),
          file.path(out_dir, paste0(DATASET, "_build_summary.csv")))
cat(sprintf("Saved %s\n", file.path(out_dir, paste0(DATASET, "_seurat_multiome_processed.rds"))))
