#' Read a 10x Multiome sample into a Seurat object
#'
#' Splits the filtered feature-barcode matrix into gene expression (`RNA`) and
#' peak (`ATAC`) counts and attaches the fragment file and gene annotation to
#' the ATAC assay.
#'
#' @param matrix_dir Folder with the filtered feature-barcode matrix
#'   (`matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`).
#' @param fragments Path to the ATAC fragment file (bgzipped, with its `.tbi` index).
#' @param annotation Gene annotation (GRanges with a `gene_name` column, for
#'   example from `Signac::GetGRangesFromEnsDb()`), in the peaks' chromosome naming.
#' @param genome Chromosome lengths of the reference: a `Seqinfo` object, or
#'   anything `GenomeInfoDb::seqinfo()` accepts, such as a BSgenome.
#'
#' @return Seurat object with `RNA` and `ATAC` assays.
#' @export
read_multiome <- function(matrix_dir, fragments, annotation, genome) {
  files <- file.path(matrix_dir, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))
  if (!all(file.exists(files))) stop("missing in `matrix_dir`: ", paste(basename(files[!file.exists(files)]), collapse = ", "))
  if (!file.exists(fragments)) stop("fragment file not found: ", fragments)
  if (!methods::is(genome, "Seqinfo")) genome <- GenomeInfoDb::seqinfo(genome)
  counts <- Seurat::ReadMtx(mtx = files[1], features = files[2], cells = files[3])
  # Feature type (third column of features.tsv) of each row
  type <- utils::read.delim(files[2], header = FALSE)$V3
  rna <- counts[type %in% c("Gene Expression", "Gene expression", "Gene"), , drop = FALSE]
  atac <- counts[type %in% c("Peaks", "Peak"), , drop = FALSE]
  if (nrow(rna) == 0 || nrow(atac) == 0) stop("the matrix needs both Gene Expression and Peaks rows")
  object <- SeuratObject::CreateSeuratObject(rna, assay = "RNA")
  frags <- Signac::CreateFragmentObject(fragments, cells = colnames(object), validate.fragments = TRUE)
  object[["ATAC"]] <- Signac::CreateChromatinAssay(atac, fragments = frags, sep = c(":", "-"), annotation = annotation,
                                                   genome = GenomeInfoDb::keepStandardChromosomes(genome))
  object
}

#' Compute cell QC metrics and keep the cells that pass
#'
#' Adds nucleosome signal and TSS enrichment (Signac) and the percentage of RNA
#' counts from mitochondrial genes, then keeps the cells strictly inside every
#' threshold given. Thresholds are chosen per sample from the metric
#' distributions; a threshold left `NULL` is not applied.
#'
#' @param object Seurat object with `RNA` and `ATAC` assays, the ATAC assay with
#'   its fragment file and gene annotation (see [read_multiome()]).
#' @param min_features_rna,max_features_rna Genes detected per cell (`nFeature_RNA`).
#' @param min_count_rna,max_count_rna RNA counts per cell (`nCount_RNA`).
#' @param max_percent_mt Percentage of RNA counts from mitochondrial genes (`percent.mt`).
#' @param min_count_atac,max_count_atac ATAC counts per cell (`nCount_ATAC`).
#' @param max_nucleosome_signal Nucleosome signal (`nucleosome_signal`).
#' @param min_tss_enrichment TSS enrichment (`TSS.enrichment`).
#' @param mt_pattern Pattern of mitochondrial gene names: `"^MT-"` (human) or `"^mt-"` (mouse).
#'
#' @return The object with the QC metrics in its metadata, restricted to the
#'   cells that pass.
#' @export
run_qc <- function(object, min_features_rna = NULL, max_features_rna = NULL, min_count_rna = NULL,
                   max_count_rna = NULL, max_percent_mt = NULL, min_count_atac = NULL, max_count_atac = NULL,
                   max_nucleosome_signal = NULL, min_tss_enrichment = NULL, mt_pattern = "^MT-") {
  SeuratObject::DefaultAssay(object) <- "ATAC"
  object <- Signac::NucleosomeSignal(object, verbose = FALSE)
  object <- Signac::TSSEnrichment(object, verbose = FALSE)
  SeuratObject::DefaultAssay(object) <- "RNA"
  object[["percent.mt"]] <- Seurat::PercentageFeatureSet(object, pattern = mt_pattern, assay = "RNA")

  keep <- qc_keep(object[[]], min_features_rna, max_features_rna, min_count_rna, max_count_rna, max_percent_mt,
                  min_count_atac, max_count_atac, max_nucleosome_signal, min_tss_enrichment)
  if (!any(keep)) stop("no cells pass the QC thresholds")
  message(sprintf("QC: %d of %d cells kept", sum(keep), length(keep)))
  object[, keep]
}

# TRUE for cells strictly inside every threshold given (NULL thresholds skipped; a missing metric fails)
qc_keep <- function(m, min_features_rna = NULL, max_features_rna = NULL, min_count_rna = NULL, max_count_rna = NULL,
                    max_percent_mt = NULL, min_count_atac = NULL, max_count_atac = NULL,
                    max_nucleosome_signal = NULL, min_tss_enrichment = NULL) {
  # TRUE where the metric is above (or below) the threshold, or where no threshold is given
  above <- function(x, t) if (is.null(t)) rep(TRUE, nrow(m)) else x > t
  below <- function(x, t) if (is.null(t)) rep(TRUE, nrow(m)) else x < t
  keep <- above(m$nFeature_RNA, min_features_rna) & below(m$nFeature_RNA, max_features_rna) &
    above(m$nCount_RNA, min_count_rna) & below(m$nCount_RNA, max_count_rna) &
    below(m$percent.mt, max_percent_mt) &
    above(m$nCount_ATAC, min_count_atac) & below(m$nCount_ATAC, max_count_atac) &
    below(m$nucleosome_signal, max_nucleosome_signal) & above(m$TSS.enrichment, min_tss_enrichment)
  keep[is.na(keep)] <- FALSE
  keep
}
