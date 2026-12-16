#' Simulate a small multiome data set
#'
#' Builds a toy Seurat object with paired RNA and ATAC counts, for trying the
#' package and for the vignette. Gene `i` sits on chr1 at `i` x 100 kb (+
#' strand) and has two peaks: one at its TSS and one 40 kb downstream. A few
#' cell programs shared by all genes drive the expression of each gene and the
#' accessibility of its TSS peak; the downstream peaks are noise.
#'
#' @param n_genes Number of genes.
#' @param n_cells Number of cells.
#' @param n_programs Number of cell programs.
#' @param seed Random seed.
#' @param config Settings from [scmp_config()]; its `split` section gives the
#'   data split.
#'
#' @return A Seurat object with an `RNA` assay, an `ATAC` chromatin assay with
#'   a gene annotation, and a `data_split` column (see [split_cells()]).
#' @export
#' @examples
#' obj <- simulate_multiome(n_genes = 50, n_cells = 100)
#' table(obj$data_split)
simulate_multiome <- function(n_genes = 200, n_cells = 300, n_programs = 3, seed = 1, config = scmp_config()) {
  set.seed(seed)
  genes <- paste0("Gene", seq_len(n_genes))
  cells <- paste0("cell", seq_len(n_cells))

  # Activity of each gene in each cell: cell programs times gene loadings
  programs <- matrix(stats::rnorm(n_cells * n_programs), n_cells, n_programs)
  loadings <- matrix(stats::rnorm(n_genes * n_programs, sd = 0.6), n_genes, n_programs)
  activity <- loadings %*% t(programs)

  # RNA counts: baseline expression of each gene scaled by its activity
  baseline <- stats::runif(n_genes, 0.5, 5)
  rna <- matrix(stats::rpois(n_genes * n_cells, baseline * exp(activity)), n_genes, n_cells,
                dimnames = list(genes, cells))

  # ATAC counts: TSS peaks follow the gene's activity, downstream peaks are noise
  tss <- seq_len(n_genes) * 1e5
  tss_peaks <- paste0("chr1-", tss - 250, "-", tss + 250)
  far_peaks <- paste0("chr1-", tss + 40000, "-", tss + 40500)
  atac <- rbind(matrix(stats::rpois(n_genes * n_cells, 1.5 * exp(activity)), n_genes, n_cells),
                matrix(stats::rpois(n_genes * n_cells, 1.5), n_genes, n_cells))
  # Peaks sorted by position
  peak_order <- order(c(tss - 250, tss + 40000))
  atac <- atac[peak_order, ]
  dimnames(atac) <- list(c(tss_peaks, far_peaks)[peak_order], cells)

  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(rna, sparse = TRUE), assay = "RNA")
  obj[["ATAC"]] <- Signac::CreateChromatinAssay(Matrix::Matrix(atac, sparse = TRUE), sep = c("-", "-"))
  # Gene annotation: a 5-kb gene body from each TSS, one transcript per gene, with the columns Signac requires
  Signac::Annotation(obj[["ATAC"]]) <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(tss, width = 5000), strand = "+", gene_name = genes, gene_id = genes,
    tx_id = genes, gene_biotype = "protein_coding", type = "exon")
  obj$data_split <- split_cells(cells, config)$data_split
  obj
}
