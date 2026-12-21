# Utilities for selecting RNA predictor genes from training data only.

# Standard name of the predictor mode; stop if unsupported
normalize_rna_predictor_mode <- function(mode) {
  mode <- tolower(trimws(as.character(mode[[1]])))
  aliases <- c(
    hvg = "hvg",
    all = "all_expressed",
    all_expressed = "all_expressed",
    provided = "provided"
  )
  if (!mode %in% names(aliases)) {
    stop("Unsupported RNA_PREDICTOR_MODE: ", mode,
         ". Use hvg, all_expressed, or provided.")
  }
  unname(aliases[[mode]])
}

# Read a gene list, skipping empty and comment lines
read_predictor_gene_file <- function(path) {
  path <- path.expand(trimws(as.character(path[[1]])))
  if (!nzchar(path) || !file.exists(path)) {
    stop("RNA predictor gene file does not exist: ", path)
  }
  genes <- trimws(readLines(path, warn = FALSE))
  unique(genes[nzchar(genes) & !startsWith(genes, "#")])
}

# Raw RNA counts of the training cells, for Seurat v5 layers or older slots
get_training_rna_counts <- function(seurat_train) {
  old_assay <- Seurat::DefaultAssay(seurat_train)
  on.exit(Seurat::DefaultAssay(seurat_train) <- old_assay, add = TRUE)
  Seurat::DefaultAssay(seurat_train) <- "RNA"
  tryCatch(
    Seurat::GetAssayData(seurat_train, assay = "RNA", layer = "counts"),
    error = function(e) Seurat::GetAssayData(seurat_train, assay = "RNA", slot = "counts")
  )
}

# Pick the RNA predictor genes on the training cells
resolve_rna_predictor_vocabulary <- function(
    seurat_train,
    smoothed_train_rna,
    hvg_ranked,
    mode = "hvg",
    n_hvg = 1000L,
    provided_file = "",
    min_detection = 0.10,
    min_mean = 0,
    min_variance = 0,
    max_genes = Inf,
    exclude_patterns = character()) {

  # Check the mode and the detection threshold
  mode <- normalize_rna_predictor_mode(mode)
  min_detection <- as.numeric(min_detection)
  if (!is.finite(min_detection) || min_detection < 0 || min_detection > 1) {
    stop("RNA_PREDICTOR_MIN_DETECTION must be a fraction between 0 and 1.")
  }

  # Genes present in the smoothed training RNA
  expression_matrix <- smoothed_train_rna
  available <- rownames(expression_matrix)
  if (is.null(available)) stop("Training RNA matrix has no gene names.")

  # hvg mode: the top n_hvg ranked HVGs present in the data
  if (mode == "hvg") {
    genes <- intersect(as.character(hvg_ranked), available)
    genes <- head(genes, min(as.integer(n_hvg), length(genes)))
    metrics <- data.frame(
      gene = genes, detection_fraction = NA_real_, mean_expression = NA_real_,
      variance = NA_real_, selected = TRUE, selection_rank = seq_along(genes),
      stringsAsFactors = FALSE
    )
    return(list(genes = genes, metrics = metrics, mode = mode))
  }

  # provided mode: the listed genes present in the data, capped at max_genes
  if (mode == "provided") {
    genes <- intersect(read_predictor_gene_file(provided_file), available)
    if (length(genes) == 0) stop("No provided RNA predictor genes occur in the training RNA matrix.")
    if (is.finite(max_genes)) genes <- head(genes, as.integer(max_genes))
    metrics <- data.frame(
      gene = genes, detection_fraction = NA_real_, mean_expression = NA_real_,
      variance = NA_real_, selected = TRUE, selection_rank = seq_along(genes),
      stringsAsFactors = FALSE
    )
    return(list(genes = genes, metrics = metrics, mode = mode))
  }

  # all_expressed mode: raw counts and smoothed values of the shared genes
  counts <- get_training_rna_counts(seurat_train)
  common <- intersect(rownames(counts), available)
  counts <- counts[common, , drop = FALSE]
  expr <- expression_matrix[common, , drop = FALSE]

  # Fraction of cells detected, mean and variance per gene
  detection <- Matrix::rowMeans(counts > 0)
  means <- Matrix::rowMeans(expr)
  variances <- pmax(0, Matrix::rowMeans(expr ^ 2) - means ^ 2)

  # Per-gene metrics and the filters each gene passes
  metrics <- data.frame(
    gene = common,
    detection_fraction = as.numeric(detection),
    mean_expression = as.numeric(means),
    variance = as.numeric(variances),
    stringsAsFactors = FALSE
  )
  metrics$passes_detection <- metrics$detection_fraction >= min_detection
  metrics$passes_mean <- metrics$mean_expression >= as.numeric(min_mean)
  metrics$passes_variance <- metrics$variance > as.numeric(min_variance)
  metrics$excluded_pattern <- FALSE
  # Flag genes matching an exclusion pattern
  if (length(exclude_patterns) > 0) {
    patterns <- exclude_patterns[nzchar(exclude_patterns)]
    if (length(patterns) > 0) {
      metrics$excluded_pattern <- Reduce(
        `|`, lapply(patterns, function(pattern) grepl(pattern, metrics$gene))
      )
    }
  }
  # Eligible genes pass all filters
  metrics$eligible <- metrics$passes_detection & metrics$passes_mean &
    metrics$passes_variance & !metrics$excluded_pattern

  eligible <- metrics[metrics$eligible, , drop = FALSE]
  # Preserve the assay's gene order. The all_expressed mode deliberately does
  # not rank genes by variability; variance is used only to remove constant
  # predictors that cannot contribute to any fitted model.
  if (is.finite(max_genes)) eligible <- head(eligible, as.integer(max_genes))
  genes <- eligible$gene
  if (length(genes) == 0) stop("No RNA predictor genes passed the training-only filters.")

  # Mark the selected genes and their order
  metrics$selected <- metrics$gene %in% genes
  metrics$selection_rank <- match(metrics$gene, genes)
  list(genes = genes, metrics = metrics, mode = mode)
}
