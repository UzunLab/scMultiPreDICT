# ============================================================================
# Shared helper functions for ATAC bin workflows
# ============================================================================
# These helpers support the bin-native ATAC-only pipeline.
#
# DESIGN SUMMARY
# - Step 03 uses a broad ATAC bin universe for metacell construction so the
#   cell-cell neighborhood graph does not depend on the target gene list.
# - Step 04 maps those broad bins back to each gene's TSS window to create the
#   local cis-regulatory feature matrices used for prediction.
# - Fragment counts are computed from raw fragments, not from the peak-by-cell
#   count matrix.
#
# NORMALIZATION STRATEGY — matched exactly to the peak-based approach
# Both RNA and ATAC go through the same pipeline:
#   raw counts → kNN smooth → CPM → log1p
#
# This mirrors smooth_expression() in the peak script exactly.
# TF-IDF is used ONLY inside build_bin_lsi_fit() for the LSI embedding —
# it is never applied to the prediction feature values.
# ============================================================================

# Trimmed, expanded path, or "" if empty
normalize_optional_path_bin <- function(path_value) {
  if (is.null(path_value) || length(path_value) == 0) return("")
  path_value <- trimws(as.character(path_value[[1]]))
  if (!nzchar(path_value)) return("")
  path.expand(path_value)
}

# Target gene file: a resolved path if set, else the user file, else the auto-generated file
resolve_target_gene_file_bin <- function(resolved_var, user_var, auto_var, use_gene_set) {
  if (exists(resolved_var, inherits = TRUE))
    return(normalize_optional_path_bin(get(resolved_var, inherits = TRUE)))

  user_path <- if (exists(user_var, inherits = TRUE))
    normalize_optional_path_bin(get(user_var, inherits = TRUE)) else ""

  auto_path <- if (exists(auto_var, inherits = TRUE))
    normalize_optional_path_bin(get(auto_var, inherits = TRUE)) else ""

  if (nzchar(user_path)) return(user_path)
  if (use_gene_set || (nzchar(auto_path) && file.exists(auto_path))) return(auto_path)
  ""
}

# Read the requested target gene sets; stop if a file is missing or no set is found
resolve_target_gene_sets_bin <- function(model_gene_set,
                                         resolved_hvg_gene_file    = "",
                                         resolved_random_gene_file = "",
                                         context_label             = "bin workflow") {
  use_hvg_targets    <- model_gene_set %in% c("HVG", "both")
  use_random_targets <- model_gene_set %in% c("Random_genes", "both")
  gene_sets          <- list()

  # HVG targets
  if (use_hvg_targets) {
    if (!nzchar(resolved_hvg_gene_file))
      stop(sprintf("No HVG target gene file available for %s.", context_label))
    if (!file.exists(resolved_hvg_gene_file))
      stop(sprintf("Resolved HVG gene file does not exist: %s", resolved_hvg_gene_file))
    hvg_genes <- unique(readLines(resolved_hvg_gene_file, warn = FALSE))
    hvg_genes <- hvg_genes[nzchar(hvg_genes)]
    if (length(hvg_genes) > 0) gene_sets$HVG <- hvg_genes
  }

  # Random targets
  if (use_random_targets) {
    if (!nzchar(resolved_random_gene_file))
      stop(sprintf("No random target gene file available for %s.", context_label))
    if (!file.exists(resolved_random_gene_file))
      stop(sprintf("Resolved random gene file does not exist: %s", resolved_random_gene_file))
    random_genes <- unique(readLines(resolved_random_gene_file, warn = FALSE))
    random_genes <- random_genes[nzchar(random_genes)]
    if (length(random_genes) > 0) gene_sets$Random_genes <- random_genes
  }

  if (length(gene_sets) == 0)
    stop(sprintf("No target gene sets resolved for %s.", context_label))

  gene_sets
}

# EnsDb object: the config's get_ensdb() if defined, else the ENSDB_PACKAGE object
get_ensdb_from_config_fallback <- function() {
  if (exists("get_ensdb", inherits = TRUE) && is.function(get("get_ensdb", inherits = TRUE)))
    return(get("get_ensdb", inherits = TRUE)())

  if (!exists("ENSDB_PACKAGE", inherits = TRUE))
    stop("ENSDB_PACKAGE is not defined in the loaded config.")

  ensdb_pkg <- get("ENSDB_PACKAGE", inherits = TRUE)
  if (!requireNamespace(ensdb_pkg, quietly = TRUE))
    stop(sprintf("Required EnsDb package is not installed: %s", ensdb_pkg))

  getExportedValue(ensdb_pkg, ensdb_pkg)
}

# BSgenome object: the config's get_bsgenome() if defined, else the BSGENOME_PACKAGE object
get_bsgenome_from_config_fallback <- function() {
  if (exists("get_bsgenome", inherits = TRUE) &&
      is.function(get("get_bsgenome", inherits = TRUE))) {
    return(get("get_bsgenome", inherits = TRUE)())
  }

  if (!exists("BSGENOME_PACKAGE", inherits = TRUE))
    stop("BSGENOME_PACKAGE is not defined in the loaded config.")

  bsgenome_pkg <- get("BSGENOME_PACKAGE", inherits = TRUE)
  if (!requireNamespace(bsgenome_pkg, quietly = TRUE))
    stop(sprintf("Required BSgenome package is not installed: %s", bsgenome_pkg))

  getExportedValue(bsgenome_pkg, bsgenome_pkg)
}

# Convert to a sparse dgCMatrix
ensure_dgCMatrix <- function(matrix_like) {
  if (!inherits(matrix_like, "dgCMatrix")) matrix_like <- as(matrix_like, "dgCMatrix")
  matrix_like
}

# Row and column names of a matrix, padded to a list of two
get_matrix_dimnames_safe <- function(matrix_like) {
  dn <- dimnames(matrix_like)
  if (length(dn) < 2L) {
    length(dn) <- 2L
  }
  dn
}

# Row names, or NULL
get_matrix_rownames_safe <- function(matrix_like) {
  get_matrix_dimnames_safe(matrix_like)[[1]]
}

# Column names, or NULL
get_matrix_colnames_safe <- function(matrix_like) {
  get_matrix_dimnames_safe(matrix_like)[[2]]
}

# Set row names without touching column names
set_matrix_rownames_safe <- function(matrix_like, feature_names) {
  dn <- get_matrix_dimnames_safe(matrix_like)
  dn[[1]] <- feature_names
  dimnames(matrix_like) <- dn
  matrix_like
}

# Set column names without touching row names
set_matrix_colnames_safe <- function(matrix_like, cell_names) {
  dn <- get_matrix_dimnames_safe(matrix_like)
  dn[[2]] <- cell_names
  dimnames(matrix_like) <- dn
  matrix_like
}

# Use the feature range names as row names when the matrix has none, NA or duplicates
ensure_count_matrix_feature_names <- function(counts_matrix,
                                              feature_names,
                                              context_label = "count matrix") {
  counts_matrix <- ensure_dgCMatrix(counts_matrix)
  feature_names <- as.character(feature_names)

  # Stop if the counts do not match the number of ranges
  if (length(feature_names) != nrow(counts_matrix)) {
    stop(sprintf(
      "Cannot assign feature names to %s: matrix has %d rows but feature ranges provide %d names.",
      context_label, nrow(counts_matrix), length(feature_names)
    ))
  }

  current_names <- get_matrix_rownames_safe(counts_matrix)
  if (is.null(current_names) || length(current_names) == 0L ||
      anyNA(current_names) || anyDuplicated(current_names)) {
    counts_matrix <- set_matrix_rownames_safe(counts_matrix, feature_names)
  }

  counts_matrix
}

# Store an assay's counts as a sparse dgCMatrix
ensure_sparse_assay_counts <- function(obj, assay) {
  counts <- SeuratObject::GetAssayData(obj, assay = assay, layer = "counts")
  if (!inherits(counts, "dgCMatrix")) {
    obj <- SeuratObject::SetAssayData(
      obj, assay = assay, layer = "counts", new.data = as(counts, "dgCMatrix")
    )
  }
  obj
}

# ----------------------------------------------------------------------------
# RNA PCA helpers (combined workflow)
# ----------------------------------------------------------------------------
build_rna_pca_fit <- function(obj, pca_dims, nfeatures = 3000L) {
  # Normalize for HVG selection only — prediction values come from raw counts
  # passed through smooth_rna_features()
  Seurat::DefaultAssay(obj) <- "RNA"
  obj               <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj               <- Seurat::FindVariableFeatures(obj, nfeatures = nfeatures, verbose = FALSE)
  # Variable genes of the training cells
  variable_features <- Seurat::VariableFeatures(obj)

  # Log-normalized data of the variable genes; per-gene mean and SD on the sparse matrix
  X        <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "data")[variable_features, , drop = FALSE]
  mu       <- Matrix::rowMeans(X)
  Xsq      <- X
  if (inherits(Xsq, "dgCMatrix")) Xsq@x <- Xsq@x^2 else Xsq <- X^2
  variance <- Matrix::rowMeans(Xsq) - mu^2
  sd       <- sqrt(pmax(1e-8, variance))

  # Scale each gene and run truncated PCA on cells x genes
  Z  <- t((X - mu) / sd)
  pr <- irlba::prcomp_irlba(Z, n = as.integer(pca_dims), center = FALSE, scale. = FALSE)

  # Gene loadings with gene names
  rotation <- pr$rotation
  if (is.null(rownames(rotation))) rownames(rotation) <- variable_features

  # Return what is needed to project the other splits
  list(
    vf           = variable_features,
    mu           = as.numeric(mu),
    names_mu     = names(mu),
    sd           = as.numeric(sd),
    names_sd     = names(sd),
    rotation     = rotation,
    feat_names   = rownames(rotation),
    train_scores = pr$x
  )
}

# Project cells into the training PCA space
project_rna_pca <- function(obj, fit) {
  # Log-normalized data and the training PCA gene names
  X_all      <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "data")
  feat_names <- if (!is.null(fit$feat_names)) fit$feat_names
                else if (!is.null(rownames(fit$rotation))) rownames(fit$rotation)
                else fit$vf

  # Keep the shared genes in training order; stop if too few
  common <- intersect(feat_names, rownames(X_all))
  if (length(common) < max(50L, floor(0.5 * length(feat_names))))
    stop(sprintf("Too few overlapping genes for PCA projection: %d of %d",
                 length(common), length(feat_names)))

  common   <- common[order(match(common, feat_names))]
  rotation <- fit$rotation
  if (is.null(rownames(rotation))) rownames(rotation) <- feat_names

  # Subset data, loadings, means and SDs; a zero or missing SD becomes 1
  X  <- X_all[common, , drop = FALSE]
  R  <- rotation[common, , drop = FALSE]
  mu <- fit$mu;  names(mu) <- fit$names_mu;  mu <- mu[common]
  sd <- fit$sd;  names(sd) <- fit$names_sd;  sd <- sd[common]
  sd[!is.finite(sd) | sd == 0] <- 1

  # Scale with the training values and project onto the training loadings
  as.matrix(t((X - mu) / sd) %*% R)
}

# ----------------------------------------------------------------------------
# Genomic helpers
# ----------------------------------------------------------------------------
# Match chromosome names and keep standard chromosomes shared by genes and features
harmonize_annotation_to_features <- function(gene_annotation, feature_ranges) {
  if (length(feature_ranges) == 0)
    stop("Feature ranges are empty; cannot harmonize gene annotations.")

  GenomeInfoDb::seqlevelsStyle(gene_annotation) <- GenomeInfoDb::seqlevelsStyle(feature_ranges)
  feature_ranges  <- GenomeInfoDb::keepStandardChromosomes(feature_ranges,  pruning.mode = "coarse")
  gene_annotation <- GenomeInfoDb::keepStandardChromosomes(gene_annotation, pruning.mode = "coarse")

  common <- intersect(
    GenomeInfoDb::seqlevels(feature_ranges),
    GenomeInfoDb::seqlevels(gene_annotation)
  )
  feature_ranges  <- GenomeInfoDb::keepSeqlevels(feature_ranges,  common, pruning.mode = "coarse")
  gene_annotation <- GenomeInfoDb::keepSeqlevels(gene_annotation, common, pruning.mode = "coarse")

  list(gene_annotation = gene_annotation, feature_ranges = feature_ranges)
}

# One gene-level range per gene (requires gene_annotation_utils.R)
collapse_gene_annotation <- function(gene_annotation) {
  collapse_to_gene_ranges(gene_annotation)
}

# Feature names as chr:start-end
make_feature_names_from_granges <- function(gr) {
  paste0(as.character(GenomicRanges::seqnames(gr)), ":",
         GenomicRanges::start(gr), "-", GenomicRanges::end(gr))
}

# Range names, or chr:start-end names when they are missing or empty
get_feature_range_names_safe <- function(feature_ranges) {
  feature_names <- names(feature_ranges)
  if (length(feature_names) != length(feature_ranges) ||
      anyNA(feature_names) ||
      any(!nzchar(feature_names))) {
    feature_names <- make_feature_names_from_granges(feature_ranges)
  }
  as.character(feature_names)
}

# TSS-symmetric window: [TSS - window_bp, TSS + window_bp].
# Uses GenomicRanges::promoters() which is strand-aware.
make_tss_windows <- function(gene_annotation_set, window_bp) {
  gene_windows <- GenomicRanges::promoters(
    gene_annotation_set,
    upstream   = as.integer(window_bp),
    downstream = as.integer(window_bp)
  )
  # Name the windows by gene
  gene_windows$gene_name <- gene_annotation_set$gene_name
  names(gene_windows)    <- gene_annotation_set$gene_name
  gene_windows
}

# Fixed bins covering each seed range, aligned to multiples of bin_size_bp, without duplicates
make_global_fixed_bins <- function(seed_ranges, bin_size_bp = 500L) {
  bin_size_bp <- as.integer(bin_size_bp)
  if (length(seed_ranges) == 0) return(seed_ranges)

  bins_list <- vector("list", length(seed_ranges))
  for (i in seq_along(seed_ranges)) {
    # Bin starts from the first to the last aligned bin of this range
    window_start  <- max(1L, as.integer(GenomicRanges::start(seed_ranges)[i]))
    window_end    <- as.integer(GenomicRanges::end(seed_ranges)[i])
    aligned_start <- ((window_start - 1L) %/% bin_size_bp) * bin_size_bp + 1L
    aligned_end   <- (((window_end - 1L) %/% bin_size_bp) + 1L) * bin_size_bp
    bin_starts    <- seq.int(aligned_start, aligned_end - bin_size_bp + 1L, by = bin_size_bp)
    bins_list[[i]] <- GenomicRanges::GRanges(
      seqnames = GenomicRanges::seqnames(seed_ranges)[i],
      ranges   = IRanges::IRanges(start = bin_starts, width = bin_size_bp),
      strand   = "*"
    )
  }

  # Join the bins, name them and drop duplicates
  bins        <- unlist(GenomicRanges::GRangesList(bins_list), use.names = FALSE)
  names(bins) <- make_feature_names_from_granges(bins)
  bins[!duplicated(names(bins))]
}

# Fixed bins tiling each chromosome of the genome
make_genome_fixed_bins <- function(bsgenome,
                                   bin_size_bp = 500L,
                                   standard_only = TRUE) {
  bin_size_bp <- as.integer(bin_size_bp)
  # Chromosomes with a known length; standard ones only by default
  seqinfo_obj <- GenomeInfoDb::seqinfo(bsgenome)
  seq_lengths <- GenomeInfoDb::seqlengths(seqinfo_obj)
  seq_names <- names(seq_lengths)[is.finite(seq_lengths) & seq_lengths > 0]

  if (isTRUE(standard_only)) {
    standard_seq_names <- GenomeInfoDb::standardChromosomes(seqinfo_obj)
    seq_names <- seq_names[seq_names %in% standard_seq_names]
  }

  # Empty result when no chromosome is left
  if (length(seq_names) == 0) {
    empty_ranges <- GenomicRanges::GRanges()
    return(empty_ranges)
  }

  # Bins of each chromosome; the last bin is cut at the chromosome end
  bins_list <- vector("list", length(seq_names))
  for (i in seq_along(seq_names)) {
    seq_name <- seq_names[[i]]
    seq_len <- as.integer(seq_lengths[[seq_name]])
    bin_starts <- seq.int(1L, seq_len, by = bin_size_bp)
    bin_widths <- pmin(bin_size_bp, seq_len - bin_starts + 1L)

    bins_list[[i]] <- GenomicRanges::GRanges(
      seqnames = seq_name,
      ranges = IRanges::IRanges(start = bin_starts, width = bin_widths),
      strand = "*"
    )
  }

  # Join and name the bins
  bins <- unlist(GenomicRanges::GRangesList(bins_list), use.names = FALSE)
  names(bins) <- make_feature_names_from_granges(bins)
  bins
}

# Bins in the TSS windows of the target genes
make_dense_target_gene_bins <- function(gene_annotation,
                                        target_genes,
                                        gene_window_kb = 250L,
                                        bin_size_bp = 500L) {
  # Annotation of the target genes, one range per gene
  gene_annotation_set <- gene_annotation[gene_annotation$gene_name %in% target_genes]
  gene_annotation_set <- collapse_gene_annotation(gene_annotation_set)

  # Empty result when no target has an annotation
  if (length(gene_annotation_set) == 0) {
    empty_ranges <- GenomicRanges::GRanges()
    return(list(
      gene_annotation_set = gene_annotation_set,
      gene_windows = empty_ranges,
      bin_ranges = empty_ranges
    ))
  }

  # TSS windows on standard chromosomes
  gene_windows <- make_tss_windows(
    gene_annotation_set,
    window_bp = as.integer(gene_window_kb) * 1000L
  )
  gene_windows <- GenomeInfoDb::keepStandardChromosomes(
    gene_windows,
    pruning.mode = "coarse"
  )

  # Empty result when no window is left
  if (length(gene_windows) == 0) {
    empty_ranges <- GenomicRanges::GRanges()
    return(list(
      gene_annotation_set = gene_annotation_set[0],
      gene_windows = empty_ranges,
      bin_ranges = empty_ranges
    ))
  }

  # Annotation of the genes that kept a window
  kept_gene_names <- names(gene_windows)
  gene_annotation_set <- gene_annotation_set[
    match(kept_gene_names, gene_annotation_set$gene_name)
  ]
  names(gene_annotation_set) <- gene_annotation_set$gene_name

  # Fixed bins covering the windows
  bin_ranges <- make_global_fixed_bins(gene_windows, bin_size_bp = bin_size_bp)

  list(
    gene_annotation_set = gene_annotation_set,
    gene_windows = gene_windows,
    bin_ranges = bin_ranges
  )
}

# Fragment objects: the given fragment file, else those attached to the ATAC assay
resolve_fragment_objects_for_bins <- function(seurat_obj,
                                              fragment_path      = "",
                                              validate_fragments = TRUE) {
  # Trimmed fragment path, or ""
  fragment_path <- if (is.null(fragment_path) || length(fragment_path) == 0) ""
                   else trimws(as.character(fragment_path[[1]]))

  # Use the given file; stop if missing
  if (nzchar(fragment_path)) {
    fragment_path <- path.expand(fragment_path)
    if (!file.exists(fragment_path))
      stop(sprintf("Configured fragment file not found: %s", fragment_path))
    cat(sprintf("Using fragment file from config: %s\n", fragment_path))
    return(list(Signac::CreateFragmentObject(
      path               = fragment_path,
      cells              = colnames(seurat_obj),
      validate.fragments = validate_fragments
    )))
  }

  # Otherwise use the attached fragments; stop if none
  fragment_objects <- Signac::Fragments(seurat_obj[["ATAC"]])
  if (length(fragment_objects) == 0)
    stop("No fragment objects attached to ATAC assay. Set INPUT_FRAGMENTS or attach during preprocessing.")
  fragment_objects
}

# Count fragments per feature range and cell from the fragment files
count_feature_matrix_from_fragments <- function(fragment_objects, feature_ranges,
                                                 cells, process_n = 2000L, verbose = TRUE) {
  if (length(fragment_objects) == 0)
    stop("No fragment objects are attached to the ATAC assay.")

  # Sparse feature x cell count matrix
  feature_matrix <- Signac::FeatureMatrix(
    fragments = fragment_objects,
    features  = feature_ranges,
    cells     = cells,
    process_n = as.integer(process_n),
    verbose   = verbose
  )
  feature_matrix <- ensure_dgCMatrix(feature_matrix)
  # Name the rows by the feature ranges, or fill in missing names
  feature_names <- get_feature_range_names_safe(feature_ranges)

  if (nrow(feature_matrix) == length(feature_ranges) && length(feature_names) > 0L) {
    feature_matrix <- set_matrix_rownames_safe(feature_matrix, feature_names)
  } else {
    existing_names <- get_matrix_rownames_safe(feature_matrix)
    if (is.null(existing_names) || length(existing_names) == 0L || anyNA(existing_names)) {
      feature_matrix <- set_matrix_rownames_safe(
        feature_matrix,
        feature_names[seq_len(nrow(feature_matrix))]
      )
    }
  }
  feature_matrix
}

# Save the raw bin counts of each split and the bin metadata
save_genome_bin_count_bundle <- function(output_dir, counts_by_split, metadata) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  for (split_name in names(counts_by_split)) {
    saveRDS(
      counts_by_split[[split_name]],
      file.path(output_dir, paste0("raw_counts_", split_name, ".rds"))
    )
  }

  saveRDS(metadata, file.path(output_dir, "genome_bin_metadata.rds"))
}

# Load the raw bin counts of each split and the bin metadata
load_genome_bin_count_bundle <- function(input_dir) {
  counts <- list(
    train = readRDS(file.path(input_dir, "raw_counts_train.rds")),
    validation = readRDS(file.path(input_dir, "raw_counts_validation.rds")),
    test = readRDS(file.path(input_dir, "raw_counts_test.rds"))
  )
  metadata <- readRDS(file.path(input_dir, "genome_bin_metadata.rds"))

  # Name the rows by the saved bin ranges
  feature_names <- NULL
  if (!is.null(metadata$bin_ranges)) {
    feature_names <- get_feature_range_names_safe(metadata$bin_ranges)
  }

  if (!is.null(feature_names) && length(feature_names) > 0L) {
    counts <- lapply(names(counts), function(split_name) {
      counts_matrix <- ensure_count_matrix_feature_names(
        counts[[split_name]],
        feature_names,
        context_label = sprintf("loaded genome-wide bin counts (%s)", split_name)
      )
      set_matrix_rownames_safe(counts_matrix, feature_names)
    })
    names(counts) <- c("train", "validation", "test")
  }

  # Return the counts and metadata
  list(
    counts = counts,
    metadata = metadata
  )
}

# Genome information for a chromatin assay: the ranges' seqinfo if it has lengths, else the given genome, else NULL
resolve_chromatin_assay_genome <- function(feature_ranges, genome = NULL) {
  feature_seqinfo <- tryCatch(GenomeInfoDb::seqinfo(feature_ranges), error = function(e) NULL)
  if (!is.null(feature_seqinfo) && length(feature_seqinfo) > 0L) {
    seqlens <- GenomeInfoDb::seqlengths(feature_seqinfo)
    if (any(is.finite(seqlens) & seqlens > 0)) {
      return(feature_seqinfo)
    }
  }

  if (inherits(genome, "Seqinfo")) {
    return(genome)
  }

  if (inherits(genome, "BSgenome")) {
    return(GenomeInfoDb::seqinfo(genome))
  }

  NULL
}

# Order the feature ranges as the count rows; stop if they cannot be matched
align_feature_ranges_to_counts <- function(counts_matrix, feature_ranges,
                                            context_label = "training bin counts") {
  counts_matrix <- ensure_dgCMatrix(counts_matrix)
  feature_names <- get_feature_range_names_safe(feature_ranges)
  if (is.null(feature_names) || anyNA(feature_names))
    stop("Feature ranges must be named for alignment.")

  # Name the count rows if needed
  counts_matrix <- ensure_count_matrix_feature_names(
    counts_matrix,
    feature_names,
    context_label = context_label
  )
  # Ranges in the order of the count rows
  count_row_names <- get_matrix_rownames_safe(counts_matrix)
  match_idx <- match(count_row_names, feature_names)
  if (!anyNA(match_idx)) {
    aligned_ranges        <- feature_ranges[match_idx]
    names(aligned_ranges) <- count_row_names
    return(list(counts_matrix = counts_matrix, feature_ranges = aligned_ranges))
  }

  # Same number of rows: use the range names as row names
  if (nrow(counts_matrix) == length(feature_ranges)) {
    counts_matrix <- set_matrix_rownames_safe(counts_matrix, feature_names)
    return(list(counts_matrix = counts_matrix, feature_ranges = feature_ranges))
  }

  stop(sprintf("Could not align %s to the provided feature ranges.", context_label))
}

# Map feature IDs (assay names, or canonical names) to the canonical range names; stop if any is unmatched
map_feature_ids_to_canonical <- function(feature_ids,
                                         assay_feature_names,
                                         canonical_feature_names,
                                         context_label = "features") {
  feature_ids <- as.character(feature_ids)
  assay_feature_names <- as.character(assay_feature_names)
  canonical_feature_names <- as.character(canonical_feature_names)

  # Stop if the two name lists differ in length
  if (length(assay_feature_names) != length(canonical_feature_names)) {
    stop(sprintf(
      "Cannot map %s: assay feature names (%d) and canonical names (%d) differ in length.",
      context_label, length(assay_feature_names), length(canonical_feature_names)
    ))
  }

  # Match by assay name first, then by canonical name
  resolved_idx <- match(feature_ids, assay_feature_names)

  unresolved <- is.na(resolved_idx)
  if (any(unresolved)) {
    direct_idx <- match(feature_ids[unresolved], canonical_feature_names)
    resolved_idx[unresolved] <- direct_idx
  }

  if (anyNA(resolved_idx)) {
    missing_ids <- unique(feature_ids[is.na(resolved_idx)])
    stop(sprintf(
      "Could not align %s to canonical feature names. Example unresolved IDs: %s",
      context_label,
      paste(head(missing_ids, 5), collapse = ", ")
    ))
  }

  canonical_feature_names[resolved_idx]
}

# Top accessible bins on the training counts, as canonical bin names
select_variable_bins_from_counts <- function(counts_train, feature_ranges,
                                              genome = NULL, min_cutoff = "q5") {
  # Line up counts and ranges
  aligned <- align_feature_ranges_to_counts(counts_train, feature_ranges,
                                            "training bin counts")
  counts_train   <- aligned$counts_matrix
  feature_ranges <- aligned$feature_ranges
  chromatin_genome <- resolve_chromatin_assay_genome(feature_ranges, genome)

  # Temporary chromatin assay and Seurat object
  chrom_assay <- Signac::CreateChromatinAssay(
    counts = counts_train, ranges = feature_ranges, genome = chromatin_genome,
    min.cells = 0, min.features = 0, validate.fragments = FALSE
  )
  seurat_obj <- Seurat::CreateSeuratObject(counts = chrom_assay, assay = "ATAC")
  Seurat::DefaultAssay(seurat_obj) <- "ATAC"
  # Top features at min_cutoff; retry with q0 if none pass
  seurat_obj <- Signac::FindTopFeatures(seurat_obj, assay = "ATAC",
                                         min.cutoff = min_cutoff, verbose = FALSE)

  variable_features <- Seurat::VariableFeatures(seurat_obj)
  if (length(variable_features) == 0 && !identical(min_cutoff, "q0")) {
    seurat_obj <- Signac::FindTopFeatures(seurat_obj, assay = "ATAC",
                                           min.cutoff = "q0", verbose = FALSE)
    variable_features <- Seurat::VariableFeatures(seurat_obj)
  }

  # Empty result when still none pass
  if (length(variable_features) == 0) {
    return(variable_features)
  }

  # Translate the assay feature names back to the bin names
  assay_feature_names <- get_matrix_rownames_safe(SeuratObject::GetAssayData(
    seurat_obj, assay = "ATAC", layer = "counts"
  ))

  unique(map_feature_ids_to_canonical(
    feature_ids = variable_features,
    assay_feature_names = assay_feature_names,
    canonical_feature_names = get_feature_range_names_safe(feature_ranges),
    context_label = "selected variable bins"
  ))
}

# ----------------------------------------------------------------------------
# Bin-native LSI helpers
# TF-IDF is used HERE for the SVD only — NOT for prediction feature values.
# ----------------------------------------------------------------------------
# Fit TF-IDF + LSI on the training bin counts and drop component 1
build_bin_lsi_fit <- function(counts_train, feature_ranges,
                               ncomp = 30L, min_cutoff = "q0", genome = NULL) {
  # Line up counts and ranges
  aligned <- align_feature_ranges_to_counts(counts_train, feature_ranges,
                                            "training bin counts")
  counts_train   <- aligned$counts_matrix
  feature_ranges <- aligned$feature_ranges
  chromatin_genome <- resolve_chromatin_assay_genome(feature_ranges, genome)

  # Temporary chromatin assay and Seurat object, then TF-IDF
  chrom_assay <- Signac::CreateChromatinAssay(
    counts = counts_train, ranges = feature_ranges, genome = chromatin_genome,
    min.cells = 0, min.features = 0, validate.fragments = FALSE
  )
  seurat_obj <- Seurat::CreateSeuratObject(counts = chrom_assay, assay = "ATAC")
  Seurat::DefaultAssay(seurat_obj) <- "ATAC"
  seurat_obj <- Signac::FindTopFeatures(seurat_obj, assay = "ATAC",
                                         min.cutoff = min_cutoff, verbose = FALSE)
  seurat_obj <- Signac::RunTFIDF(seurat_obj, verbose = FALSE)

  # Number of components, capped by the numbers of cells and bins
  max_components <- min(
    as.integer(ncomp),
    max(2L, ncol(counts_train) - 1L),
    max(2L, nrow(counts_train) - 1L)
  )
  if (max_components < 2L)
    stop("Too few cells or bins to build an LSI model from the binned ATAC matrix.")

  # Truncated SVD
  seurat_obj <- Signac::RunSVD(seurat_obj, n = max_components, verbose = FALSE)

  # Cell scores and bin loadings; stop if fewer than 2 components
  lsi_coords_full       <- Seurat::Embeddings(seurat_obj, "lsi")
  feature_loadings_full <- Seurat::Loadings(seurat_obj[["lsi"]])

  if (ncol(lsi_coords_full) < 2L || ncol(feature_loadings_full) < 2L)
    stop("LSI returned fewer than 2 components; cannot drop depth-associated first component.")

  # Drop component 1
  lsi_coords       <- lsi_coords_full[, -1, drop = FALSE]
  feature_loadings <- feature_loadings_full[, -1, drop = FALSE]
  rownames(lsi_coords) <- get_matrix_colnames_safe(counts_train)

  # Bin names of the loadings
  assay_feature_names <- get_matrix_rownames_safe(SeuratObject::GetAssayData(
    seurat_obj, assay = "ATAC", layer = "counts"
  ))
  used_feature_names <- map_feature_ids_to_canonical(
    feature_ids = rownames(feature_loadings),
    assay_feature_names = assay_feature_names,
    canonical_feature_names = get_feature_range_names_safe(feature_ranges),
    context_label = "LSI loading features"
  )
  rownames(feature_loadings) <- used_feature_names

  # Ranges of the bins used by the LSI
  used_match_idx <- match(used_feature_names, get_feature_range_names_safe(feature_ranges))
  if (anyNA(used_match_idx))
    stop("Could not align LSI loading features to bin genomic ranges.")
  used_feature_ranges        <- feature_ranges[used_match_idx]
  names(used_feature_ranges) <- used_feature_names

  # Training quantities for projecting new cells (requires atac_lsi_utils.R), verified on the training cells
  counts_train_named <- counts_train
  rownames(counts_train_named) <- get_matrix_rownames_safe(counts_train)
  colnames(counts_train_named) <- get_matrix_colnames_safe(counts_train)
  projection <- get_lsi_projection_params(counts_train_named, seurat_obj[["lsi"]],
                                          feature_names = used_feature_names)
  train_embeddings_full <- lsi_coords_full
  rownames(train_embeddings_full) <- colnames(counts_train_named)
  check_lsi_projection(counts_train_named, projection, train_embeddings_full)

  # Return the fit
  list(
    feature_loadings = feature_loadings,
    train_scores     = lsi_coords,
    projection       = projection,
    feature_names    = used_feature_names,
    feature_ranges   = used_feature_ranges,
    n_components     = ncol(lsi_coords)
  )
}

project_bin_lsi_from_counts <- function(counts_split, train_fit) {
  # Sparse counts with names set
  counts_split <- ensure_dgCMatrix(counts_split)
  rownames(counts_split) <- get_matrix_rownames_safe(counts_split)
  colnames(counts_split) <- get_matrix_colnames_safe(counts_split)

  # Project with the training TF-IDF, SVD, and scaling; drop component 1
  emb <- project_lsi(counts_split, train_fit$projection)[, -1, drop = FALSE]
  rownames(emb) <- colnames(counts_split)
  emb
}

# ----------------------------------------------------------------------------
# z-score helpers
# ----------------------------------------------------------------------------
# Column means and SDs; a near-zero SD becomes 1
z_fit_cols <- function(M) {
  mu <- colMeans(M)
  sd <- apply(M, 2, stats::sd)
  sd[!is.finite(sd) | sd < 1e-8] <- 1
  list(mu = mu, sd = sd)
}

# Z-score each column with the given means and SDs
z_apply_cols <- function(M, mu, sd) {
  sweep(sweep(M, 2, mu, "-"), 2, sd, "/")
}

# ----------------------------------------------------------------------------
# kNN smoothing matrix
# ----------------------------------------------------------------------------
build_knn_smooth <- function(scores, cell_names, k_smooth = 20L, seed = 1L) {
  # Neighbors per cell excluding itself, capped by the number of cells
  set.seed(as.integer(seed))
  n_cells     <- nrow(scores)
  k_use       <- max(1L, min(as.integer(k_smooth) - 1L, n_cells - 1L))

  # With one cell, return the identity matrix
  if (n_cells <= 1L) {
    return(Matrix::sparseMatrix(
      i = 1L, j = 1L, x = 1,
      dims = c(n_cells, n_cells),
      dimnames = list(cell_names, cell_names)
    ))
  }

  # Each cell's nearest neighbors (the cell itself comes first)
  nn          <- RANN::nn2(data = scores, query = scores, k = k_use + 1L, searchtype = "standard")
  idx         <- nn$nn.idx
  total_k_eff <- k_use + 1L
  weight      <- 1 / total_k_eff

  # Sparse cell x cell matrix; column j averages the neighborhood of cell j with weight 1/(k+1)
  Matrix::sparseMatrix(
    i        = as.vector(t(idx)),
    j        = rep(seq_len(n_cells), each = total_k_eff),
    x        = rep(weight, total_k_eff * n_cells),
    dims     = c(n_cells, n_cells),
    dimnames = list(cell_names, cell_names)
  )
}

# ----------------------------------------------------------------------------
# ATAC smoothing: raw counts → kNN smooth → CPM → log1p
# Matches the ATAC branch of smooth_expression() in the peak script exactly.
# TF-IDF is NOT applied here — only used inside build_bin_lsi_fit() for SVD.
# ----------------------------------------------------------------------------
smooth_atac_features <- function(feature_counts, A_smooth,
                                 chunk_rows = 100000L,
                                 keep_counts = TRUE) {
  # Order the count columns and the smoothing matrix by cell
  feature_counts <- ensure_dgCMatrix(feature_counts)

  if (!identical(colnames(feature_counts), colnames(A_smooth)))
    feature_counts <- feature_counts[, colnames(A_smooth), drop = FALSE]
  if (!identical(rownames(A_smooth), colnames(A_smooth)))
    A_smooth <- A_smooth[colnames(A_smooth), colnames(A_smooth)]

  # Chunk size; all rows when unset
  chunk_rows <- as.integer(chunk_rows)
  if (!is.finite(chunk_rows) || chunk_rows <= 0L) chunk_rows <- nrow(feature_counts)

  # One chunk: smooth, library sizes, CPM and log1p
  if (nrow(feature_counts) <= chunk_rows) {
    smoothed_counts         <- feature_counts %*% A_smooth
    smoothed_lib            <- Matrix::colSums(smoothed_counts)
    smoothed_lib[smoothed_lib == 0] <- 1
    names(smoothed_lib)     <- colnames(A_smooth)
    smoothed_cpm            <- smoothed_counts %*% Matrix::Diagonal(x = 1e6 / smoothed_lib)
    smoothed_log1p          <- log1p(smoothed_cpm)
    colnames(smoothed_log1p) <- colnames(A_smooth)

    return(list(
      atac_log1p  = smoothed_log1p,
      atac_lib    = smoothed_lib,
      atac_counts = if (isTRUE(keep_counts)) smoothed_counts else NULL
    ))
  }

  # Row ranges of the chunks
  n_features <- nrow(feature_counts)
  starts     <- seq.int(1L, n_features, by = chunk_rows)
  ends       <- pmin(starts + chunk_rows - 1L, n_features)
  n_chunks   <- length(starts)

  message(sprintf(
    "Smoothing ATAC features in %d chunks of up to %d rows.",
    n_chunks, chunk_rows
  ))

  # First pass: smooth each chunk and add up the library sizes
  smoothed_lib <- numeric(ncol(feature_counts))
  smoothed_chunks <- if (isTRUE(keep_counts)) vector("list", n_chunks) else NULL

  for (chunk_idx in seq_len(n_chunks)) {
    rows <- starts[[chunk_idx]]:ends[[chunk_idx]]
    smoothed_chunk <- feature_counts[rows, , drop = FALSE] %*% A_smooth
    smoothed_lib <- smoothed_lib + Matrix::colSums(smoothed_chunk)
    if (isTRUE(keep_counts)) smoothed_chunks[[chunk_idx]] <- smoothed_chunk
  }

  # Library scaling to CPM
  smoothed_lib[smoothed_lib == 0] <- 1
  names(smoothed_lib) <- colnames(A_smooth)
  scale_diag                <- Matrix::Diagonal(x = 1e6 / smoothed_lib)
  log_chunks                <- vector("list", n_chunks)

  # Second pass: CPM and log1p of each chunk
  for (chunk_idx in seq_len(n_chunks)) {
    rows <- starts[[chunk_idx]]:ends[[chunk_idx]]
    smoothed_chunk <- if (isTRUE(keep_counts)) {
      smoothed_chunks[[chunk_idx]]
    } else {
      feature_counts[rows, , drop = FALSE] %*% A_smooth
    }
    log_chunks[[chunk_idx]] <- log1p(smoothed_chunk %*% scale_diag)
  }

  # Join the chunks
  smoothed_log1p <- do.call(rbind, log_chunks)
  colnames(smoothed_log1p) <- colnames(A_smooth)
  smoothed_counts <- if (isTRUE(keep_counts)) do.call(rbind, smoothed_chunks) else NULL

  # Return log1p values, library sizes and, if kept, smoothed counts
  list(
    atac_log1p  = smoothed_log1p,
    atac_lib    = smoothed_lib,
    atac_counts = smoothed_counts
  )
}

# Library sizes of the smoothed counts of all bins, computed in chunks
smooth_atac_library <- function(feature_counts, A_smooth,
                                chunk_rows = 100000L) {
  # Order the count columns and the smoothing matrix by cell
  feature_counts <- ensure_dgCMatrix(feature_counts)

  if (!identical(colnames(feature_counts), colnames(A_smooth)))
    feature_counts <- feature_counts[, colnames(A_smooth), drop = FALSE]
  if (!identical(rownames(A_smooth), colnames(A_smooth)))
    A_smooth <- A_smooth[colnames(A_smooth), colnames(A_smooth)]

  # Chunk size and row ranges of the chunks
  chunk_rows <- as.integer(chunk_rows)
  if (!is.finite(chunk_rows) || chunk_rows <= 0L) chunk_rows <- nrow(feature_counts)

  n_features <- nrow(feature_counts)
  starts     <- seq.int(1L, n_features, by = chunk_rows)
  ends       <- pmin(starts + chunk_rows - 1L, n_features)
  n_chunks   <- length(starts)

  message(sprintf(
    "Computing genome-wide ATAC smoothed library in %d chunks of up to %d rows.",
    n_chunks, chunk_rows
  ))

  # Add up the column sums of each smoothed chunk
  smoothed_lib <- numeric(ncol(feature_counts))
  for (chunk_idx in seq_len(n_chunks)) {
    rows <- starts[[chunk_idx]]:ends[[chunk_idx]]
    smoothed_chunk <- feature_counts[rows, , drop = FALSE] %*% A_smooth
    smoothed_lib <- smoothed_lib + Matrix::colSums(smoothed_chunk)
  }

  # A zero library becomes 1
  smoothed_lib[smoothed_lib == 0] <- 1
  names(smoothed_lib) <- colnames(A_smooth)
  smoothed_lib
}

# Smooth only the given bins, using library sizes from all bins
smooth_selected_atac_features <- function(feature_counts, A_smooth,
                                          smoothed_lib,
                                          keep_counts = FALSE) {
  # Order the count columns and the smoothing matrix by cell
  feature_counts <- ensure_dgCMatrix(feature_counts)

  if (!identical(colnames(feature_counts), colnames(A_smooth)))
    feature_counts <- feature_counts[, colnames(A_smooth), drop = FALSE]
  if (!identical(rownames(A_smooth), colnames(A_smooth)))
    A_smooth <- A_smooth[colnames(A_smooth), colnames(A_smooth)]

  # Library sizes in cell order; a zero or missing value becomes 1
  if (!is.null(names(smoothed_lib))) {
    smoothed_lib <- smoothed_lib[colnames(A_smooth)]
  }
  if (length(smoothed_lib) != ncol(A_smooth)) {
    stop("smoothed_lib length must match the number of columns in A_smooth.")
  }
  smoothed_lib <- as.numeric(smoothed_lib)
  smoothed_lib[!is.finite(smoothed_lib) | smoothed_lib == 0] <- 1

  # Smooth, CPM with the given library sizes, and log1p
  smoothed_counts          <- feature_counts %*% A_smooth
  smoothed_cpm             <- smoothed_counts %*% Matrix::Diagonal(x = 1e6 / smoothed_lib)
  smoothed_log1p           <- log1p(smoothed_cpm)
  rownames(smoothed_log1p) <- rownames(feature_counts)
  colnames(smoothed_log1p) <- colnames(A_smooth)

  # Return log1p values, library sizes and, if asked, smoothed counts
  list(
    atac_log1p  = smoothed_log1p,
    atac_lib    = smoothed_lib,
    atac_counts = if (isTRUE(keep_counts)) smoothed_counts else NULL
  )
}

# ----------------------------------------------------------------------------
# RNA smoothing: raw counts → kNN smooth → CPM → log1p
# Mirrors smooth_atac_features() exactly — same pipeline for RNA.
# This matches the RNA branch of smooth_expression() in the peak script.
# ----------------------------------------------------------------------------
smooth_rna_features <- function(rna_counts, A_smooth) {
  # Order the count columns and the smoothing matrix by cell
  rna_counts <- ensure_dgCMatrix(rna_counts)

  if (!identical(colnames(rna_counts), colnames(A_smooth)))
    rna_counts <- rna_counts[, colnames(A_smooth), drop = FALSE]
  if (!identical(rownames(A_smooth), colnames(A_smooth)))
    A_smooth <- A_smooth[colnames(A_smooth), colnames(A_smooth)]

  # Smooth, library sizes, CPM and log1p
  smoothed_counts           <- rna_counts %*% A_smooth
  smoothed_lib              <- Matrix::colSums(smoothed_counts)
  smoothed_lib[smoothed_lib == 0] <- 1
  smoothed_cpm              <- t(t(smoothed_counts) / smoothed_lib) * 1e6
  smoothed_log1p            <- log1p(smoothed_cpm)
  colnames(smoothed_log1p)  <- colnames(A_smooth)

  # Return log1p values and library sizes
  list(
    rna_log1p = smoothed_log1p,
    rna_lib   = smoothed_lib
  )
}

# ----------------------------------------------------------------------------
# Gene-to-bin mapping
# ----------------------------------------------------------------------------
# Bins of each target gene: bins whose center lies in the gene's TSS window
build_gene_to_feature_names <- function(feature_ranges, gene_annotation,
                                         target_genes, gene_window_kb) {
  # Annotation of the target genes, one range per gene
  gene_annotation_set <- gene_annotation[gene_annotation$gene_name %in% target_genes]
  gene_annotation_set <- collapse_gene_annotation(gene_annotation_set)

  # Empty result when no target has an annotation
  if (length(gene_annotation_set) == 0) {
    return(list(
      gene_annotation_set   = gene_annotation_set,
      gene_windows          = gene_annotation_set,
      gene_to_feature_names = list()
    ))
  }

  # TSS windows of the genes
  gene_windows <- make_tss_windows(gene_annotation_set, as.integer(gene_window_kb) * 1000L)

  # 1 bp range at the center of each bin
  feature_centers <- feature_ranges
  center_start    <- floor(
    (GenomicRanges::start(feature_ranges) + GenomicRanges::end(feature_ranges)) / 2
  )
  GenomicRanges::ranges(feature_centers) <- IRanges::IRanges(start = center_start, width = 1L)

  # Bin names per gene window
  hits <- GenomicRanges::findOverlaps(feature_centers, gene_windows, ignore.strand = TRUE)
  feature_names <- get_feature_range_names_safe(feature_ranges)
  gene_to_feature_names <- split(
    feature_names[S4Vectors::queryHits(hits)],
    names(gene_windows)[S4Vectors::subjectHits(hits)]
  )

  # Return the annotation, windows and bin lists
  list(
    gene_annotation_set   = gene_annotation_set,
    gene_windows          = gene_windows,
    gene_to_feature_names = gene_to_feature_names
  )
}


# ----------------------------------------------------------------------------
# Target-gene and bin-feature metadata for PyTorch exports
# ----------------------------------------------------------------------------
# Target gene coordinates, TSS and window, for the exports
build_target_gene_metadata_from_mapping <- function(gene_name,
                                                    gene_annotation_set,
                                                    gene_windows,
                                                    gene_window_kb) {
  # NA fields when the gene has no annotation
  gene_idx <- match(gene_name, gene_annotation_set$gene_name)
  if (is.na(gene_idx)) {
    warning(sprintf("No target gene annotation row found for %s", gene_name))
    return(list(
      target_gene = gene_name,
      target_chr = NA_character_,
      target_start = NA_real_,
      target_end = NA_real_,
      target_strand = NA_character_,
      target_tss = NA_real_,
      gene_window_start = NA_real_,
      gene_window_end = NA_real_,
      gene_window_kb = gene_window_kb
    ))
  }

  # Gene range and its window
  gene_row <- gene_annotation_set[gene_idx]
  window_idx <- match(gene_name, names(gene_windows))
  gene_window <- if (!is.na(window_idx)) gene_windows[window_idx] else gene_windows[0]

  # TSS from the strand
  target_strand <- as.character(GenomicRanges::strand(gene_row))[1]
  target_tss <- if (identical(target_strand, "-")) {
    GenomicRanges::end(gene_row)[1]
  } else {
    GenomicRanges::start(gene_row)[1]
  }

  # Return the target metadata
  list(
    target_gene = gene_name,
    target_chr = as.character(GenomicRanges::seqnames(gene_row))[1],
    target_start = as.numeric(GenomicRanges::start(gene_row)[1]),
    target_end = as.numeric(GenomicRanges::end(gene_row)[1]),
    target_strand = target_strand,
    target_tss = as.numeric(target_tss),
    gene_window_start = if (length(gene_window) > 0) as.numeric(GenomicRanges::start(gene_window)[1]) else NA_real_,
    gene_window_end = if (length(gene_window) > 0) as.numeric(GenomicRanges::end(gene_window)[1]) else NA_real_,
    gene_window_kb = gene_window_kb
  )
}

# One field of the target metadata, or the default when missing
get_target_metadata_field <- function(target_metadata, name, default = NA) {
  if (is.null(target_metadata) || is.null(target_metadata[[name]])) return(default)
  value <- target_metadata[[name]]
  if (length(value) == 0L) return(default)
  value[[1L]]
}

# Per-bin metadata for the exports: coordinates, target and distance to the TSS
build_atac_bin_feature_metadata <- function(exported_feature_names,
                                            original_bin_names,
                                            feature_ranges,
                                            target_metadata) {
  if (length(exported_feature_names) != length(original_bin_names)) {
    stop("exported_feature_names and original_bin_names must have the same length", call. = FALSE)
  }

  # Bin ranges and midpoints
  bin_gr <- feature_ranges[original_bin_names]
  midpoint <- (GenomicRanges::start(bin_gr) + GenomicRanges::end(bin_gr)) / 2

  # Target fields
  target_gene <- as.character(get_target_metadata_field(target_metadata, "target_gene", NA_character_))
  target_chr <- as.character(get_target_metadata_field(target_metadata, "target_chr", NA_character_))
  target_strand <- as.character(get_target_metadata_field(target_metadata, "target_strand", NA_character_))
  target_tss <- suppressWarnings(as.numeric(get_target_metadata_field(target_metadata, "target_tss", NA_real_)))
  target_start <- suppressWarnings(as.numeric(get_target_metadata_field(target_metadata, "target_start", NA_real_)))
  target_end <- suppressWarnings(as.numeric(get_target_metadata_field(target_metadata, "target_end", NA_real_)))
  window_start <- suppressWarnings(as.numeric(get_target_metadata_field(target_metadata, "gene_window_start", NA_real_)))
  window_end <- suppressWarnings(as.numeric(get_target_metadata_field(target_metadata, "gene_window_end", NA_real_)))
  window_kb <- suppressWarnings(as.numeric(get_target_metadata_field(target_metadata, "gene_window_kb", NA_real_)))

  # Distance of each bin midpoint to the TSS on the same chromosome
  feature_chr <- as.character(GenomicRanges::seqnames(bin_gr))
  distance <- rep(NA_real_, length(original_bin_names))
  same_chr <- !is.na(feature_chr) & !is.na(target_chr) & feature_chr == target_chr
  has_tss <- is.finite(target_tss)
  idx <- same_chr & has_tss
  distance[idx] <- midpoint[idx] - target_tss

  # Distance signed by strand: negative is upstream
  strand_aware_distance <- distance
  if (identical(target_strand, "-")) {
    strand_aware_distance[idx] <- -distance[idx]
  }

  # One row per bin
  data.frame(
    Feature = exported_feature_names,
    Feature_Type = "bin",
    ATAC_Feature_Type = "bin",
    Original_Feature = original_bin_names,
    Chr = feature_chr,
    Start = as.numeric(GenomicRanges::start(bin_gr)),
    End = as.numeric(GenomicRanges::end(bin_gr)),
    Midpoint = as.numeric(midpoint),
    Target_Gene = target_gene,
    Target_Chr = target_chr,
    Target_Start = target_start,
    Target_End = target_end,
    Target_Strand = target_strand,
    Target_TSS = target_tss,
    Gene_Window_Start = window_start,
    Gene_Window_End = window_end,
    Gene_Window_KB = window_kb,
    Distance_To_TSS = distance,
    Abs_Distance_To_TSS = abs(distance),
    Strand_Aware_Distance_To_TSS = strand_aware_distance,
    stringsAsFactors = FALSE
  )
}

# Cells x bins matrix of the stored log1p ATAC values; NULL if none
extract_feature_matrix_by_name <- function(feature_names, split_bundle) {
  available <- intersect(feature_names, rownames(split_bundle$atac_log1p))
  if (length(available) == 0) return(NULL)
  mat <- t(split_bundle$atac_log1p[available, , drop = FALSE])
  colnames(mat) <- available
  mat
}

# Smoothed RNA of a gene in the split's cell order; NULL if absent
extract_gene_expression_from_split <- function(gene_name, split_bundle) {
  if (is.null(split_bundle$rna_log1p)) return(NULL)
  if (!gene_name %in% rownames(split_bundle$rna_log1p)) return(NULL)
  as.numeric(split_bundle$rna_log1p[gene_name, split_bundle$cells, drop = TRUE])
}

# Read the smoothed state of each split and the bin metadata
load_bin_metacell_bundle <- function(input_dir) {
  list(
    train      = readRDS(file.path(input_dir, "smoothed_train.rds")),
    validation = readRDS(file.path(input_dir, "smoothed_validation.rds")),
    test       = readRDS(file.path(input_dir, "smoothed_test.rds")),
    metadata   = readRDS(file.path(input_dir, "bin_metadata.rds"))
  )
}

# ----------------------------------------------------------------------------
# Per-tile min-max scaling
# Fit on training cells only; apply same rule to val/test (no leakage).
# ----------------------------------------------------------------------------
# Min-max scale each bin with the training min and max; a zero range becomes 1
fit_minmax_from_train <- function(train_mat, val_mat, test_mat) {
  tile_min <- apply(train_mat, 2, min)
  tile_max <- apply(train_mat, 2, max)
  denom    <- tile_max - tile_min
  denom[denom == 0] <- 1

  # Apply the training scaling to a matrix
  scale_fn <- function(mat) {
    sweep(sweep(mat, 2, tile_min, "-"), 2, denom, "/")
  }

  # Return the scaled splits and the training min and max
  list(
    train_scaled = scale_fn(train_mat),
    val_scaled   = scale_fn(val_mat),
    test_scaled  = scale_fn(test_mat),
    tile_min     = tile_min,
    tile_max     = tile_max
  )
}

# ----------------------------------------------------------------------------
# Positional label assignment relative to TSS
#
# L<n> = n-th bin upstream   of TSS (5' / upstream,   strand-aware)
# R<n> = n-th bin downstream of TSS (3' / downstream, strand-aware)
#
# Returns named character vector: original_bin_name → positional_label.
# Bins on a different chromosome keep their original name as fallback.
# ----------------------------------------------------------------------------
assign_tss_relative_labels <- function(bin_names,
                                        gene_name,
                                        gene_annotation,
                                        feature_ranges,
                                        bin_size_bp = 500L) {
  # Bin size as integer
  bin_size_bp <- as.integer(bin_size_bp)

  # One range for the gene; keep the bin names when absent, the first range when several
  gene_row <- gene_annotation[gene_annotation$gene_name == gene_name]
  gene_row <- collapse_gene_annotation(gene_row)
  if (length(gene_row) == 0) {
    warning(sprintf(
      "assign_tss_relative_labels: '%s' not found in annotation; original bin names retained.",
      gene_name
    ))
    return(setNames(bin_names, bin_names))
  }
  if (length(gene_row) > 1) {
    warning(sprintf(
      "assign_tss_relative_labels: '%s' has %d annotation rows after collapsing; using the first.",
      gene_name, length(gene_row)
    ))
    gene_row <- gene_row[1]
  }

  # Strand, chromosome and TSS of the gene
  gene_strand <- as.character(BiocGenerics::strand(gene_row))[1]
  gene_chr    <- as.character(GenomicRanges::seqnames(gene_row))[1]
  tss_pos     <- if (identical(gene_strand, "-")) GenomicRanges::end(gene_row)[1]
                 else                             GenomicRanges::start(gene_row)[1]

  # Chromosome and midpoint of each bin
  bin_gr  <- feature_ranges[bin_names]
  bin_chr <- as.character(GenomicRanges::seqnames(bin_gr))
  bin_mid <- floor(
    (GenomicRanges::start(bin_gr) + GenomicRanges::end(bin_gr)) / 2
  )

  # Bins on another chromosome keep their names
  labels <- bin_names

  # Label each bin by its strand-aware distance to the TSS
  for (i in seq_along(bin_names)) {
    if (bin_chr[i] != gene_chr) next

    dist <- bin_mid[i] - tss_pos
    if (identical(gene_strand, "-")) dist <- -dist

    bin_index <- as.integer(abs(dist) %/% bin_size_bp) + 1L
    labels[i] <- if (dist < 0) paste0("L", bin_index)
                 else          paste0("R", bin_index)
  }

  # Return the labels named by bin
  setNames(labels, bin_names)
}
