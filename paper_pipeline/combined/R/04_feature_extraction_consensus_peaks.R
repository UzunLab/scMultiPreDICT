#!/usr/bin/env Rscript
# ============================================================================
# Step 04: Consensus-Peak Feature Extraction
# ============================================================================
# This variant of step 04 keeps the standard combined-pipeline feature contract
# but replaces per-dataset ATAC peaks with a shared consensus peak set provided
# in BED format. The output layout matches step 04 exactly:
#   OUTPUT_FEATURES_DIR/<feature_arm>/<gene_set>/gene_specific_features.rds
# so the standard step 05/06 scripts and the cross-dataset step 05a/06a scripts
# can consume the extracted features without any special-case loaders.
#
# Relative to the original step 04, the only conceptual change is the ATAC side:
#   1. load a shared consensus peak BED file
#   2. aggregate original ATAC peaks into those consensus intervals
#   3. select variable consensus peaks from the source training cells only
#   4. extract consensus-peak + RNA-HVG features per target gene
# ============================================================================

# Folder of this script (run with Rscript)
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep('^--file=', args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub('^--file=', '', file_arg[[1L]]), mustWork = FALSE)))
  }
  '.'
}

script_dir <- get_script_dir()

# Config: SCMULTIPREDICT_CONFIG, otherwise config_template.R next to this script
env_config <- Sys.getenv('SCMULTIPREDICT_CONFIG', unset = '')
if (nzchar(env_config)) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, 'config_template.R')
  if (!file.exists(config_path)) {
    config_path <- 'config_template.R'
  }
}

if (!file.exists(config_path)) {
  stop('Configuration file not found: ', config_path,
       '
  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R')
}

cat('Loading configuration from:', config_path, '
')
source(config_path)

# Consensus peak BED from the config; error if not set or missing
if (!exists('CONSENSUS_PEAKS_BED', inherits = TRUE) || !nzchar(as.character(CONSENSUS_PEAKS_BED))) {
  stop('CONSENSUS_PEAKS_BED is required for consensus-peak feature extraction.')
}
CONSENSUS_PEAKS_BED <- path.expand(as.character(CONSENSUS_PEAKS_BED))
if (!file.exists(CONSENSUS_PEAKS_BED)) {
  stop('Consensus peaks BED not found: ', CONSENSUS_PEAKS_BED)
}

# Metacell folder to read (COMBINED_FEATURES_INPUT_DIR, default OUTPUT_METACELLS_DIR)
if (!exists('COMBINED_FEATURES_INPUT_DIR', inherits = TRUE) && exists('OUTPUT_METACELLS_DIR', inherits = TRUE)) {
  COMBINED_FEATURES_INPUT_DIR <- OUTPUT_METACELLS_DIR
}
COMBINED_FEATURES_INPUT_DIR <- path.expand(COMBINED_FEATURES_INPUT_DIR)

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(Matrix)
})

# Gene-range helpers; genome annotation packages
source(file.path(REPO_DIR, 'shared', 'R', 'gene_annotation_utils.R'))

load_annotation_packages()

# Feature folder label (default peak_consensus)
consensus_feature_arm <- if (exists('ATAC_FEATURE_APPROACH_LABEL', inherits = TRUE) &&
                              nzchar(as.character(ATAC_FEATURE_APPROACH_LABEL))) {
  as.character(ATAC_FEATURE_APPROACH_LABEL)
} else {
  'peak_consensus'
}

# Window, minimum peaks per gene, RNA predictor count, seed, gene sets to model
gene_window_kb <- GENE_WINDOW_KB
min_peaks_per_gene <- MIN_PEAKS_PER_GENE
n_hvg_features <- N_HVG_FEATURES
seed <- SEED_FEATURES
model_gene_set <- if (exists('MODEL_GENE_SET', inherits = TRUE)) MODEL_GENE_SET else 'both'

# First element of a path setting, trimmed and expanded; "" when missing or empty
normalize_optional_path_local <- function(path_value) {
  if (is.null(path_value) || length(path_value) == 0) {
    return('')
  }
  path_value <- trimws(as.character(path_value[[1L]]))
  if (!nzchar(path_value)) {
    return('')
  }
  path.expand(path_value)
}

# Target gene file: resolved setting, else the user file, else the auto-generated file (if the set is used or the file exists)
resolve_target_gene_file_local <- function(resolved_var, user_var, auto_var, use_gene_set) {
  if (exists(resolved_var, inherits = TRUE)) {
    return(normalize_optional_path_local(get(resolved_var, inherits = TRUE)))
  }

  user_path <- if (exists(user_var, inherits = TRUE)) {
    normalize_optional_path_local(get(user_var, inherits = TRUE))
  } else {
    ''
  }
  auto_path <- if (exists(auto_var, inherits = TRUE)) {
    normalize_optional_path_local(get(auto_var, inherits = TRUE))
  } else {
    ''
  }

  if (nzchar(user_path)) {
    return(user_path)
  }
  if (use_gene_set || (nzchar(auto_path) && file.exists(auto_path))) {
    return(auto_path)
  }

  ''
}

# Output folder: base folder plus the feature label (unless already its last part)
resolve_feature_output_root <- function(base_dir, feature_arm) {
  base_dir <- path.expand(as.character(base_dir))
  feature_arm <- trimws(as.character(feature_arm[[1L]]))
  if (!nzchar(feature_arm) || identical(basename(base_dir), feature_arm)) {
    return(base_dir)
  }
  file.path(base_dir, feature_arm)
}

# Peak names chr-start-end
coord_names_from_granges <- function(gr) {
  paste0(as.character(seqnames(gr)), '-', start(gr), '-', end(gr))
}

# BED (0-based starts) as 1-based ranges named chr-start-end
parse_consensus_bed <- function(bed_path) {
  bed_df <- utils::read.table(
    bed_path,
    sep = '	',
    header = FALSE,
    stringsAsFactors = FALSE,
    comment.char = '',
    quote = ''
  )
  if (ncol(bed_df) < 3) {
    stop('Consensus BED must have at least 3 columns: chrom, start, end')
  }

  gr <- GRanges(
    seqnames = bed_df[[1L]],
    ranges = IRanges(start = as.integer(bed_df[[2L]]) + 1L,
                     end = as.integer(bed_df[[3L]]))
  )
  names(gr) <- coord_names_from_granges(gr)
  gr
}

# Sparse map (consensus x original peaks): 1 where an original peak lies within a consensus peak
build_peak_mapping <- function(source_ranges, consensus_ranges) {
  overlaps <- findOverlaps(source_ranges, consensus_ranges, type = 'within', ignore.strand = TRUE)
  if (length(overlaps) == 0) {
    stop('No original ATAC peaks map into the consensus peak set.')
  }

  Matrix::sparseMatrix(
    i = subjectHits(overlaps),
    j = queryHits(overlaps),
    x = 1,
    dims = c(length(consensus_ranges), length(source_ranges)),
    dimnames = list(names(consensus_ranges), names(source_ranges))
  )
}

# Counts summed over the original peaks within each consensus peak
aggregate_to_consensus_counts <- function(feature_matrix, peak_map, consensus_names, source_names) {
  mat <- if (inherits(feature_matrix, 'dgCMatrix')) {
    feature_matrix
  } else {
    Matrix::Matrix(feature_matrix, sparse = TRUE)
  }
  mat <- methods::as(mat, 'dgCMatrix')

  if (!all(source_names %in% rownames(mat))) {
    stop('Source ATAC matrix is missing one or more original peaks needed for consensus aggregation.')
  }
  mat <- mat[source_names, , drop = FALSE]

  aggregated <- peak_map %*% mat
  aggregated <- methods::as(aggregated, 'dgCMatrix')
  aggregated <- Matrix::drop0(aggregated)
  rownames(aggregated) <- consensus_names
  colnames(aggregated) <- colnames(mat)
  aggregated
}

# log1p values: back to the linear scale, summed per consensus peak, log1p again
aggregate_to_consensus_log1p <- function(log1p_matrix, peak_map, consensus_names, source_names) {
  mat <- if (inherits(log1p_matrix, 'dgCMatrix')) {
    log1p_matrix
  } else {
    Matrix::Matrix(log1p_matrix, sparse = TRUE)
  }
  mat <- methods::as(mat, 'dgCMatrix')

  if (!all(source_names %in% rownames(mat))) {
    stop('Smoothed ATAC matrix is missing one or more original peaks needed for consensus aggregation.')
  }
  mat <- mat[source_names, , drop = FALSE]

  if (length(mat@x) > 0) {
    mat@x <- expm1(mat@x)
  }
  aggregated <- peak_map %*% mat
  aggregated <- methods::as(aggregated, 'dgCMatrix')
  aggregated <- Matrix::drop0(aggregated)
  if (length(aggregated@x) > 0) {
    aggregated@x <- log1p(aggregated@x)
  }
  rownames(aggregated) <- consensus_names
  colnames(aggregated) <- colnames(mat)
  aggregated
}

# Consensus-peak matrix (cells x peaks) of one gene
extract_gene_peak_features <- function(peak_indices, smoothed_data) {
  peak_names <- rownames(smoothed_data$atac_log1p)[peak_indices]
  feature_matrix <- smoothed_data$atac_log1p[peak_names, , drop = FALSE]
  t(feature_matrix)
}

# RNA predictor matrix (cells x genes), target excluded; NULL with a warning if none
extract_hvg_features <- function(gene_name, hvg_list, smoothed_data) {
  hvg_features <- setdiff(hvg_list, gene_name)
  all_gene_names <- rownames(smoothed_data$rna_log1p)
  hvg_features <- intersect(hvg_features, all_gene_names)

  if (length(hvg_features) == 0) {
    warning(sprintf('No HVG features available for gene %s', gene_name))
    return(NULL)
  }

  hvg_matrix <- smoothed_data$rna_log1p[hvg_features, , drop = FALSE]
  t(hvg_matrix)
}

# Target values; NULL with a warning if missing
extract_gene_expression <- function(gene_name, smoothed_data) {
  all_gene_names <- rownames(smoothed_data$rna_log1p)
  if (!gene_name %in% all_gene_names) {
    warning(sprintf('Gene %s not found in RNA data', gene_name))
    return(NULL)
  }
  as.numeric(smoothed_data$rna_log1p[gene_name, ])
}

# Seurat object with the consensus counts as its ATAC assay (two empty RNA features as a placeholder assay)
make_consensus_training_object <- function(consensus_counts, consensus_ranges) {
  # Seurat v5 rejects a one-feature dummy Assay5 during CreateSeuratObject()
  # validation, so we create two empty RNA features purely to host the cells.
  dummy_counts <- Matrix::Matrix(
    0,
    nrow = 2,
    ncol = ncol(consensus_counts),
    sparse = TRUE,
    dimnames = list(c('dummy1', 'dummy2'), colnames(consensus_counts))
  )
  obj <- Seurat::CreateSeuratObject(counts = dummy_counts, assay = 'RNA')
  obj[['ATAC']] <- Signac::CreateChromatinAssay(
    counts = consensus_counts,
    ranges = consensus_ranges
  )
  DefaultAssay(obj) <- 'ATAC'
  obj
}

# Step banner and settings
cat('
')
cat('=', rep('=', 70), '
', sep = '')
cat('STEP 040b: Consensus-Peak Feature Extraction
')
cat('=', rep('=', 70), '

', sep = '')
cat(sprintf('Consensus BED:        %s
', CONSENSUS_PEAKS_BED))
cat(sprintf('Feature arm label:    %s
', consensus_feature_arm))
cat(sprintf('Metacell input dir:   %s
', COMBINED_FEATURES_INPUT_DIR))
cat(sprintf('Base feature dir:     %s

', path.expand(OUTPUT_FEATURES_DIR)))

# Gene sets used; their target gene files
use_hvg_targets <- model_gene_set %in% c('HVG', 'both')
use_random_targets <- model_gene_set %in% c('Random_genes', 'both')
resolved_hvg_gene_file <- resolve_target_gene_file_local(
  'RESOLVED_HVG_GENE_FILE', 'HVG_GENE_FILE', 'AUTO_HVG_GENE_FILE', use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_local(
  'RESOLVED_RANDOM_GENE_FILE', 'RANDOM_GENE_FILE', 'AUTO_RANDOM_GENE_FILE', use_random_targets
)
set.seed(seed)

# Split Seurat object from Step 02; smoothed splits from Step 03
seurat_file <- file.path(path.expand(OUTPUT_SPLITS_DIR), paste0(SAMPLE_NAME, '_seurat_obj_with_splits.rds'))
if (!file.exists(seurat_file)) {
  stop('Seurat object not found: ', seurat_file)
}
seurat_obj <- readRDS(seurat_file)

smoothed_train <- readRDS(file.path(COMBINED_FEATURES_INPUT_DIR, 'smoothed_train.rds'))
smoothed_val <- readRDS(file.path(COMBINED_FEATURES_INPUT_DIR, 'smoothed_validation.rds'))
smoothed_test <- readRDS(file.path(COMBINED_FEATURES_INPUT_DIR, 'smoothed_test.rds'))

cat('Loaded standard step-4 inputs:
')
cat(sprintf('  Seurat cells:       %d
', ncol(seurat_obj)))
cat(sprintf('  Train metacells:    %d
', length(smoothed_train$cells)))
cat(sprintf('  Validation cells:   %d
', length(smoothed_val$cells)))
cat(sprintf('  Test cells:         %d

', length(smoothed_test$cells)))

# Consensus peaks from the BED
consensus_peak_ranges <- parse_consensus_bed(CONSENSUS_PEAKS_BED)
consensus_peak_names <- names(consensus_peak_ranges)
cat(sprintf('Loaded %d consensus peaks
', length(consensus_peak_ranges)))

# Original peaks named by their row names; map to the consensus peaks
DefaultAssay(seurat_obj) <- 'ATAC'
original_peak_ranges <- granges(seurat_obj[['ATAC']])
original_peak_names <- rownames(GetAssayData(seurat_obj[['ATAC']], slot = 'counts'))
names(original_peak_ranges) <- original_peak_names

peak_map <- build_peak_mapping(original_peak_ranges, consensus_peak_ranges)
cat(sprintf('Mapped %d original ATAC peaks into %d consensus peaks

',
            ncol(peak_map), nrow(peak_map)))

# Training HVGs (vst); the top n_hvg_features are the RNA predictors
train_cells_for_hvg <- colnames(seurat_obj)[seurat_obj$data_split == 'train']
seurat_train_subset <- seurat_obj[, train_cells_for_hvg]

DefaultAssay(seurat_train_subset) <- 'RNA'
seurat_train_subset <- FindVariableFeatures(
  seurat_train_subset,
  selection.method = 'vst',
  nfeatures = N_VARIABLE_FEATURES,
  verbose = FALSE
)
all_hvgs <- VariableFeatures(seurat_train_subset)
top_hvg_features <- head(all_hvgs, min(n_hvg_features, length(all_hvgs)))
cat(sprintf('Selected %d RNA HVG predictors from training cells only
', length(top_hvg_features)))

# Training counts summed per consensus peak; top consensus peaks (q5, else q0, else all)
train_atac_counts <- GetAssayData(seurat_obj[['ATAC']], slot = 'counts')[, train_cells_for_hvg, drop = FALSE]
consensus_train_counts <- aggregate_to_consensus_counts(train_atac_counts, peak_map, consensus_peak_names, original_peak_names)
consensus_train_obj <- make_consensus_training_object(consensus_train_counts, consensus_peak_ranges)
consensus_train_obj <- FindTopFeatures(
  consensus_train_obj,
  assay = 'ATAC',
  min.cutoff = 'q5',
  verbose = FALSE
)
variable_peaks <- VariableFeatures(consensus_train_obj)
if (length(variable_peaks) == 0) {
  cat('FindTopFeatures returned 0 consensus peaks at q5. Retrying with q0.
')
  consensus_train_obj <- FindTopFeatures(
    consensus_train_obj,
    assay = 'ATAC',
    min.cutoff = 'q0',
    verbose = FALSE
  )
  variable_peaks <- VariableFeatures(consensus_train_obj)
}
if (length(variable_peaks) == 0) {
  cat('No variable consensus peaks identified. Using all consensus peaks.
')
  variable_peaks <- consensus_peak_names
}
cat(sprintf('Selected %d variable consensus peaks from training cells only

', length(variable_peaks)))

# Smoothed ATAC of each split summed per consensus peak
smoothed_train_consensus <- smoothed_train
smoothed_val_consensus <- smoothed_val
smoothed_test_consensus <- smoothed_test
smoothed_train_consensus$atac_log1p <- aggregate_to_consensus_log1p(
  smoothed_train$atac_log1p, peak_map, consensus_peak_names, original_peak_names
)
smoothed_val_consensus$atac_log1p <- aggregate_to_consensus_log1p(
  smoothed_val$atac_log1p, peak_map, consensus_peak_names, original_peak_names
)
smoothed_test_consensus$atac_log1p <- aggregate_to_consensus_log1p(
  smoothed_test$atac_log1p, peak_map, consensus_peak_names, original_peak_names
)

cat('Aggregated smoothed ATAC matrices onto the consensus peak set
')
cat(sprintf('  Train matrix:       %d peaks x %d cells
',
            nrow(smoothed_train_consensus$atac_log1p),
            ncol(smoothed_train_consensus$atac_log1p)))
cat(sprintf('  Validation matrix:  %d peaks x %d cells
',
            nrow(smoothed_val_consensus$atac_log1p),
            ncol(smoothed_val_consensus$atac_log1p)))
cat(sprintf('  Test matrix:        %d peaks x %d cells

',
            nrow(smoothed_test_consensus$atac_log1p),
            ncol(smoothed_test_consensus$atac_log1p)))

# Gene annotation from the ATAC assay; otherwise from EnsDb with UCSC chromosome names
gene_annotation <- tryCatch(
  Annotation(seurat_obj[['ATAC']]),
  error = function(e) NULL
)
if (is.null(gene_annotation) || length(gene_annotation) == 0) {
  ensdb <- get_ensdb()
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)
  if (SPECIES == 'mouse') {
    seqlevels(gene_annotation) <- paste0('chr', seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- 'UCSC'
  }
}

# HVG targets from their file; error if the file is needed but missing
hvg_genes <- NULL
if (use_hvg_targets && nzchar(resolved_hvg_gene_file) && file.exists(resolved_hvg_gene_file)) {
  hvg_genes <- readLines(resolved_hvg_gene_file)
  hvg_genes <- hvg_genes[nzchar(hvg_genes)]
} else if (use_hvg_targets && nzchar(resolved_hvg_gene_file)) {
  stop('Resolved HVG gene file does not exist: ', resolved_hvg_gene_file)
} else if (use_hvg_targets) {
  stop('No HVG target gene file available for consensus feature extraction.')
}

# Random targets from their file; error if the file is needed but missing
random_genes <- NULL
if (use_random_targets && nzchar(resolved_random_gene_file) && file.exists(resolved_random_gene_file)) {
  random_genes <- readLines(resolved_random_gene_file)
  random_genes <- random_genes[nzchar(random_genes)]
} else if (use_random_targets && nzchar(resolved_random_gene_file)) {
  stop('Resolved random gene file does not exist: ', resolved_random_gene_file)
} else if (use_random_targets) {
  stop('No random target gene file available for consensus feature extraction.')
}

# Gene sets to process; error if none
gene_sets <- list()
if (!is.null(hvg_genes) && length(hvg_genes) > 0) {
  gene_sets$HVG <- hvg_genes
}
if (!is.null(random_genes) && length(random_genes) > 0) {
  gene_sets$Random_genes <- random_genes
}
if (length(gene_sets) == 0) {
  stop('No target gene sets resolved for consensus feature extraction.')
}

# Output folder of this feature label
feature_output_root <- resolve_feature_output_root(OUTPUT_FEATURES_DIR, consensus_feature_arm)

# Build per-target genomic metadata used by the PyTorch exports
# (feature_metadata.csv). TSS is strand-aware: start for +/unknown, end for -.
# Target position, strand, TSS and window (all NA when the annotation is missing)
build_target_gene_metadata <- function(gene_name, gene_annotation_set, gene_windows, gene_window_kb) {
  gene_idx <- match(gene_name, gene_annotation_set$gene_name)
  if (is.na(gene_idx)) {
    warning(sprintf("No target gene annotation row found for %s", gene_name))
    return(list(
      target_gene = gene_name, target_chr = NA_character_, target_start = NA_real_,
      target_end = NA_real_, target_strand = NA_character_, target_tss = NA_real_,
      gene_window_start = NA_real_, gene_window_end = NA_real_,
      gene_window_kb = gene_window_kb
    ))
  }
  gene_row <- gene_annotation_set[gene_idx]
  window_idx <- match(gene_name, names(gene_windows))
  gene_window <- if (!is.na(window_idx)) gene_windows[window_idx] else gene_windows[0]

  target_strand <- as.character(strand(gene_row))[1]
  target_tss <- if (identical(target_strand, "-")) end(gene_row)[1] else start(gene_row)[1]

  list(
    target_gene = gene_name,
    target_chr = as.character(seqnames(gene_row))[1],
    target_start = as.numeric(start(gene_row)[1]),
    target_end = as.numeric(end(gene_row)[1]),
    target_strand = target_strand,
    target_tss = as.numeric(target_tss),
    gene_window_start = if (length(gene_window) > 0) as.numeric(start(gene_window)[1]) else NA_real_,
    gene_window_end = if (length(gene_window) > 0) as.numeric(end(gene_window)[1]) else NA_real_,
    gene_window_kb = gene_window_kb
  )
}

# Output folder (created if missing)
dir.create(feature_output_root, recursive = TRUE, showWarnings = FALSE)
cat(sprintf('Consensus feature output root: %s

', feature_output_root))

for (set_name in names(gene_sets)) {
  cat('=', rep('=', 70), '
', sep = '')
  cat(sprintf('Processing gene set: %s
', set_name))
  cat('=', rep('=', 70), '
', sep = '')

  # Targets of the set; output folder
  target_genes <- gene_sets[[set_name]]
  set_output_dir <- file.path(feature_output_root, set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  # Annotation of the targets; set skipped if none
  target_gene_idx <- which(gene_annotation$gene_name %in% target_genes)
  gene_annotation_set <- gene_annotation[target_gene_idx]
  # One gene-level range per target gene
  gene_annotation_set <- collapse_to_gene_ranges(gene_annotation_set)

  if (length(gene_annotation_set) == 0) {
    warning(sprintf('No annotated target genes found for set %s. Skipping.', set_name))
    next
  }

  # TSS windows of +/- gene_window_kb, named by gene
  window_bp <- gene_window_kb * 1000L
  # Strand-aware windows centred on each gene's TSS
  gene_windows <- promoters(gene_annotation_set, upstream = window_bp, downstream = window_bp)
  gene_windows$gene_name <- gene_annotation_set$gene_name
  names(gene_windows) <- gene_annotation_set$gene_name

  # Variable consensus peaks overlapping each window
  variable_peak_indices <- which(consensus_peak_names %in% variable_peaks)
  peak_ranges_variable <- consensus_peak_ranges[variable_peak_indices]
  overlaps <- findOverlaps(peak_ranges_variable, gene_windows, ignore.strand = TRUE)

  # Peak indices per gene; genes with at least min_peaks_per_gene peaks kept
  gene_to_peaks <- split(variable_peak_indices[queryHits(overlaps)], subjectHits(overlaps))
  names(gene_to_peaks) <- gene_windows$gene_name[as.integer(names(gene_to_peaks))]

  peaks_per_gene <- vapply(gene_to_peaks, length, integer(1))
  valid_genes <- names(gene_to_peaks)[peaks_per_gene >= min_peaks_per_gene]
  gene_to_peaks <- gene_to_peaks[valid_genes]

  cat(sprintf('Annotated target genes: %d
', length(gene_annotation_set)))
  cat(sprintf('Genes with >= %d consensus peaks: %d
', min_peaks_per_gene, length(gene_to_peaks)))

  # Features per gene; progress printed in 20 steps
  gene_features <- list()
  if (length(gene_to_peaks) > 0) {
    progress_interval <- max(1L, floor(length(gene_to_peaks) / 20L))
    for (i in seq_along(gene_to_peaks)) {
      gene_name <- names(gene_to_peaks)[i]
      peak_indices <- gene_to_peaks[[i]]

      if (i %% progress_interval == 0L || i == length(gene_to_peaks)) {
        cat(sprintf('  [%d/%d] %.1f%% complete
', i, length(gene_to_peaks), 100 * i / length(gene_to_peaks)))
      }

      # Target position and window for the feature metadata
      target_gene_metadata <- build_target_gene_metadata(
        gene_name = gene_name,
        gene_annotation_set = gene_annotation_set,
        gene_windows = gene_windows,
        gene_window_kb = gene_window_kb
      )

      # Peak and RNA predictor features, target values and cells of each split; errors skip the gene
      tryCatch({
        train_peaks <- extract_gene_peak_features(peak_indices, smoothed_train_consensus)
        val_peaks <- extract_gene_peak_features(peak_indices, smoothed_val_consensus)
        test_peaks <- extract_gene_peak_features(peak_indices, smoothed_test_consensus)

        train_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_train_consensus)
        val_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_val_consensus)
        test_hvgs <- extract_hvg_features(gene_name, top_hvg_features, smoothed_test_consensus)

        train_X <- cbind(train_peaks, train_hvgs)
        val_X <- cbind(val_peaks, val_hvgs)
        test_X <- cbind(test_peaks, test_hvgs)

        train_y <- extract_gene_expression(gene_name, smoothed_train_consensus)
        val_y <- extract_gene_expression(gene_name, smoothed_val_consensus)
        test_y <- extract_gene_expression(gene_name, smoothed_test_consensus)

        gene_features[[gene_name]] <- list(
          gene_name = gene_name,
          n_peaks = length(peak_indices),
          n_hvg_features = ncol(train_hvgs),
          n_total_features = ncol(train_X),
          peak_names = rownames(smoothed_train_consensus$atac_log1p)[peak_indices],
          hvg_feature_names = colnames(train_hvgs),
          target_gene_metadata = target_gene_metadata,
          train = list(X = train_X, y = train_y, cells = smoothed_train_consensus$cells),
          validation = list(X = val_X, y = val_y, cells = smoothed_val_consensus$cells),
          test = list(X = test_X, y = test_y, cells = smoothed_test_consensus$cells)
        )
      }, error = function(e) {
        cat(sprintf('
Warning: Failed to extract consensus features for gene %s: %s
', gene_name, e$message))
      })
    }
    cat('
')
  }

  # Genes that failed dropped
  gene_features <- gene_features[!vapply(gene_features, is.null, logical(1))]
  cat(sprintf('Successfully extracted features for %d genes
', length(gene_features)))

  # Features saved as gene_specific_features.rds
  output_file <- file.path(set_output_dir, 'gene_specific_features.rds')
  saveRDS(gene_features, output_file)
  cat(sprintf('Saved: %s
', output_file))

  # One row per gene: feature counts and cells per split
  if (length(gene_features) > 0) {
    feature_metadata <- data.frame(
      gene_name = names(gene_features),
      n_peaks = vapply(gene_features, function(x) x$n_peaks, integer(1)),
      n_hvg_features = vapply(gene_features, function(x) x$n_hvg_features, integer(1)),
      n_total_features = vapply(gene_features, function(x) x$n_total_features, integer(1)),
      n_train_cells = vapply(gene_features, function(x) nrow(x$train$X), integer(1)),
      n_val_cells = vapply(gene_features, function(x) nrow(x$validation$X), integer(1)),
      n_test_cells = vapply(gene_features, function(x) nrow(x$test$X), integer(1)),
      stringsAsFactors = FALSE
    )
    metadata_file <- file.path(set_output_dir, 'gene_features_metadata.csv')
    utils::write.csv(feature_metadata, metadata_file, row.names = FALSE)
    cat(sprintf('Saved metadata: %s
', metadata_file))
  }

  # Settings of this extraction saved as feature_extraction_params.rds
  params <- list(
    gene_set = set_name,
    sample_name = SAMPLE_NAME,
    feature_arm = consensus_feature_arm,
    consensus_bed = CONSENSUS_PEAKS_BED,
    gene_window_kb = gene_window_kb,
    min_peaks_per_gene = min_peaks_per_gene,
    n_hvg_features = length(top_hvg_features),
    n_genes_extracted = length(gene_features),
    seed = seed,
    extraction_date = Sys.time()
  )
  params_file <- file.path(set_output_dir, 'feature_extraction_params.rds')
  saveRDS(params, params_file)
  cat(sprintf('Saved parameters: %s

', params_file))
}

# Completion banner
cat('=', rep('=', 70), '
', sep = '')
cat('Consensus-peak feature extraction complete
')
cat('=', rep('=', 70), '
', sep = '')
cat(sprintf('Output root: %s
', feature_output_root))
