# ============================================================================
# Step 03: Metacell Creation via KNN Smoothing
# ============================================================================
# This script creates smoothed expression profiles using modality-specific
# RNA-PCA and ATAC-LSI k-nearest-neighbour smoothing by default. It reads configuration from config.R.
#
# APPROACH:
# - Project RNA and ATAC into low-dimensional spaces (PCA and LSI).
# - By default, build separate k-nearest-neighbour graphs: RNA on RNA-PC scores
#   and ATAC on z-scored LSI scores.
# - An optional joint RNA+ATAC graph is available through COMBINED_SMOOTHING="joint".
# - Smooth each modality by averaging with its selected neighbours.
# - Fit PCA/LSI transformations on training cells; project validation and test
#   cells into those spaces, then smooth only within each split.
#
# Input: Seurat object with split labels from Step_020
# Output: Smoothed expression matrices for train/val/test splits
#
# Usage:
#   1. Ensure config.R is properly configured
#   2. Run: Rscript 03_metacell_creation_pca_lsi.R
# ============================================================================

# Get the directory of this script to source config.R
# Use commandArgs() which works reliably with Rscript
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  # Fallback for interactive use or source()
  return(".")
}
script_dir <- get_script_dir()

# Source configuration file
# Priority: 1) SCMULTIPREDICT_CONFIG env var  2) config_template.R next to this script
env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) {
    config_path <- "config_template.R"
  }
}

if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

cat("Loading configuration from:", config_path, "\n")
source(config_path)

# ============================================================================
# LOAD REQUIRED LIBRARIES
# ============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Signac)
  library(GenomicRanges)
  library(Matrix)
  library(ggplot2)
  library(RANN)
  library(dplyr)
  library(cowplot)
  library(reshape2)
})

source(file.path(REPO_DIR, "shared", "R", "gene_annotation_utils.R"))
source(file.path(REPO_DIR, "shared", "R", "atac_lsi_utils.R"))

# Check for irlba
if (!requireNamespace("irlba", quietly = TRUE)) {
  stop("Package 'irlba' is required. Install with: install.packages('irlba')")
}

# ============================================================================
# PLOTTING FUNCTIONS
# ============================================================================

#' Plotting ggplot2 theme
#' @param base_size Base font size (default 12)
#' @param base_family Font family (default "Arial")
theme_pub <- function(base_size = 12, base_family = "Arial") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      # Text elements
      text = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0.5, 
                                margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size, hjust = 0.5, color = "grey30",
                                   margin = margin(b = 10)),
      plot.caption = element_text(size = base_size - 2, hjust = 1, color = "grey50"),
      
      # Axis elements
      axis.title = element_text(face = "bold", size = base_size),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 10)),
      axis.text = element_text(size = base_size - 1, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.3),
      
      # Legend elements
      legend.title = element_text(face = "bold", size = base_size),
      legend.text = element_text(size = base_size - 1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      
      # Panel elements
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.background = element_rect(fill = "white", color = NA),
      
      # Facet elements
      strip.text = element_text(face = "bold", size = base_size, color = "black"),
      strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.5),
      
      # Plot margins
      plot.margin = margin(15, 15, 15, 15),
      
      # Plot tag (for multi-panel figures)
      plot.tag = element_text(face = "bold", size = base_size + 4)
    )
}

#' Colorblind-friendly palette
colorblind_palette <- c(
  "#E69F00",  # Orange

"#56B4E9",  # Sky Blue
  "#009E73",  # Bluish Green
  "#F0E442",  # Yellow
  "#0072B2",  # Blue
  "#D55E00",  # Vermillion
  "#CC79A7",  # Reddish Purple
  "#999999"   # Grey
)

#' Split-specific colors (consistent across all plots)
split_colors_pub <- c(
  "train" = "#0072B2",       # Blue
  "validation" = "#E69F00",  # Orange  
  "test" = "#009E73"         # Green
)

#' Save plot in both PNG and PDF formats
#' @param plot ggplot object
#' @param filename Base filename without extension
#' @param width Width in inches
#' @param height Height in inches
#' @param dpi Resolution for PNG
save_plot <- function(plot, filename, width = 7, height = 5, dpi = 600) {
  # Save PNG 
  ggsave(paste0(filename, ".png"), plot = plot, 
         width = width, height = height, dpi = dpi)
  
 # Save PDF 
  ggsave(paste0(filename, ".pdf"), plot = plot, 
         width = width, height = height, device = cairo_pdf)
  
  invisible(plot)
}

# Create output directories
create_output_directories()

# Set parameters from config
pca_dims <- PCA_DIMS
k_neighbors <- K_NEIGHBORS
n_variable_features <- N_VARIABLE_FEATURES
seed <- SEED_METACELL

set.seed(seed)

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 030: Metacell Creation (k-NN Smoothing)\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("Parameters:\n")
cat(sprintf("  PCA/LSI dimensions: %d\n", pca_dims))
cat(sprintf("  k-NN neighbors: %d\n", k_neighbors))
cat(sprintf("  Variable features: %d\n", n_variable_features))
cat(sprintf("  Random seed: %d\n\n", seed))

# ============================================================================
# LOAD PREPROCESSED DATA
# ============================================================================
cat("=== Loading preprocessed data ===\n\n")

input_file <- file.path(
  OUTPUT_SPLITS_DIR, 
  paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds")
)

if (!file.exists(input_file)) {
  stop(sprintf("ERROR: Input file not found: %s\nPlease run Step_020 first.", input_file))
}

cat(sprintf("Loading: %s\n", input_file))
seurat_obj <- readRDS(input_file)

cat(sprintf("Loaded object: %d cells, %d genes, %d peaks\n\n", 
            ncol(seurat_obj), 
            nrow(seurat_obj[["RNA"]]),
            nrow(seurat_obj[["ATAC"]])))

# ============================================================================
# VALIDATE INPUTS
# ============================================================================
cat("=== Validating inputs ===\n\n")

if (!"RNA" %in% names(seurat_obj@assays)) {
  stop("ERROR: RNA assay not found in Seurat object")
}
if (!"ATAC" %in% names(seurat_obj@assays)) {
  stop("ERROR: ATAC assay not found in Seurat object")
}
if (!"data_split" %in% colnames(seurat_obj@meta.data)) {
  stop("ERROR: data_split column not found. Please run Step_020 first.")
}

# Check cells per split
for (split in c("train", "validation", "test")) {
  n_cells <- sum(seurat_obj$data_split == split)
  cat(sprintf("  %s: %d cells\n", split, n_cells))
  if (n_cells == 0) {
    stop(sprintf("ERROR: No cells found for %s split", split))
  }
  if (n_cells < k_neighbors) {
    warning(sprintf("WARNING: %s has only %d cells (< k=%d). k will be adjusted.", 
                    split, n_cells, k_neighbors))
  }
}
cat("\nValidation passed ✓\n")

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

# Normalize RNA counts
normalize_rna <- function(obj) { 
  DefaultAssay(obj) <- "RNA"
  NormalizeData(obj, verbose = FALSE)
}

# Build PCA transformation from training data
build_rna_pca_fit <- function(obj, pca_dims, nfeatures = 3000,
                              excluded_features = character()) {
  # Normalized training RNA; variable genes minus excluded ones
  obj <- normalize_rna(obj)
  obj <- FindVariableFeatures(obj, nfeatures = nfeatures, verbose = FALSE)
  vf  <- setdiff(VariableFeatures(obj), excluded_features)

  # Error when fewer variable genes than PCA dimensions remain
  if (length(vf) < pca_dims + 1) {
    stop(sprintf(
      "Only %d RNA PCA features remained after excluding %d feature(s)",
      length(vf), length(excluded_features)
    ))
  }
  
  # Per-gene mean and SD of the normalized data (variance from E[x^2] - mean^2)
  X   <- GetAssayData(obj, assay = "RNA", layer = "data")[vf, , drop = FALSE]
  mu  <- Matrix::rowMeans(X)
  Xsq <- X
  if (inherits(Xsq, "dgCMatrix")) Xsq@x <- Xsq@x^2 else Xsq <- X^2
  v   <- Matrix::rowMeans(Xsq) - mu^2
  sd  <- sqrt(pmax(1e-8, v))
  
  # Cells x genes z-scores; truncated PCA (irlba) without further centering or scaling
  Z   <- t((X - mu) / sd)
  pr  <- irlba::prcomp_irlba(Z, n = pca_dims, center = FALSE, scale. = FALSE)
  
  # Gene loadings named by gene
  R <- pr$rotation
  if (is.null(rownames(R))) rownames(R) <- vf
  feat_names <- rownames(R)
  
  # Fit kept for projecting other cells: genes, means, SDs, loadings, training scores, component SDs
  list(
    vf = vf,
    mu = as.numeric(mu), names_mu = names(mu),
    sd = as.numeric(sd), names_sd = names(sd),
    rotation = R,
    feat_names = feat_names,
    train_scores = pr$x,
    sdev = pr$sdev,
    excluded_features = excluded_features
  )
}

# Project new data into training PCA space
project_rna_pca <- function(obj, fit) {
  # Normalized RNA of the cells to project
  X_all <- GetAssayData(obj, assay = "RNA", layer = "data")
  
  # Gene names of the loadings (feat_names, rotation row names or vf)
  feat_names <- if (!is.null(fit$feat_names)) fit$feat_names
  else if (!is.null(rownames(fit$rotation))) rownames(fit$rotation)
  else fit$vf
  
  # Genes in both; error if fewer than 50 or half of the loading genes
  common <- intersect(feat_names, rownames(X_all))
  if (length(common) < max(50, floor(0.5 * length(feat_names)))) {
    stop(sprintf("Too few overlapping genes: %d of %d", length(common), length(feat_names)))
  }
  
  # Common genes in loading order
  ord <- match(common, feat_names)
  common <- common[order(ord)]
  
  Rot <- fit$rotation
  if (is.null(rownames(Rot))) rownames(Rot) <- feat_names
  
  # Data and loadings of the common genes
  X <- X_all[common, , drop = FALSE]
  R <- Rot[common, , drop = FALSE]
  
  # Training means and SDs of the common genes (an SD that is missing, non-finite or 0 is set to 1)
  mu <- fit$mu; names(mu) <- fit$names_mu
  sd <- fit$sd; names(sd) <- fit$names_sd
  mu <- mu[common]; sd <- sd[common]
  sd[!is.finite(sd) | sd == 0] <- 1
  
  # Z-scores times loadings = PC scores
  Z <- t((X - mu) / sd)
  as.matrix(Z %*% R)
}

# Build LSI transformation from TRAINING ATAC data
build_atac_lsi_signac <- function(seurat_obj, assay = "ATAC", ncomp = 30) {
  DefaultAssay(seurat_obj) <- assay
  
  # Training ATAC counts as a sparse matrix
  counts <- GetAssayData(seurat_obj, assay = assay, layer = "counts")
  if (!inherits(counts, "dgCMatrix")) {
    counts <- as(counts, "dgCMatrix")
    seurat_obj <- SetAssayData(seurat_obj, assay = assay, layer = "counts", new.data = counts)
  }
  
  cat("[INFO] Selecting top features for ATAC data (min.cutoff = 'q5')...\n")
  seurat_obj <- FindTopFeatures(seurat_obj, min.cutoff = "q05")
  
  cat("[INFO] Running Signac TF-IDF normalization...\n")
  seurat_obj <- RunTFIDF(seurat_obj, verbose = FALSE)

  cat(sprintf("[INFO] Running Signac SVD (LSI) with %d components...\n", ncomp))
  seurat_obj <- RunSVD(seurat_obj, n = ncomp, verbose = FALSE)

  # LSI cell embeddings and peak loadings, all components
  lsi_coords_full       <- Embeddings(seurat_obj, "lsi")
  feature_loadings_full <- Loadings(seurat_obj, "lsi")

  # Training quantities for projecting new cells, verified on the training cells
  projection <- get_lsi_projection_params(counts, seurat_obj[["lsi"]])
  check_lsi_projection(counts, projection, lsi_coords_full)

  # Component 1 (depth-correlated) dropped
  lsi_coords      <- lsi_coords_full[, -1, drop = FALSE]
  feature_loadings <- feature_loadings_full[, -1, drop = FALSE]

  cat(sprintf("[INFO] ATAC LSI complete: %d peaks × %d cells; %d components (skipped 1st)\n",
              nrow(feature_loadings), nrow(lsi_coords), ncol(lsi_coords)))

  # Fit kept for projecting other cells
  list(
    seurat_obj       = seurat_obj,
    feature_loadings = feature_loadings,
    train_scores     = lsi_coords,
    n_components     = ncol(lsi_coords),
    projection       = projection
  )
}

# Project VAL/TEST (new data) split into TRAIN LSI space
project_atac_lsi_signac <- function(seurat_obj_split, train_fit, assay = "ATAC") {
  DefaultAssay(seurat_obj_split) <- assay
  
  cat("[INFO] Projecting ATAC data into TRAINING LSI space...\n")

  # Counts of the split as a sparse matrix
  Xc <- GetAssayData(seurat_obj_split, assay = assay, layer = "counts")
  if (!inherits(Xc, "dgCMatrix")) {
    Xc <- as(Xc, "dgCMatrix")
  }

  # Project with the training TF-IDF, SVD, and scaling; drop component 1
  emb <- project_lsi(Xc, train_fit$projection)[, -1, drop = FALSE]
  rownames(emb) <- colnames(seurat_obj_split)
  
  cat(sprintf("[INFO] Projected %d cells into %d-dimensional ATAC LSI space (excl. comp 1)\n",
              nrow(emb), ncol(emb)))
  
  emb
}

# Z-score functions
z_fit_cols <- function(M) { 
  mu <- colMeans(M)
  sd <- apply(M, 2, sd)
  sd[!is.finite(sd) | sd < 1e-8] <- 1
  list(mu = mu, sd = sd)
}

z_apply_cols <- function(M, mu, sd) { 
  sweep(sweep(M, 2, mu, "-"), 2, sd, "/")
}

# Build k-NN smoothing matrix
build_knn_smooth <- function(scores, cell_names, k_smooth = 20, seed = 1) {
  # Neighbors per cell: k - 1 others plus the cell itself, at most n - 1
  set.seed(seed)
  n <- nrow(scores)
  total_k <- k_smooth
  k_use <- max(1, min(total_k - 1, n - 1))
  
  # One cell: identity matrix
  if (n <= 1) {
    warning(sprintf("Too few cells (%d) for k-NN smoothing. Using identity.", n))
    return(sparseMatrix(i = 1, j = 1, x = 1, dims = c(n, n), dimnames = list(cell_names, cell_names)))
  }
  
  # k nearest neighbors (with self) in the score space
  nn <- RANN::nn2(data = scores, query = scores, k = k_use + 1, searchtype = "standard")
  idx <- nn$nn.idx
  total_k_eff <- k_use + 1
  weight  <- 1 / total_k_eff
  
  # Column j of A holds weight 1/k for each neighbor of cell j (smoothed = counts %*% A)
  i_idx <- as.vector(t(idx))
  j_idx <- rep(seq_len(n), each = total_k_eff)
  x_vals <- rep(weight, length(i_idx))
  
  A <- sparseMatrix(i = i_idx, j = j_idx, x = x_vals, dims = c(n, n), dimnames = list(cell_names, cell_names))
  
  # Row and column names must be the cells in order
  stopifnot(identical(rownames(A), cell_names), identical(colnames(A), cell_names))
  A
}

# Apply k-NN smoothing to expression
smooth_expression <- function(rna_counts, atac_counts, A_smooth) {
  # Neighbor-averaged counts of both modalities
  rna_smoothed <- rna_counts %*% A_smooth
  atac_smoothed <- atac_counts %*% A_smooth
  
  # RNA: CPM of the smoothed counts, then log1p
  rna_lib <- Matrix::colSums(rna_smoothed)
  rna_cpm <- t(t(rna_smoothed) / (rna_lib + 1e-8)) * 1e6
  rna_log1p <- log1p(rna_cpm)
  
  # ATAC: CPM of the smoothed counts, then log1p
  atac_lib <- Matrix::colSums(atac_smoothed)
  atac_cpm <- t(t(atac_smoothed) / (atac_lib + 1e-8)) * 1e6
  atac_log1p <- log1p(atac_cpm)
  
  # Smoothed RNA (log1p, library size) and ATAC (counts, library size, log1p)
  list(
    rna_log1p = rna_log1p,
    rna_lib = rna_lib,
    atac_counts = atac_smoothed,
    atac_lib = atac_lib,
    atac_log1p = atac_log1p
  )
}

# Smooth only selected RNA genes. Used by target-specific sensitivity mode to
# avoid writing 100 duplicated full RNA matrices.
smooth_rna_expression <- function(rna_counts, A_smooth, genes = NULL) {
  # Requested genes only (error if any missing), cells in the order of the smoothing matrix
  if (!is.null(genes)) {
    genes <- unique(as.character(genes))
    missing_genes <- setdiff(genes, rownames(rna_counts))
    if (length(missing_genes) > 0) {
      stop("Genes requested for smoothing are missing from RNA counts: ",
           paste(head(missing_genes, 10), collapse = ", "))
    }
    rna_counts <- rna_counts[genes, colnames(A_smooth), drop = FALSE]
  } else {
    rna_counts <- rna_counts[, colnames(A_smooth), drop = FALSE]
  }

  # Smoothed counts; CPM; log1p
  rna_smoothed <- rna_counts %*% A_smooth
  rna_lib <- Matrix::colSums(rna_smoothed)
  rna_cpm <- t(t(rna_smoothed) / (rna_lib + 1e-8)) * 1e6
  rna_log1p <- log1p(rna_cpm)

  list(
    rna_log1p = rna_log1p,
    rna_lib = rna_lib,
    rna_counts = rna_smoothed
  )
}

# Smooth only selected ATAC peaks. Used by target-specific sensitivity mode to
# avoid writing 100 duplicated full ATAC matrices.
smooth_atac_expression <- function(atac_counts, A_smooth, peaks = NULL) {
  # Requested peaks only (error if any missing), cells in the order of the smoothing matrix
  if (!is.null(peaks)) {
    peaks <- unique(as.character(peaks))
    missing_peaks <- setdiff(peaks, rownames(atac_counts))
    if (length(missing_peaks) > 0) {
      stop("Peaks requested for smoothing are missing from ATAC counts: ",
           paste(head(missing_peaks, 10), collapse = ", "))
    }
    atac_counts <- atac_counts[peaks, colnames(A_smooth), drop = FALSE]
  } else {
    atac_counts <- atac_counts[, colnames(A_smooth), drop = FALSE]
  }

  # Smoothed counts; CPM; log1p
  atac_smoothed <- atac_counts %*% A_smooth
  atac_lib <- Matrix::colSums(atac_smoothed)
  atac_cpm <- t(t(atac_smoothed) / (atac_lib + 1e-8)) * 1e6
  atac_log1p <- log1p(atac_cpm)

  list(
    atac_counts = atac_smoothed,
    atac_lib = atac_lib,
    atac_log1p = atac_log1p
  )
}

# Smoothing space for the combined arm
# "per_modality" = RNA over RNA-PC neighbours, ATAC over z-scored LSI neighbours (as in the RNA-only and ATAC-only arms)
# "joint"        = RNA and ATAC predictors over joint RNA+ATAC neighbours; target over RNA-PC neighbours
COMBINED_SMOOTHING <- if (exists("COMBINED_SMOOTHING", inherits = TRUE)) as.character(COMBINED_SMOOTHING) else "per_modality"
if (!COMBINED_SMOOTHING %in% c("per_modality", "joint")) {
  stop("COMBINED_SMOOTHING must be 'per_modality' or 'joint'.")
}
cat(sprintf("[CONFIG] Combined smoothing: %s\n", COMBINED_SMOOTHING))

# Smooth RNA and ATAC counts for one split according to COMBINED_SMOOTHING
smooth_modalities <- function(rna_counts, atac_counts, A_joint, rna_scores, atac_scores_z, cell_names) {
  # RNA graph over RNA PCs
  A_rna <- build_knn_smooth(rna_scores, cell_names, k_smooth = k_neighbors, seed = seed)
  if (COMBINED_SMOOTHING == "joint") {
    # Predictors over joint neighbours
    joint <- smooth_expression(rna_counts, atac_counts, A_joint)
    # Target matrix over RNA-PC neighbours, identical to the RNA-only arm
    joint$target_rna_log1p <- smooth_rna_expression(rna_counts, A_rna)$rna_log1p
    return(joint)
  }
  # Per-modality: ATAC graph over z-scored LSI; each modality smoothed over its own graph
  A_atac <- build_knn_smooth(atac_scores_z, cell_names, k_smooth = k_neighbors, seed = seed)
  rna <- smooth_rna_expression(rna_counts, A_rna)
  atac <- smooth_atac_expression(atac_counts, A_atac)
  list(
    rna_log1p = rna$rna_log1p,
    rna_lib = rna$rna_lib,
    atac_counts = atac$atac_counts,
    atac_lib = atac$atac_lib,
    atac_log1p = atac$atac_log1p
  )
}

# Value made safe for a folder name (only letters, digits, _ . -)
sanitize_path_component <- function(x) {
  safe <- gsub("[^A-Za-z0-9_.-]", "_", x)
  safe <- gsub("_+", "_", safe)
  safe <- gsub("^_+|_+$", "", safe)
  if (!nzchar(safe)) {
    stop("Cannot create a safe path component for empty value")
  }
  safe
}

# Non-empty unique lines of a gene list file
read_gene_list_file <- function(path_value) {
  path_value <- path.expand(path_value)
  genes <- trimws(readLines(path_value, warn = FALSE))
  unique(genes[nzchar(genes)])
}

# Target gene sets of the run (HVG, random), each from its file; error if a file is missing or none is active
load_target_gene_sets_for_metacells <- function() {
  gene_sets <- list()
  if (exists("USE_HVG_TARGETS", inherits = TRUE) && isTRUE(USE_HVG_TARGETS)) {
    hvg_file <- path.expand(RESOLVED_HVG_GENE_FILE)
    if (!file.exists(hvg_file)) {
      stop("TARGET_SPECIFIC_METACELLS requested, but HVG target file is missing: ",
           hvg_file)
    }
    gene_sets$HVG <- read_gene_list_file(hvg_file)
  }
  if (exists("USE_RANDOM_TARGETS", inherits = TRUE) && isTRUE(USE_RANDOM_TARGETS)) {
    random_file <- path.expand(RESOLVED_RANDOM_GENE_FILE)
    if (!file.exists(random_file)) {
      stop("TARGET_SPECIFIC_METACELLS requested, but random target file is missing: ",
           random_file)
    }
    gene_sets$Random_genes <- read_gene_list_file(random_file)
  }

  if (length(gene_sets) == 0) {
    stop("TARGET_SPECIFIC_METACELLS requested, but no active target gene sets were resolved")
  }

  # Optional cap on targets per set (TARGET_SPECIFIC_MAX_TARGETS)
  max_targets <- if (exists("TARGET_SPECIFIC_MAX_TARGETS", inherits = TRUE)) {
    suppressWarnings(as.integer(TARGET_SPECIFIC_MAX_TARGETS))
  } else {
    NA_integer_
  }
  if (is.finite(max_targets) && max_targets > 0) {
    gene_sets <- lapply(gene_sets, head, n = max_targets)
  }

  gene_sets
}

# Gene annotation from the ATAC assay; otherwise from EnsDb with UCSC chromosome names
get_gene_annotation_for_target_specific <- function(seurat_obj) {
  gene_annotation <- tryCatch(
    Annotation(seurat_obj[["ATAC"]]),
    error = function(e) NULL
  )

  if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
    cat(sprintf("Using annotation attached to ATAC assay: %d entries\n",
                length(gene_annotation)))
    return(gene_annotation)
  }

  if (exists("load_annotation_packages", inherits = TRUE)) {
    load_annotation_packages()
  }
  ensdb <- get_ensdb()
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)

  if (SPECIES == "mouse") {
    seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- "UCSC"
  }

  cat(sprintf("Using EnsDb fallback annotation: %d entries\n",
              length(gene_annotation)))
  gene_annotation
}

build_target_peak_map <- function(seurat_obj, seurat_train, target_genes) {
  # Annotation of the target genes only; error if none
  gene_annotation <- get_gene_annotation_for_target_specific(seurat_obj)
  gene_annotation <- gene_annotation[gene_annotation$gene_name %in% target_genes]

  if (length(gene_annotation) == 0) {
    stop("No target genes had gene annotations for target-specific combined metacells")
  }

  # One gene-level range per target gene
  gene_annotation <- collapse_to_gene_ranges(gene_annotation)

  # Peak ranges named by peak
  peak_ranges <- granges(seurat_obj[["ATAC"]])
  peak_names <- names(peak_ranges)
  if (is.null(peak_names)) {
    peak_names <- rownames(seurat_obj[["ATAC"]])
    names(peak_ranges) <- peak_names
  }

  # Keep the target-specific sensitivity focused on RNA target exclusion.
  # The baseline E7.5 feature run used the full ATAC peak universe, so do not
  # apply an extra FindTopFeatures() filter here; otherwise the sensitivity
  # comparison changes both RNA neighborhood construction and ATAC peak inputs.
  window_peak_indices <- seq_along(peak_ranges)
  peak_ranges_window <- peak_ranges
  cat(sprintf("Target-specific ATAC peak universe: %d total peaks (no extra peak filter)\n",
              length(window_peak_indices)))

  # TSS windows of +/- GENE_WINDOW_KB
  window_bp <- GENE_WINDOW_KB * 1000
  gene_windows <- resize(gene_annotation, width = 1, fix = "start")
  gene_windows <- promoters(gene_windows, upstream = window_bp, downstream = window_bp)

  # Peaks overlapping each window; error if none
  overlaps <- findOverlaps(peak_ranges_window, gene_windows)
  if (length(overlaps) == 0) {
    stop("No ATAC peaks overlapped target-gene windows for target-specific combined metacells")
  }

  # Peaks per gene; genes with at least MIN_PEAKS_PER_GENE peaks kept
  gene_to_peaks <- split(
    peak_names[window_peak_indices[queryHits(overlaps)]],
    gene_windows$gene_name[subjectHits(overlaps)]
  )
  peaks_per_gene <- vapply(gene_to_peaks, length, integer(1))
  valid_genes <- names(gene_to_peaks)[peaks_per_gene >= MIN_PEAKS_PER_GENE]
  gene_to_peaks <- gene_to_peaks[valid_genes]

  if (length(gene_to_peaks) == 0) {
    stop(sprintf("No target genes had at least %d ATAC peaks in their windows",
                 MIN_PEAKS_PER_GENE))
  }

  # Genes kept and peaks per gene
  cat(sprintf("Target-specific peak map: %d genes with >=%d peaks\n",
              length(gene_to_peaks), MIN_PEAKS_PER_GENE))
  cat(sprintf("  Peaks/gene median: %.0f, range: [%d, %d]\n",
              median(vapply(gene_to_peaks, length, integer(1))),
              min(vapply(gene_to_peaks, length, integer(1))),
              max(vapply(gene_to_peaks, length, integer(1)))))

  gene_to_peaks
}

# Smoothing graphs of one split per COMBINED_SMOOTHING: one joint graph for RNA and ATAC ("joint"),
# or RNA over RNA-PC neighbours and ATAC over z-scored LSI neighbours ("per_modality")
build_target_specific_graphs <- function(rna_scores, atac_z, joint, cells) {
  if (COMBINED_SMOOTHING == "joint") {
    A_joint <- build_knn_smooth(joint, cells, k_smooth = K_NEIGHBORS, seed = SEED_METACELL)
    return(list(rna = A_joint, atac = A_joint))
  }
  list(
    rna = build_knn_smooth(rna_scores, cells, k_smooth = K_NEIGHBORS, seed = SEED_METACELL),
    atac = build_knn_smooth(atac_z, cells, k_smooth = K_NEIGHBORS, seed = SEED_METACELL)
  )
}

save_target_specific_combined_split <- function(split_name, seurat_split, split_cells,
                                                train_transforms, atac_split_z,
                                                atac_scores_split, genes_to_smooth,
                                                peaks_to_smooth, target_gene,
                                                gene_set, target_dir) {
  # Normalized RNA of the split; RNA and ATAC counts as sparse matrices
  DefaultAssay(seurat_split) <- "RNA"
  seurat_split <- normalize_rna(seurat_split)

  rc <- GetAssayData(seurat_split, assay = "RNA", layer = "counts")
  if (!inherits(rc, "dgCMatrix")) {
    seurat_split <- SetAssayData(seurat_split, assay = "RNA", layer = "counts",
                                 new.data = as(rc, "dgCMatrix"))
    rc <- GetAssayData(seurat_split, assay = "RNA", layer = "counts")
  }

  ac <- GetAssayData(seurat_split, assay = "ATAC", layer = "counts")
  if (!inherits(ac, "dgCMatrix")) {
    seurat_split <- SetAssayData(seurat_split, assay = "ATAC", layer = "counts",
                                 new.data = as(ac, "dgCMatrix"))
    ac <- GetAssayData(seurat_split, assay = "ATAC", layer = "counts")
  }

  # RNA PCs of the split from the training fit; z-scored with training means and SDs; joint RNA + ATAC space
  rna_scores_split <- project_rna_pca(seurat_split, train_transforms$rna_fit)
  rownames(rna_scores_split) <- split_cells
  rna_split_z <- z_apply_cols(
    rna_scores_split,
    train_transforms$rna_zs$mu,
    train_transforms$rna_zs$sd
  )
  joint_split <- cbind(rna_split_z, atac_split_z)

  # Smoothing graphs of the split; selected genes and peaks smoothed
  graphs_split <- build_target_specific_graphs(rna_scores_split, atac_split_z, joint_split, split_cells)
  smoothed_rna <- smooth_rna_expression(rc, graphs_split$rna, genes = genes_to_smooth)
  smoothed_atac <- smooth_atac_expression(ac, graphs_split$atac, peaks = peaks_to_smooth)

  # Smoothed matrices, embeddings and settings of the split saved as smoothed_<split>.rds
  split_output <- list(
    rna_log1p = smoothed_rna$rna_log1p,
    rna_lib = smoothed_rna$rna_lib,
    rna_counts = smoothed_rna$rna_counts,
    atac_counts = smoothed_atac$atac_counts,
    atac_lib = smoothed_atac$atac_lib,
    atac_log1p = smoothed_atac$atac_log1p,
    rna_pca = rna_scores_split,
    atac_lsi = atac_scores_split,
    joint_space = joint_split,
    cells = split_cells,
    split_name = split_name,
    processing_seed = SEED_METACELL,
    k_smooth = K_NEIGHBORS,
    pca_dims = PCA_DIMS,
    target_specific = TRUE,
    gene_set = gene_set,
    target_gene = target_gene,
    smoothed_genes = genes_to_smooth,
    smoothed_peaks = peaks_to_smooth
  )
  saveRDS(split_output, file.path(target_dir, paste0("smoothed_", split_name, ".rds")))
}

run_target_specific_combined_metacells <- function(seurat_obj, seurat_train, train_cells) {
  cat("\n=== TARGET-SPECIFIC COMBINED METACELL MODE ===\n\n")
  cat("RNA PCA is rebuilt per target with that target excluded; ATAC LSI is shared.\n")
  cat("Only target-needed RNA genes and ATAC window peaks are smoothed/saved.\n\n")

  # Only for the pca_lsi reduction
  if (!identical(DIM_REDUCTION_METHOD, "pca_lsi")) {
    stop("TARGET_SPECIFIC_METACELLS is currently implemented only for DIM_REDUCTION_METHOD='pca_lsi'")
  }

  # Target sets; all targets; peak map of the targets with annotation and enough peaks
  gene_sets <- load_target_gene_sets_for_metacells()
  all_targets <- unique(unlist(gene_sets, use.names = FALSE))
  all_gene_names <- rownames(seurat_train[["RNA"]])
  target_peak_map <- build_target_peak_map(
    seurat_obj = seurat_obj,
    seurat_train = seurat_train,
    target_genes = intersect(all_targets, all_gene_names)
  )

  # Output folder target_specific/
  target_root <- file.path(OUTPUT_METACELLS_DIR, "target_specific")
  dir.create(target_root, recursive = TRUE, showWarnings = FALSE)

  # Training HVG ranking (vst); the top N_HVG_FEATURES are the predictor pool
  cat("Computing training HVG ranking for predictor selection...\n")
  hvg_rank_obj <- normalize_rna(seurat_train)
  hvg_rank_obj <- FindVariableFeatures(
    hvg_rank_obj,
    selection.method = "vst",
    nfeatures = N_VARIABLE_FEATURES,
    verbose = FALSE
  )
  hvg_rank <- VariableFeatures(hvg_rank_obj)
  top_hvg_features <- head(hvg_rank, min(N_HVG_FEATURES, length(hvg_rank)))
  cat(sprintf("  PCA ranking genes: %d\n", length(hvg_rank)))
  cat(sprintf("  Model HVG predictor pool: %d\n", length(top_hvg_features)))

  # Shared ATAC LSI from training cells; z-scored training scores
  cat("\nBuilding shared ATAC LSI from training data...\n")
  atac_fit <- build_atac_lsi_signac(seurat_train, assay = "ATAC", ncomp = PCA_DIMS)
  atac_scores_train <- atac_fit$train_scores
  rownames(atac_scores_train) <- train_cells
  atac_zs <- z_fit_cols(atac_scores_train)
  atac_train_z <- z_apply_cols(atac_scores_train, atac_zs$mu, atac_zs$sd)

  # Validation and test ATAC LSI projected once and cached (raw and z-scored)
  split_atac_cache <- list()
  for (split_name in c("validation", "test")) {
    split_cells <- colnames(seurat_obj)[seurat_obj$data_split == split_name]
    seurat_split <- seurat_obj[, split_cells]
    ac <- GetAssayData(seurat_split, assay = "ATAC", layer = "counts")
    if (!inherits(ac, "dgCMatrix")) {
      seurat_split <- SetAssayData(seurat_split, assay = "ATAC", layer = "counts",
                                   new.data = as(ac, "dgCMatrix"))
    }
    atac_scores_split <- project_atac_lsi_signac(seurat_split, atac_fit, assay = "ATAC")
    rownames(atac_scores_split) <- split_cells
    split_atac_cache[[split_name]] <- list(
      cells = split_cells,
      scores = atac_scores_split,
      z = z_apply_cols(atac_scores_split, atac_zs$mu, atac_zs$sd)
    )
  }

  # LSI summary saved with each target; index rows of the outputs
  atac_fit_summary <- list(
    n_components = atac_fit$n_components,
    n_lsi_features = nrow(atac_fit$feature_loadings),
    feature_names = rownames(atac_fit$feature_loadings)
  )
  index_rows <- list()

  for (set_name in names(gene_sets)) {
    # Targets of the set present in the RNA data and in the peak map
    set_targets <- intersect(gene_sets[[set_name]], all_gene_names)
    missing_targets <- setdiff(gene_sets[[set_name]], all_gene_names)
    if (length(missing_targets) > 0) {
      cat(sprintf("  [%s] Skipping %d missing target genes\n",
                  set_name, length(missing_targets)))
    }
    set_targets <- intersect(set_targets, names(target_peak_map))
    if (length(set_targets) == 0) {
      cat(sprintf("  [%s] No targets passed annotation/peak filters; skipping\n", set_name))
      next
    }

    # Folder-safe target names; error on a collision
    safe_names <- vapply(set_targets, sanitize_path_component, character(1))
    if (anyDuplicated(safe_names)) {
      stop("Target-specific path-name collision in ", set_name,
           ". Please use target genes with distinct path-safe names.")
    }

    cat(sprintf("\n>>> %s: processing %d target genes <<<\n",
                set_name, length(set_targets)))
    # Set folder
    set_root <- file.path(target_root, set_name)
    dir.create(set_root, recursive = TRUE, showWarnings = FALSE)

    for (i in seq_along(set_targets)) {
      # One folder per target
      target_gene <- set_targets[[i]]
      safe_gene <- safe_names[[i]]
      target_dir <- file.path(set_root, safe_gene)
      dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)

      cat(sprintf("  [%d/%d] %s\n", i, length(set_targets), target_gene))

      # Predictors: HVG pool without the target; genes and peaks to smooth
      predictor_genes <- intersect(setdiff(top_hvg_features, target_gene), all_gene_names)
      genes_to_smooth <- unique(c(predictor_genes, target_gene))
      peaks_to_smooth <- unique(target_peak_map[[target_gene]])

      # RNA PCA refit on training cells with the target excluded; error if it remains
      rna_fit <- build_rna_pca_fit(
        seurat_train,
        pca_dims = PCA_DIMS,
        nfeatures = N_VARIABLE_FEATURES,
        excluded_features = target_gene
      )
      rna_scores_train <- rna_fit$train_scores
      rownames(rna_scores_train) <- train_cells
      if (target_gene %in% rna_fit$vf) {
        stop("Target gene remained in target-specific RNA PCA feature set: ", target_gene)
      }

      # z-scored training RNA PCs; joint space with ATAC
      rna_zs <- z_fit_cols(rna_scores_train)
      rna_train_z <- z_apply_cols(rna_scores_train, rna_zs$mu, rna_zs$sd)
      joint_train <- cbind(rna_train_z, atac_train_z)

      # Training graphs; selected genes and peaks smoothed
      graphs_train <- build_target_specific_graphs(rna_scores_train, atac_train_z, joint_train, train_cells)
      rna_counts_train <- GetAssayData(seurat_train, assay = "RNA", layer = "counts")
      atac_counts_train <- GetAssayData(seurat_train, assay = "ATAC", layer = "counts")
      smoothed_rna <- smooth_rna_expression(
        rna_counts_train, graphs_train$rna, genes = genes_to_smooth
      )
      smoothed_atac <- smooth_atac_expression(
        atac_counts_train, graphs_train$atac, peaks = peaks_to_smooth
      )

      # Training scores dropped from the saved fit
      rna_fit_for_save <- rna_fit
      rna_fit_for_save$train_scores <- NULL

      # Transforms and settings of this target saved as train_transforms.rds
      train_transforms <- list(
        rna_fit = rna_fit_for_save,
        atac_fit_summary = atac_fit_summary,
        rna_zs = rna_zs,
        atac_zs = atac_zs,
        pca_dims = PCA_DIMS,
        k_neighbors = K_NEIGHBORS,
        n_variable_features = N_VARIABLE_FEATURES,
        target_specific = TRUE,
        gene_set = set_name,
        target_gene = target_gene,
        rna_pca_excluded_features = target_gene,
        predictor_genes = predictor_genes,
        smoothed_genes = genes_to_smooth,
        smoothed_peaks = peaks_to_smooth
      )
      saveRDS(train_transforms, file.path(target_dir, "train_transforms.rds"))

      # Smoothed training matrices, embeddings and settings saved as smoothed_train.rds
      train_output <- list(
        rna_log1p = smoothed_rna$rna_log1p,
        rna_lib = smoothed_rna$rna_lib,
        rna_counts = smoothed_rna$rna_counts,
        atac_counts = smoothed_atac$atac_counts,
        atac_lib = smoothed_atac$atac_lib,
        atac_log1p = smoothed_atac$atac_log1p,
        rna_pca = rna_scores_train,
        atac_lsi = atac_scores_train,
        joint_space = joint_train,
        cells = train_cells,
        split_name = "train",
        processing_seed = SEED_METACELL,
        k_smooth = K_NEIGHBORS,
        pca_dims = PCA_DIMS,
        target_specific = TRUE,
        gene_set = set_name,
        target_gene = target_gene,
        predictor_genes = predictor_genes,
        smoothed_genes = genes_to_smooth,
        smoothed_peaks = peaks_to_smooth
      )
      saveRDS(train_output, file.path(target_dir, "smoothed_train.rds"))

      # Validation and test smoothed with the same target-specific fit
      for (split_name in c("validation", "test")) {
        split_cells <- split_atac_cache[[split_name]]$cells
        seurat_split <- seurat_obj[, split_cells]
        save_target_specific_combined_split(
          split_name = split_name,
          seurat_split = seurat_split,
          split_cells = split_cells,
          train_transforms = train_transforms,
          atac_split_z = split_atac_cache[[split_name]]$z,
          atac_scores_split = split_atac_cache[[split_name]]$scores,
          genes_to_smooth = genes_to_smooth,
          peaks_to_smooth = peaks_to_smooth,
          target_gene = target_gene,
          gene_set = set_name,
          target_dir = target_dir
        )
      }

      # Index row: target, folder and feature counts
      index_rows[[length(index_rows) + 1]] <- data.frame(
        gene_set = set_name,
        target_gene = target_gene,
        safe_gene = safe_gene,
        target_dir = target_dir,
        n_rna_pca_features = length(rna_fit$vf),
        n_predictor_genes = length(predictor_genes),
        n_atac_peaks = length(peaks_to_smooth),
        target_in_rna_pca = target_gene %in% rna_fit$vf,
        target_in_predictors = target_gene %in% predictor_genes,
        stringsAsFactors = FALSE
      )
    }
  }

  # Index of all targets saved as target_specific_index.csv
  if (length(index_rows) == 0) {
    stop("No target-specific combined metacell outputs were created")
  }
  index <- do.call(rbind, index_rows)
  index_file <- file.path(target_root, "target_specific_index.csv")
  write.csv(index, index_file, row.names = FALSE)
  cat(sprintf("\n[OK] Saved target-specific index: %s\n", index_file))
  cat(sprintf("[OK] Target-specific combined metacells complete for %d genes\n", nrow(index)))
}

# ============================================================================
# PROCESS TRAINING DATA
# ============================================================================
cat("\n=== Processing TRAINING data ===\n\n")

# Training cells
train_cells <- colnames(seurat_obj)[seurat_obj$data_split == "train"]
seurat_train <- seurat_obj[, train_cells]

cat(sprintf("Training cells: %d\n", length(train_cells)))

# Ensure RNA counts are sparse
DefaultAssay(seurat_train) <- "RNA"
rc <- GetAssayData(seurat_train, assay = "RNA", layer = "counts")
if (!inherits(rc, "dgCMatrix")) {
  seurat_train <- SetAssayData(seurat_train, assay = "RNA", layer = "counts", new.data = as(rc, "dgCMatrix"))
}

DefaultAssay(seurat_train) <- "ATAC"
ac <- GetAssayData(seurat_train, assay = "ATAC", layer = "counts")
if (!inherits(ac, "dgCMatrix")) {
  seurat_train <- SetAssayData(seurat_train, assay = "ATAC", layer = "counts", new.data = as(ac, "dgCMatrix"))
}

cat(sprintf("Genes: %d, Peaks: %d\n", nrow(seurat_train[["RNA"]]), nrow(seurat_train[["ATAC"]])))

# Target-specific mode runs instead of the standard one and ends the step
if (exists("TARGET_SPECIFIC_METACELLS", inherits = TRUE) &&
    isTRUE(TARGET_SPECIFIC_METACELLS)) {
  run_target_specific_combined_metacells(seurat_obj, seurat_train, train_cells)
  cat("\n")
  cat("=", rep("=", 70), "\n", sep = "")
  cat("STEP 030 COMPLETE (target-specific combined pca_lsi metacells)\n")
  cat("=", rep("=", 70), "\n\n", sep = "")
  quit(save = "no", status = 0)
}

# Build RNA PCA from training data
cat("\n[INFO] Building RNA PCA from training data...\n")
# RNA PCA fit on training cells
rna_fit <- build_rna_pca_fit(seurat_train, pca_dims = pca_dims, nfeatures = n_variable_features)
rna_scores_train <- rna_fit$train_scores
rownames(rna_scores_train) <- train_cells

cat(sprintf("RNA PCA: %d variable genes, %d components\n", length(rna_fit$vf), ncol(rna_scores_train)))

# Build ATAC LSI from training data
cat("\n[INFO] Building ATAC LSI from training data...\n")
# ATAC LSI fit on training cells
atac_fit <- build_atac_lsi_signac(seurat_train, assay = "ATAC", ncomp = pca_dims)
atac_scores_train <- atac_fit$train_scores
rownames(atac_scores_train) <- train_cells

cat(sprintf("ATAC LSI: %d peaks, %d components\n", nrow(atac_fit$feature_loadings), ncol(atac_scores_train)))

# Z-score standardization
cat("\n[INFO] Computing z-score parameters from training...\n")
rna_zs <- z_fit_cols(rna_scores_train)
atac_zs <- z_fit_cols(atac_scores_train)

rna_train_z <- z_apply_cols(rna_scores_train, rna_zs$mu, rna_zs$sd)
atac_train_z <- z_apply_cols(atac_scores_train, atac_zs$mu, atac_zs$sd)

# Create joint space
joint_train <- cbind(rna_train_z, atac_train_z)
cat(sprintf("Joint space: %d cells × %d dimensions\n", nrow(joint_train), ncol(joint_train)))

# Build k-NN smoothing matrix for TRAINING
cat(sprintf("\n[INFO] Building k-NN smoothing matrix (k=%d) for training...\n", k_neighbors))
# Joint-space graph (used for the predictors in "joint" mode; per-modality graphs are built in smooth_modalities)
A_smooth_train <- build_knn_smooth(joint_train, train_cells, k_smooth = k_neighbors, seed = seed)

# Neighbors per cell
neighbors_per_cell <- Matrix::rowSums(A_smooth_train > 0)
cat(sprintf("k-NN stats: mean=%.1f, min=%d, max=%d neighbors per cell\n",
            mean(neighbors_per_cell), min(neighbors_per_cell), max(neighbors_per_cell)))

# Smooth TRAINING expression
cat("\n[INFO] Smoothing training expression...\n")
rna_counts_train <- GetAssayData(seurat_train, assay = "RNA", layer = "counts")
atac_counts_train <- GetAssayData(seurat_train, assay = "ATAC", layer = "counts")

# Smoothed training RNA and ATAC
smoothed_train <- smooth_modalities(rna_counts_train, atac_counts_train, A_smooth_train,
                                    rna_scores_train, atac_train_z, train_cells)
cat(sprintf("[OK] Training: %d cells smoothed (preserved all cells)\n", ncol(smoothed_train$rna_log1p)))

# Save training transformation parameters
# Training fits saved as train_transforms.rds
train_transforms <- list(
  rna_fit = rna_fit,
  atac_fit = atac_fit,
  rna_zs = rna_zs,
  atac_zs = atac_zs,
  pca_dims = pca_dims,
  k_neighbors = k_neighbors,
  n_variable_features = n_variable_features
)
saveRDS(train_transforms, file.path(OUTPUT_METACELLS_DIR, "train_transforms.rds"))
cat("[OK] Saved train_transforms.rds\n")

# Save smoothed training data
# Smoothed training matrices, embeddings and settings saved as smoothed_train.rds
train_output <- list(
  rna_log1p = smoothed_train$rna_log1p,
  target_rna_log1p = smoothed_train$target_rna_log1p,
  rna_lib = smoothed_train$rna_lib,
  atac_counts = smoothed_train$atac_counts,
  atac_lib = smoothed_train$atac_lib,
  atac_log1p = smoothed_train$atac_log1p,
  rna_pca = rna_scores_train,
  atac_lsi = atac_scores_train,
  joint_space = joint_train,
  smoothing = COMBINED_SMOOTHING,
  cells = train_cells,
  split_name = "train",
  processing_seed = seed,
  k_smooth = k_neighbors,
  pca_dims = pca_dims
)
saveRDS(train_output, file.path(OUTPUT_METACELLS_DIR, "smoothed_train.rds"))
cat("[OK] Saved smoothed_train.rds\n")

# ============================================================================
# PROCESS VALIDATION AND TEST DATA
# ============================================================================
cat("\n=== Processing VALIDATION and TEST data ===\n")

train_transforms <- readRDS(file.path(OUTPUT_METACELLS_DIR, "train_transforms.rds"))

for (split_name in c("validation", "test")) {
  cat(sprintf("\n--- Processing %s ---\n", toupper(split_name)))
  
  # Cells of the split
  split_cells <- colnames(seurat_obj)[seurat_obj$data_split == split_name]
  seurat_split <- seurat_obj[, split_cells]
  
  cat(sprintf("%s cells: %d\n", split_name, length(split_cells)))
  
  # Ensure data is sparse and normalized
  DefaultAssay(seurat_split) <- "RNA"
  seurat_split <- normalize_rna(seurat_split)
  
  # RNA and ATAC counts as sparse matrices
  rc <- GetAssayData(seurat_split, assay = "RNA", layer = "counts")
  if (!inherits(rc, "dgCMatrix")) {
    seurat_split <- SetAssayData(seurat_split, assay = "RNA", layer = "counts", new.data = as(rc, "dgCMatrix"))
  }
  
  ac <- GetAssayData(seurat_split, assay = "ATAC", layer = "counts")
  if (!inherits(ac, "dgCMatrix")) {
    seurat_split <- SetAssayData(seurat_split, assay = "ATAC", layer = "counts", new.data = as(ac, "dgCMatrix"))
  }
  
  # PROJECT into training PCA space
  cat(sprintf("[INFO] Projecting %s RNA into TRAINING PCA space...\n", split_name))
  rna_scores_split <- project_rna_pca(seurat_split, train_transforms$rna_fit)
  rownames(rna_scores_split) <- split_cells
  cat(sprintf("  Projected using %d genes\n", nrow(train_transforms$rna_fit$rotation)))
  
  # PROJECT into training LSI space
  cat(sprintf("[INFO] Projecting %s ATAC into TRAINING LSI space...\n", split_name))
  atac_scores_split <- project_atac_lsi_signac(seurat_split, train_transforms$atac_fit, assay = "ATAC")
  rownames(atac_scores_split) <- split_cells
  cat(sprintf("  Projected using %d peaks\n", nrow(train_transforms$atac_fit$feature_loadings)))
  
  # Apply TRAINING z-score parameters
  cat("[INFO] Applying training z-score normalization...\n")
  rna_split_z <- z_apply_cols(rna_scores_split, train_transforms$rna_zs$mu, train_transforms$rna_zs$sd)
  atac_split_z <- z_apply_cols(atac_scores_split, train_transforms$atac_zs$mu, train_transforms$atac_zs$sd)
  
  # Create joint space
  joint_split <- cbind(rna_split_z, atac_split_z)
  cat(sprintf("Joint space: %d cells × %d dimensions\n", nrow(joint_split), ncol(joint_split)))
  
  # Build k-NN smoothing matrix WITHIN this split (prevents data leakage)
  cat(sprintf("[INFO] Building k-NN within %s cells (k=%d, no training data)...\n", split_name, k_neighbors))
  A_smooth_split <- build_knn_smooth(joint_split, split_cells, k_smooth = k_neighbors, seed = seed)
  
  # Neighbors per cell
  neighbors_per_cell <- Matrix::rowSums(A_smooth_split > 0)
  cat(sprintf("k-NN stats: mean=%.1f, min=%d, max=%d neighbors\n",
              mean(neighbors_per_cell), min(neighbors_per_cell), max(neighbors_per_cell)))
  
  # Smooth using ONLY cells from this split
  cat(sprintf("[INFO] Smoothing %s expression...\n", split_name))
  rna_counts_split <- GetAssayData(seurat_split, assay = "RNA", layer = "counts")
  atac_counts_split <- GetAssayData(seurat_split, assay = "ATAC", layer = "counts")
  
  smoothed_split <- smooth_modalities(rna_counts_split, atac_counts_split, A_smooth_split,
                                      rna_scores_split, atac_split_z, split_cells)
  cat(sprintf("[OK] %s: %d cells smoothed (preserved all cells)\n", split_name, ncol(smoothed_split$rna_log1p)))

  # Save smoothed (metacell) data
  # Smoothed matrices, embeddings and settings of the split saved as smoothed_<split>.rds
  split_output <- list(
    rna_log1p = smoothed_split$rna_log1p,
    target_rna_log1p = smoothed_split$target_rna_log1p,
    rna_lib = smoothed_split$rna_lib,
    atac_counts = smoothed_split$atac_counts,
    atac_lib = smoothed_split$atac_lib,
    atac_log1p = smoothed_split$atac_log1p,
    rna_pca = rna_scores_split,
    atac_lsi = atac_scores_split,
    joint_space = joint_split,
    smoothing = COMBINED_SMOOTHING,
    cells = split_cells,
    split_name = split_name,
    processing_seed = seed,
    k_smooth = k_neighbors,
    pca_dims = pca_dims
  )
  saveRDS(split_output, file.path(OUTPUT_METACELLS_DIR, paste0("smoothed_", split_name, ".rds")))
  cat(sprintf("[OK] Saved smoothed_%s.rds\n", split_name))
}

# ============================================================================
# COMPLETION MESSAGE
# ============================================================================
# These Diagnostic plots help visualize the metacell creation process. They are not included in the manuscript but provide insights into the data structure and smoothing effects.
# ============================================================================
# DIAGNOSTIC PLOTS 
# ============================================================================
cat("\n=== Generating diagnostic plots ===\n\n")

# Create plots directory
plots_dir <- file.path(OUTPUT_METACELLS_DIR, "plots")
if (!dir.exists(plots_dir)) {
  dir.create(plots_dir, recursive = TRUE)
}

# Load all smoothed (metacell) data for plotting
# Smoothed outputs of all splits, read back for the plots
smoothed_train <- readRDS(file.path(OUTPUT_METACELLS_DIR, "smoothed_train.rds"))
smoothed_val <- readRDS(file.path(OUTPUT_METACELLS_DIR, "smoothed_validation.rds"))
smoothed_test <- readRDS(file.path(OUTPUT_METACELLS_DIR, "smoothed_test.rds"))

# Use publication-ready split colors (defined in theme section)
split_colors <- split_colors_pub

# ----------------------------------------------------------------------------
# PLOT 1: UMAP of Joint Space (if uwot is available)
# ----------------------------------------------------------------------------
cat("Creating UMAP visualizations...\n")

if (requireNamespace("uwot", quietly = TRUE)) {
  
  # Combine all joint spaces
  all_joint <- rbind(
    smoothed_train$joint_space,
    smoothed_val$joint_space,
    smoothed_test$joint_space
  )
  
  # Split label of each row
  all_splits <- c(
    rep("train", nrow(smoothed_train$joint_space)),
    rep("validation", nrow(smoothed_val$joint_space)),
    rep("test", nrow(smoothed_test$joint_space))
  )
  
  # Run UMAP on joint space
  set.seed(seed)
  umap_coords <- uwot::umap(all_joint, n_neighbors = 15, min_dist = 0.3, 
                            n_components = 2, verbose = FALSE)
  
  # UMAP coordinates with split labels
  umap_df <- data.frame(
    UMAP1 = umap_coords[, 1],
    UMAP2 = umap_coords[, 2],
    Split = factor(all_splits, levels = c("train", "validation", "test"))
  )
  
  # Plot 1a: UMAP colored by split
  p1a <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Split)) +
    geom_point(size = 0.5, alpha = 0.6) +
    scale_color_manual(values = split_colors) +
    labs(title = "UMAP of Joint RNA+ATAC Space",
         subtitle = sprintf("PCA: %d dims, LSI: %d dims (z-scored)", pca_dims, pca_dims),
         x = "UMAP 1", y = "UMAP 2") +
    theme_pub() +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
  
  # Saved as PNG and PDF
  save_plot(p1a, file.path(plots_dir, "01_umap_joint_space_by_split"), 
                        width = 8, height = 7)
  cat("  ✓ Saved UMAP by split (PNG + PDF)\n")
  
  # Plot 1b: UMAP split into facets
  p1b <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Split)) +
    geom_point(size = 0.5, alpha = 0.6) +
    scale_color_manual(values = split_colors) +
    facet_wrap(~Split, ncol = 3) +
    labs(title = "UMAP of Joint Space - Split Comparison",
         x = "UMAP 1", y = "UMAP 2") +
    theme_pub() +
    theme(legend.position = "none")
  
  save_plot(p1b, file.path(plots_dir, "02_umap_joint_space_faceted"), 
                        width = 12, height = 5)
  cat("  ✓ Saved UMAP faceted\n")
  
} else {
  cat("  [SKIP] uwot not installed - skipping UMAP plots\n")
}

# ----------------------------------------------------------------------------
# PLOT 2: PCA Variance Explained
# ----------------------------------------------------------------------------
cat("Creating PCA/LSI variance plots...\n")

# Get variance from PCA (if available in fit)
if (!is.null(train_transforms$rna_fit$train_scores)) {
  # Variance of each training PC: percentage and cumulative percentage
  pca_var <- apply(train_transforms$rna_fit$train_scores, 2, var)
  pca_var_pct <- 100 * pca_var / sum(pca_var)
  pca_cumvar <- cumsum(pca_var_pct)
  
  pca_df <- data.frame(
    PC = 1:length(pca_var_pct),
    Variance = pca_var_pct,
    Cumulative = pca_cumvar
  )
  
  # Bars per component with the cumulative line
  p2a <- ggplot(pca_df, aes(x = PC)) +
    geom_bar(aes(y = Variance), stat = "identity", fill = "#56B4E9", alpha = 0.8) +
    geom_line(aes(y = Cumulative), color = "#D55E00", linewidth = 1) +
    geom_point(aes(y = Cumulative), color = "#D55E00", size = 2) +
    scale_y_continuous(
      name = "Variance Explained (%)",
      sec.axis = sec_axis(~., name = "Cumulative Variance (%)")
    ) +
    labs(title = "RNA PCA Variance Explained",
         subtitle = sprintf("First %d components", pca_dims),
         x = "Principal Component") +
    theme_pub()
  
  save_plot(p2a, file.path(plots_dir, "03_pca_variance_explained"), 
                        width = 8, height = 5)
  cat("  ✓ Saved PCA variance plot (PNG + PDF)\n")
}

# LSI variance
if (!is.null(train_transforms$atac_fit$train_scores)) {
  # Variance of each training LSI component: percentage and cumulative percentage
  lsi_var <- apply(train_transforms$atac_fit$train_scores, 2, var)
  lsi_var_pct <- 100 * lsi_var / sum(lsi_var)
  lsi_cumvar <- cumsum(lsi_var_pct)
  
  lsi_df <- data.frame(
    LSI = 1:length(lsi_var_pct),
    Variance = lsi_var_pct,
    Cumulative = lsi_cumvar
  )
  
  # Bars per component with the cumulative line
  p2b <- ggplot(lsi_df, aes(x = LSI)) +
    geom_bar(aes(y = Variance), stat = "identity", fill = "#009E73", alpha = 0.8) +
    geom_line(aes(y = Cumulative), color = "#D55E00", linewidth = 1) +
    geom_point(aes(y = Cumulative), color = "#D55E00", size = 2) +
    scale_y_continuous(
      name = "Variance Explained (%)",
      sec.axis = sec_axis(~., name = "Cumulative Variance (%)")
    ) +
    labs(title = "ATAC LSI Variance Explained",
         subtitle = sprintf("Components 2-%d (1st excluded)", pca_dims),
         x = "LSI Component") +
    theme_pub()
  
  save_plot(p2b, file.path(plots_dir, "04_lsi_variance_explained"), 
                        width = 8, height = 5)
  cat("  ✓ Saved LSI variance plot (PNG + PDF)\n")
}

# ----------------------------------------------------------------------------
# PLOT 3: Split Cell Counts
# ----------------------------------------------------------------------------
cat("Creating split distribution plots...\n")

# Cells per split and percentage
split_counts <- data.frame(
  Split = c("train", "validation", "test"),
  Cells = c(length(smoothed_train$cells), 
            length(smoothed_val$cells), 
            length(smoothed_test$cells))
)
split_counts$Percentage <- 100 * split_counts$Cells / sum(split_counts$Cells)
split_counts$Split <- factor(split_counts$Split, levels = c("train", "validation", "test"))

# Bar per split labeled with count and percentage
p3 <- ggplot(split_counts, aes(x = Split, y = Cells, fill = Split)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", Cells, Percentage)), 
            vjust = -0.3, size = 4, fontface = "bold") +
  scale_fill_manual(values = split_colors) +
  labs(title = "Cell Distribution Across Data Splits",
       subtitle = sprintf("Total: %d cells", sum(split_counts$Cells)),
       x = NULL, y = "Number of Cells") +
  theme_pub() +
  theme(legend.position = "none") +
  ylim(0, max(split_counts$Cells) * 1.15)

save_plot(p3, file.path(plots_dir, "05_split_distribution"), 
          width = 6, height = 5)
cat("  ✓ Saved split distribution (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 4: k-NN Distance Distribution
# ----------------------------------------------------------------------------
cat("Creating k-NN distance plots...\n")

# Compute k-NN distances for training data
nn_train <- RANN::nn2(smoothed_train$joint_space, smoothed_train$joint_space, 
                      k = min(k_neighbors + 1, nrow(smoothed_train$joint_space)))
knn_dist_train <- nn_train$nn.dists[, -1]  # Exclude self

# Sample for validation/test
nn_val <- RANN::nn2(smoothed_val$joint_space, smoothed_val$joint_space, 
                    k = min(k_neighbors + 1, nrow(smoothed_val$joint_space)))
knn_dist_val <- nn_val$nn.dists[, -1]

nn_test <- RANN::nn2(smoothed_test$joint_space, smoothed_test$joint_space, 
                     k = min(k_neighbors + 1, nrow(smoothed_test$joint_space)))
knn_dist_test <- nn_test$nn.dists[, -1]

# Create distance dataframe (mean distance to k neighbors per cell)
# Mean distance to the k neighbors per cell, by split
dist_df <- data.frame(
  MeanDist = c(rowMeans(knn_dist_train), rowMeans(knn_dist_val), rowMeans(knn_dist_test)),
  Split = c(rep("train", nrow(knn_dist_train)), 
            rep("validation", nrow(knn_dist_val)), 
            rep("test", nrow(knn_dist_test)))
)
dist_df$Split <- factor(dist_df$Split, levels = c("train", "validation", "test"))

# Violin and box per split
p4 <- ggplot(dist_df, aes(x = Split, y = MeanDist, fill = Split)) +
  geom_violin(alpha = 0.7, trim = TRUE) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.5) +
  scale_fill_manual(values = split_colors) +
  labs(title = sprintf("k-NN Distance Distribution (k=%d)", k_neighbors),
       subtitle = "Mean Euclidean distance to k nearest neighbors in joint space",
       x = NULL, y = "Mean Distance to k Neighbors") +
  theme_pub() +
  theme(legend.position = "none")

save_plot(p4, file.path(plots_dir, "06_knn_distance_distribution"), 
                      width = 7, height = 5)
cat("  ✓ Saved k-NN distance distribution (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 5: Before/After Smoothing - Gene Expression Variance
# ----------------------------------------------------------------------------
cat("Creating smoothing effect plots...\n")

# Sample some genes for visualization
set.seed(seed)
sample_genes <- sample(rownames(smoothed_train$rna_log1p), min(1000, nrow(smoothed_train$rna_log1p)))

# Get original (unsmoothed) data for comparison
# Unsmoothed training RNA as log1p(CPM) for comparison
rna_original_train <- GetAssayData(seurat_obj[, smoothed_train$cells], assay = "RNA", layer = "counts")
rna_original_train <- log1p(t(t(rna_original_train) / (Matrix::colSums(rna_original_train) + 1e-8)) * 1e6)

# Calculate variance per gene
# Per-gene variance before and after smoothing
var_original <- apply(rna_original_train[sample_genes, ], 1, var)
var_smoothed <- apply(smoothed_train$rna_log1p[sample_genes, ], 1, var)

var_df <- data.frame(
  Original = var_original,
  Smoothed = var_smoothed
)

# Variance before vs after, with the diagonal
p5a <- ggplot(var_df, aes(x = Original, y = Smoothed)) +
  geom_point(alpha = 0.3, size = 1, color = "#0072B2") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#D55E00", linewidth = 0.8) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Effect of k-NN Smoothing on Gene Expression Variance",
       subtitle = sprintf("Training data (k=%d neighbors, %d genes sampled)", k_neighbors, length(sample_genes)),
       x = "Original Variance (log₁₀)", y = "Smoothed Variance (log₁₀)") +
  theme_pub()

save_plot(p5a, file.path(plots_dir, "07_smoothing_variance_comparison"), 
                      width = 7, height = 6)
cat("  ✓ Saved smoothing variance comparison (PNG + PDF)\n")

# Variance reduction histogram
# Variance reduction (%) per gene
var_reduction <- (var_original - var_smoothed) / var_original * 100
var_red_df <- data.frame(Reduction = var_reduction[is.finite(var_reduction)])

# Histogram with the median marked
p5b <- ggplot(var_red_df, aes(x = Reduction)) +
  geom_histogram(bins = 50, fill = "#0072B2", color = "white", alpha = 0.8) +
  geom_vline(xintercept = median(var_red_df$Reduction), color = "#D55E00", 
             linetype = "dashed", linewidth = 1) +
  annotate("text", x = median(var_red_df$Reduction), y = Inf, 
           label = sprintf("Median: %.1f%%", median(var_red_df$Reduction)),
           vjust = 2, hjust = -0.1, color = "#D55E00", fontface = "bold", size = 4) +
  labs(title = "Variance Reduction from k-NN Smoothing",
       subtitle = "Positive values indicate variance reduction (smoothing effect)",
       x = "Variance Reduction (%)", y = "Number of Genes") +
  theme_pub()

save_plot(p5b, file.path(plots_dir, "08_variance_reduction_histogram"), 
                      width = 7, height = 5)
cat("  ✓ Saved variance reduction histogram (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 5c-5g: Additional Original vs Smoothed Comparisons
# ----------------------------------------------------------------------------
cat("Creating additional original vs smoothed comparison plots...\n")

# PLOT 5c: Side-by-side scatter for top variable genes (individual gene examples)
# Select top 6 most variable genes for visualization
top_var_genes <- names(sort(var_original, decreasing = TRUE))[1:6]

scatter_list <- list()
# Original vs smoothed per cell, one panel per gene
for (i in seq_along(top_var_genes)) {
  gene <- top_var_genes[i]
  gene_df <- data.frame(
    Original = as.numeric(rna_original_train[gene, ]),
    Smoothed = as.numeric(smoothed_train$rna_log1p[gene, ])
  )
  
  scatter_list[[i]] <- ggplot(gene_df, aes(x = Original, y = Smoothed)) +
    geom_point(alpha = 0.3, size = 0.8, color = "#0072B2") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#D55E00", linewidth = 0.5) +
    labs(title = gene, x = "Original", y = "Smoothed") +
    theme_pub(base_size = 10)
}

# Combine into grid
# Panels in a 3 x 2 grid with a title row
p5c <- cowplot::plot_grid(plotlist = scatter_list, ncol = 3, nrow = 2)
p5c <- cowplot::plot_grid(
  cowplot::ggdraw() + cowplot::draw_label("Original vs Smoothed Expression: Top Variable Genes", 
                                           fontface = "bold", size = 14),
  p5c, ncol = 1, rel_heights = c(0.08, 0.92)
)

save_plot(p5c, file.path(plots_dir, "08a_original_vs_smoothed_top_genes"), 
                      width = 10, height = 7)
cat("  ✓ Saved original vs smoothed top genes scatter (PNG + PDF)\n")

# PLOT 5d: Density comparison for expression distributions
# Sample 3 genes: high, medium, low variance
# Genes of high, medium and low variance
sorted_var <- sort(var_original, decreasing = TRUE)
gene_high <- names(sorted_var)[1]
gene_med <- names(sorted_var)[floor(length(sorted_var)/2)]
gene_low <- names(sorted_var)[length(sorted_var) - 10]  # Avoid zero-variance genes

# Expression of the three genes before and after smoothing
density_df <- rbind(
  data.frame(
    Expression = as.numeric(rna_original_train[gene_high, ]),
    Gene = gene_high,
    Type = "Original"
  ),
  data.frame(
    Expression = as.numeric(smoothed_train$rna_log1p[gene_high, ]),
    Gene = gene_high,
    Type = "Smoothed"
  ),
  data.frame(
    Expression = as.numeric(rna_original_train[gene_med, ]),
    Gene = gene_med,
    Type = "Original"
  ),
  data.frame(
    Expression = as.numeric(smoothed_train$rna_log1p[gene_med, ]),
    Gene = gene_med,
    Type = "Smoothed"
  ),
  data.frame(
    Expression = as.numeric(rna_original_train[gene_low, ]),
    Gene = gene_low,
    Type = "Original"
  ),
  data.frame(
    Expression = as.numeric(smoothed_train$rna_log1p[gene_low, ]),
    Gene = gene_low,
    Type = "Smoothed"
  )
)

# Facet labels with the variance level
density_df$Gene <- factor(density_df$Gene, levels = c(gene_high, gene_med, gene_low),
                          labels = c(paste0(gene_high, "\n(High var)"),
                                     paste0(gene_med, "\n(Med var)"),
                                     paste0(gene_low, "\n(Low var)")))

# Density per gene, original vs smoothed
p5d <- ggplot(density_df, aes(x = Expression, fill = Type, color = Type)) +
  geom_density(alpha = 0.4, linewidth = 0.8) +
  facet_wrap(~Gene, scales = "free", ncol = 3) +
  scale_fill_manual(values = c("Original" = "#D55E00", "Smoothed" = "#0072B2")) +
  scale_color_manual(values = c("Original" = "#D55E00", "Smoothed" = "#0072B2")) +
  labs(title = "Expression Density: Original vs Smoothed",
       subtitle = "Smoothing reduces sparsity and noise, especially for high-variance genes",
       x = "log₁p(CPM)", y = "Density") +
  theme_pub() +
  theme(legend.position = "bottom")

save_plot(p5d, file.path(plots_dir, "08b_expression_density_comparison"), 
                      width = 11, height = 5)
cat("  ✓ Saved expression density comparison (PNG + PDF)\n")

# PLOT 5e: Zero proportion before/after smoothing
# Share of zero values per gene before and after smoothing
zero_prop_original <- rowMeans(rna_original_train[sample_genes, ] == 0)
zero_prop_smoothed <- rowMeans(smoothed_train$rna_log1p[sample_genes, ] == 0)

zero_df <- data.frame(
  Original = zero_prop_original,
  Smoothed = zero_prop_smoothed
)

# Zero share before vs after, with the diagonal and the mean shares
p5e <- ggplot(zero_df, aes(x = Original, y = Smoothed)) +
  geom_point(alpha = 0.3, size = 1, color = "#009E73") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#D55E00", linewidth = 0.8) +
  labs(title = "Dropout Reduction from k-NN Smoothing",
       subtitle = "Proportion of zero-expression cells per gene",
       x = "Original Zero Proportion", y = "Smoothed Zero Proportion") +
  theme_pub() +
  annotate("text", x = 0.8, y = 0.2, 
           label = sprintf("Mean reduction:\n%.1f%% → %.1f%%", 
                           mean(zero_prop_original)*100, mean(zero_prop_smoothed)*100),
           hjust = 0.5, size = 4, fontface = "bold", color = "#009E73")

save_plot(p5e, file.path(plots_dir, "08c_dropout_reduction"), 
                      width = 7, height = 6)
cat("  ✓ Saved dropout reduction plot (PNG + PDF)\n")

# PLOT 5f: Mean expression preservation check
# Mean per gene before and after smoothing; their correlation
mean_original <- rowMeans(rna_original_train[sample_genes, ])
mean_smoothed <- rowMeans(smoothed_train$rna_log1p[sample_genes, ])

mean_df <- data.frame(
  Original = mean_original,
  Smoothed = mean_smoothed
)

cor_mean <- cor(mean_original, mean_smoothed)

# Means before vs after, with the diagonal and a linear fit
p5f <- ggplot(mean_df, aes(x = Original, y = Smoothed)) +
  geom_point(alpha = 0.3, size = 1, color = "#E69F00") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#D55E00", linewidth = 0.8) +
  geom_smooth(method = "lm", se = FALSE, color = "#0072B2", linewidth = 0.8) +
  labs(title = "Mean Expression Preservation",
       subtitle = sprintf("Correlation: r = %.4f (smoothing preserves mean structure)", cor_mean),
       x = "Original Mean Expression", y = "Smoothed Mean Expression") +
  theme_pub()

save_plot(p5f, file.path(plots_dir, "08d_mean_expression_preservation"), 
                      width = 7, height = 6)
cat("  ✓ Saved mean expression preservation plot (PNG + PDF)\n")

# PLOT 5g: Heatmap of top genes before/after (side by side)
cat("Creating expression heatmaps (original vs smoothed)...\n")

# Select top 50 variable genes
top50_genes <- names(sort(var_original, decreasing = TRUE))[1:50]

# Sample 200 cells for visualization
set.seed(seed)
sample_cells <- sample(smoothed_train$cells, min(200, length(smoothed_train$cells)))

# Get expression matrices
# Expression of the 50 genes in the sampled cells, z-scored per gene
orig_mat <- as.matrix(rna_original_train[top50_genes, sample_cells])
smooth_mat <- as.matrix(smoothed_train$rna_log1p[top50_genes, sample_cells])

# Scale for heatmap
orig_scaled <- t(scale(t(orig_mat)))
smooth_scaled <- t(scale(t(smooth_mat)))

# Create heatmap data frames
# Long format, one row per gene and cell, labeled original or smoothed
orig_hm_df <- reshape2::melt(orig_scaled)
colnames(orig_hm_df) <- c("Gene", "Cell", "Expression")
orig_hm_df$Type <- "Original"

smooth_hm_df <- reshape2::melt(smooth_scaled)
colnames(smooth_hm_df) <- c("Gene", "Cell", "Expression")
smooth_hm_df$Type <- "Smoothed"

hm_df <- rbind(orig_hm_df, smooth_hm_df)
hm_df$Type <- factor(hm_df$Type, levels = c("Original", "Smoothed"))

# Clip extreme values for visualization
hm_df$Expression <- pmax(pmin(hm_df$Expression, 3), -3)

# Tiles per gene and cell, original and smoothed side by side
p5g <- ggplot(hm_df, aes(x = Cell, y = Gene, fill = Expression)) +
  geom_tile() +
  facet_wrap(~Type, ncol = 2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", 
                       midpoint = 0, limits = c(-3, 3),
                       name = "Scaled\nExpression") +
  labs(title = "Expression Heatmap: Original vs Smoothed",
       subtitle = sprintf("Top 50 variable genes × %d cells (z-scored)", length(sample_cells)),
       x = "Cells", y = "Genes") +
  theme_pub(base_size = 10) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 5))

save_plot(p5g, file.path(plots_dir, "08e_expression_heatmap_comparison"), 
                      width = 14, height = 10)
cat("  ✓ Saved expression heatmap comparison (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 6: RNA vs ATAC Correlation in Joint Space
# ----------------------------------------------------------------------------
cat("Creating RNA-ATAC correlation plots...\n")

# Calculate correlation between RNA PCA and ATAC LSI (first few components)
n_comp_plot <- min(5, pca_dims)

# First components of RNA PCA and ATAC LSI; correlation of every pair
rna_pca_train <- smoothed_train$rna_pca[, 1:n_comp_plot]
atac_lsi_train <- smoothed_train$atac_lsi[, 1:n_comp_plot]

cor_matrix <- cor(rna_pca_train, atac_lsi_train)

# One row per PC-LSI pair
cor_df <- expand.grid(
  RNA_PC = paste0("PC", 1:n_comp_plot),
  ATAC_LSI = paste0("LSI", 1:n_comp_plot)
)
cor_df$Correlation <- as.vector(cor_matrix)

# Tiles labeled with the correlation
p6 <- ggplot(cor_df, aes(x = RNA_PC, y = ATAC_LSI, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 4, fontface = "bold") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", 
                       midpoint = 0, limits = c(-1, 1),
                       name = "Correlation") +
  labs(title = "RNA PCA vs ATAC LSI Correlation",
       subtitle = "Cross-modality relationships in joint space",
       x = "RNA Principal Component", y = "ATAC LSI Component") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p6, file.path(plots_dir, "09_rna_atac_correlation_heatmap"), 
                      width = 7, height = 6)
cat("  ✓ Saved RNA-ATAC correlation heatmap (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# PLOT 7: Summary Parameters Panel
# ----------------------------------------------------------------------------
cat("Creating summary panel...\n")

# Text of the parameter panel
summary_text <- paste0(
  "METACELL CREATION PARAMETERS\n\n",
  "Dimensionality Reduction:\n",
  sprintf("  - RNA PCA dimensions: %d\n", pca_dims),
  sprintf("  - ATAC LSI dimensions: %d\n", pca_dims),
  sprintf("  - Variable features: %d\n\n", n_variable_features),
  "k-NN Smoothing:\n",
  sprintf("  - k neighbors: %d\n", k_neighbors),
  sprintf("  - Random seed: %d\n\n", seed),
  "Data Splits:\n",
  sprintf("  - Training cells: %d\n", length(smoothed_train$cells)),
  sprintf("  - Validation cells: %d\n", length(smoothed_val$cells)),
  sprintf("  - Test cells: %d\n", length(smoothed_test$cells)),
  sprintf("  - Total cells: %d", 
          length(smoothed_train$cells) + length(smoothed_val$cells) + length(smoothed_test$cells))
)

# Text-only plot of the parameters
p7 <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = summary_text, 
           hjust = 0.5, vjust = 0.5, size = 4, family = "mono") +
  theme_void() +
  theme(plot.margin = margin(20, 20, 20, 20),
        plot.background = element_rect(fill = "white", color = NA))

save_plot(p7, file.path(plots_dir, "10_summary_parameters"), 
                      width = 6, height = 5)
cat("  ✓ Saved summary parameters (PNG + PDF)\n")

# ----------------------------------------------------------------------------
# COMBINED PDF REPORT (Vector Graphics)
# ----------------------------------------------------------------------------
cat("\nCreating combined PDF report...\n")

# All plots in one PDF report
cairo_pdf(file.path(plots_dir, "Step_030_Metacell_Report.pdf"), width = 10, height = 8)

# Title page
plot.new()
text(0.5, 0.6, "Step 030: Metacell Creation Report", cex = 2, font = 2)
text(0.5, 0.45, sprintf("Sample: %s", SAMPLE_NAME), cex = 1.4)
text(0.5, 0.35, sprintf("Date: %s", Sys.Date()), cex = 1.2)
text(0.5, 0.25, "Ready Figures", cex = 1, font = 3)

# Print plots
if (exists("p1a")) print(p1a)
if (exists("p1b")) print(p1b)
if (exists("p2a")) print(p2a)
if (exists("p2b")) print(p2b)
print(p3)
print(p4)
print(p5a)
print(p5b)
if (exists("p5c")) print(p5c)
if (exists("p5d")) print(p5d)
if (exists("p5e")) print(p5e)
if (exists("p5f")) print(p5f)
if (exists("p5g")) print(p5g)
print(p6)
print(p7)

dev.off()
cat("  ✓ Saved combined PDF report (vector graphics)\n")

cat("\n")
cat("plots saved to:", plots_dir, "\n")
cat("  - Each plot saved as both .png (600 dpi) and .pdf (vector)\n")
cat("  - Combined report: Step_030_Metacell_Report.pdf\n")

# ============================================================================
# COMPLETION MESSAGE (FINAL)
# ============================================================================
cat("\n")
# Completion banner, parameters and outputs
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 030 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")

cat("k-NN smoothing completed for all data splits\n\n")

cat("Parameters:\n")
cat(sprintf("  - k = %d neighbors\n", k_neighbors))
cat(sprintf("  - PCA/LSI dims = %d\n", pca_dims))
cat(sprintf("  - Variable genes = %d\n", n_variable_features))
cat(sprintf("  - Random seed = %d\n\n", seed))

cat("Key features:\n")
cat("  ✓ Training: Built PCA/LSI transformations from scratch\n")
cat("  ✓ Val/Test: Projected into training coordinate system\n")
cat("  ✓ Val/Test: Smoothed only among val/test cells (no data leakage)\n")
cat("  ✓ All cells preserved (1-to-1 mapping, no aggregation)\n")
cat("  ✓ plots (PNG + PDF)\n\n")

cat("Output files:\n")
cat("  - train_transforms.rds (PCA/LSI/z-score parameters)\n")
cat("  - smoothed_train.rds (smoothed training data + coordinates)\n")
cat("  - smoothed_validation.rds (smoothed validation data + coordinates)\n")
cat("  - smoothed_test.rds (smoothed test data + coordinates)\n\n")

cat("Diagnostic plots (in plots/ subdirectory, PNG + PDF formats):\n")
cat("  01 - UMAP of joint space by split\n")
cat("  02 - UMAP faceted by split\n")
cat("  03 - PCA variance explained\n")
cat("  04 - LSI variance explained\n")
cat("  05 - Split distribution bar chart\n")
cat("  06 - k-NN distance distribution\n")
cat("  07 - Smoothing variance comparison (original vs smoothed)\n")
cat("  08 - Variance reduction histogram\n")
cat("  08a - Original vs smoothed: top variable genes scatter\n")
cat("  08b - Expression density comparison (original vs smoothed)\n")
cat("  08c - Dropout reduction plot\n")
cat("  08d - Mean expression preservation\n")
cat("  08e - Expression heatmap comparison\n")
cat("  09 - RNA-ATAC correlation heatmap\n")
cat("  10 - Summary parameters\n")
cat("  + Combined PDF report (vector graphics)\n\n")

cat("Output directory:", OUTPUT_METACELLS_DIR, "\n\n")

cat("Next step: Run 04_feature_extraction.R\n")
