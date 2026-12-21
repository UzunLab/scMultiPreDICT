# ============================================================================
# Step 02b: Select Target Genes for Prediction
# ============================================================================
# Purpose: Select random non-HVG genes to use as prediction targets
# This runs AFTER Step_020 (splitting) but BEFORE Step_040 (feature extraction)
#
# Two gene sets are used for prediction:
#   1. HVG - Highly variable genes (selected by yourself or use precomputed list)
#   2. Random - Non-HVG genes with reasonable expression (selected here or use precomputed list)
#
# Strategy:
# - Exclude highly variable genes (HVGs) used for PCA/dimensionality reduction
# - Select genes with reasonable expression levels
# - Avoid very rare or very sparse genes
# - Save gene list for downstream prediction tasks
#
# Input: Seurat object with split labels from Step_020
# Output: Target gene list (text file) and summary (CSV)
#
# Usage:
#   Rscript 02b_select_target_genes.R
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
  library(Signac)
  library(Matrix)
  library(ggplot2)
  library(GenomicRanges)
  library(GenomeInfoDb)
})

# Gene-range helpers (collapse_to_gene_ranges)
source(file.path(REPO_DIR, "shared", "R", "gene_annotation_utils.R"))

# Create output directories
create_output_directories()

# Set seed for reproducibility
set.seed(SEED_TARGET_GENES)

cat("\n")
# Step banner
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 035: Select Target Genes for Prediction\n")
cat("=", rep("=", 70), "\n\n", sep = "")

# Selection parameters
cat("Parameters:\n")
cat(sprintf("  Number of random target genes: %d\n", N_RANDOM_TARGET_GENES))
cat(sprintf("  Detection rate range: %.0f%% - %.0f%%\n", TARGET_MIN_DETECTION, TARGET_MAX_DETECTION))
cat(sprintf("  Minimum mean expression: %.2f\n", TARGET_MIN_MEAN_EXPR))
cat(sprintf("  Random seed: %d\n\n", SEED_TARGET_GENES))

# ============================================================================
# LOAD DATA
# ============================================================================
cat("=== Loading Seurat object ===\n\n")

# Seurat object with split labels from Step 02
input_file <- file.path(
  OUTPUT_SPLITS_DIR,
  paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds")
)

if (!file.exists(input_file)) {
  stop(sprintf("ERROR: Input file not found: %s\nPlease run Step_020 first.", input_file))
}

cat(sprintf("Loading: %s\n", input_file))
seurat_obj <- readRDS(input_file)

cat(sprintf("Total cells: %d\n", ncol(seurat_obj)))
cat(sprintf("Total genes: %d\n", nrow(seurat_obj[["RNA"]])))

# ============================================================================
# GET TRAINING CELLS ONLY
# ============================================================================
# We compute statistics on training data only to avoid data leakage
train_cells <- colnames(seurat_obj)[seurat_obj$data_split == "train"]
seurat_train <- seurat_obj[, train_cells]

cat(sprintf("Training cells: %d\n\n", length(train_cells)))

# ============================================================================
# FIND HIGHLY VARIABLE GENES (to exclude)
# ============================================================================
cat("=== Finding highly variable genes ===\n\n")

DefaultAssay(seurat_train) <- "RNA"
seurat_train <- NormalizeData(seurat_train, verbose = FALSE)
seurat_train <- FindVariableFeatures(seurat_train, nfeatures = N_VARIABLE_FEATURES, verbose = FALSE)

hvgs <- VariableFeatures(seurat_train)
cat(sprintf("HVGs (excluded from random selection): %d\n", length(hvgs)))

# Get all genes
all_genes <- rownames(seurat_train[["RNA"]])

# Exclude HVGs
non_hvgs <- setdiff(all_genes, hvgs)
cat(sprintf("Non-HVG genes available: %d\n\n", length(non_hvgs)))

# ============================================================================
# SELECT HVG TARGET GENES (with ATAC peak validation)
# ============================================================================
# HVGs are ranked by variability (most variable first). We keep the top N that
# also have >= MIN_PEAKS_PER_GENE variable ATAC peaks within ± HVG_WINDOW_KB
# of their TSS, confirming they have accessible chromatin signal nearby.
# Training cells only — consistent with no-leakage policy.
# ============================================================================
cat("=== Selecting HVG target genes with ATAC peak validation ===\n\n")
cat(sprintf("  HVGs to consider     : %d (top %d)\n", length(hvgs), N_VARIABLE_FEATURES))
cat(sprintf("  TSS window           : +/- %d kb\n", HVG_WINDOW_KB))
cat(sprintf("  Peak quantile cutoff : %s\n", HVG_PEAK_QUANTILE_CUTOFF))
cat(sprintf("  Min variable peaks   : %d\n", MIN_PEAKS_PER_GENE))
cat(sprintf("  Target HVGs to select: %d\n\n", N_HVG_GENES))

# Find variable ATAC peaks on training cells
DefaultAssay(seurat_train) <- "ATAC"
seurat_train <- FindTopFeatures(
  seurat_train,
  assay    = "ATAC",
  min.cutoff = HVG_PEAK_QUANTILE_CUTOFF,
  verbose  = FALSE
)
variable_peaks <- VariableFeatures(seurat_train)

# No variable peaks at the cutoff: all peaks used (cutoff q0)
if (length(variable_peaks) == 0) {
  cat("WARNING: No variable peaks with cutoff", HVG_PEAK_QUANTILE_CUTOFF,
      "— retrying with 'q0'...\n")
  seurat_train <- FindTopFeatures(seurat_train, assay = "ATAC",
                                  min.cutoff = "q0", verbose = FALSE)
  variable_peaks <- VariableFeatures(seurat_train)
}
cat(sprintf("Variable ATAC peaks: %d\n\n", length(variable_peaks)))

# Restore RNA as default for the rest of the script
DefaultAssay(seurat_train) <- "RNA"

# Get peak ranges and gene annotations from the ATAC assay
# (annotations were set during Step 01 QC — no need to re-extract from EnsDb)
peak_ranges     <- granges(seurat_train[["ATAC"]])
gene_annotation <- Annotation(seurat_train[["ATAC"]])

# Peak names from the assay row names when the ranges are unnamed
if (is.null(names(peak_ranges)) || any(is.na(names(peak_ranges)))) {
  names(peak_ranges) <- rownames(seurat_train[["ATAC"]])
}

# Harmonise seqlevels between peaks and annotations
seqlevelsStyle(gene_annotation) <- seqlevelsStyle(peak_ranges)
peak_ranges     <- keepStandardChromosomes(peak_ranges,     pruning.mode = "coarse")
gene_annotation <- keepStandardChromosomes(gene_annotation, pruning.mode = "coarse")
common_seqlevels <- intersect(seqlevels(peak_ranges), seqlevels(gene_annotation))
peak_ranges      <- keepSeqlevels(peak_ranges,      common_seqlevels, pruning.mode = "coarse")
gene_annotation  <- keepSeqlevels(gene_annotation, common_seqlevels, pruning.mode = "coarse")

# Subset annotations to HVGs only
hvg_annot_idx    <- which(!is.na(gene_annotation$gene_name) &
                             gene_annotation$gene_name %in% hvgs)
gene_annot_hvg   <- gene_annotation[hvg_annot_idx]

# No annotated HVGs: empty HVG results
if (length(gene_annot_hvg) == 0) {
  warning("None of the HVGs have genomic annotations. HVG target selection skipped.")
  hvg_target_genes    <- character(0)
  hvg_peak_df         <- data.frame()
  passing_hvgs_ranked <- character(0)

} else {
  # One gene-level range per HVG
  gene_annot_hvg   <- collapse_to_gene_ranges(gene_annot_hvg)

  # HVGs without an annotation reported
  missing_annot <- setdiff(hvgs, gene_annot_hvg$gene_name)
  cat(sprintf("HVGs with genomic annotation : %d / %d\n",
              length(gene_annot_hvg), length(hvgs)))
  if (length(missing_annot) > 0) {
    cat(sprintf("HVGs missing annotation      : %d\n", length(missing_annot)))
  }

  # Build ± HVG_WINDOW_KB windows around each HVG TSS
  window_bp    <- HVG_WINDOW_KB * 1000
  gene_windows <- promoters(gene_annot_hvg,
                             upstream   = window_bp,
                             downstream = window_bp)
  names(gene_windows) <- gene_annot_hvg$gene_name

  # Count variable peaks per gene window
  hits <- findOverlaps(peak_ranges, gene_windows, ignore.strand = TRUE)
  peak_names_all <- names(peak_ranges)
  # Peaks overlapping each gene window, kept if variable
  gene_to_var_peaks <- split(
    peak_names_all[queryHits(hits)],
    names(gene_windows)[subjectHits(hits)]
  )
  gene_to_var_peaks <- lapply(gene_to_var_peaks, intersect, variable_peaks)

  # Variable-peak count per HVG window (0 when none)
  peaks_per_hvg <- setNames(integer(length(gene_windows)), names(gene_windows))
  if (length(gene_to_var_peaks) > 0) {
    peaks_per_hvg[names(gene_to_var_peaks)] <- lengths(gene_to_var_peaks)
  }

  # Build summary table ranked by HVG variability order
  hvg_peak_df <- data.frame(
    gene                    = hvgs,
    hvg_rank                = seq_along(hvgs),
    passed_gene_expr_filter = TRUE,
    has_annotation          = hvgs %in% gene_annot_hvg$gene_name,
    n_variable_peaks        = as.integer(peaks_per_hvg[hvgs]),
    stringsAsFactors        = FALSE
  )
  hvg_peak_df$n_variable_peaks[is.na(hvg_peak_df$n_variable_peaks)] <- 0L
  # Pass = annotated with at least MIN_PEAKS_PER_GENE variable peaks; status label per gene
  hvg_peak_df$passes_peak_threshold <- hvg_peak_df$has_annotation &
                                       hvg_peak_df$n_variable_peaks >= MIN_PEAKS_PER_GENE
  hvg_peak_df$peak_filter_status <- ifelse(
    !hvg_peak_df$has_annotation, "missing_annotation",
    ifelse(hvg_peak_df$passes_peak_threshold, "pass", "fail_peak_threshold")
  )

  # Passing HVGs in variability order; the top N_HVG_GENES are the targets
  passing_hvgs_ranked <- hvg_peak_df$gene[hvg_peak_df$passes_peak_threshold]
  hvg_target_genes    <- head(passing_hvgs_ranked, N_HVG_GENES)

  # Rank among passing HVGs; selected flag
  hvg_peak_df$selection_rank_if_passed <- match(hvg_peak_df$gene, passing_hvgs_ranked)
  hvg_peak_df$selected_for_prediction  <- hvg_peak_df$gene %in% hvg_target_genes

  # Pass and selection counts
  cat(sprintf("\nHVG peak threshold results:\n"))
  cat(sprintf("  Passing (>= %d peaks): %d / %d (%.1f%%)\n",
              MIN_PEAKS_PER_GENE,
              sum(hvg_peak_df$passes_peak_threshold),
              sum(hvg_peak_df$has_annotation),
              100 * sum(hvg_peak_df$passes_peak_threshold) /
                max(sum(hvg_peak_df$has_annotation), 1)))
  cat(sprintf("  Selected top %d HVG targets: %d\n\n",
              N_HVG_GENES, length(hvg_target_genes)))

  # Warning when fewer HVGs pass than requested
  if (length(hvg_target_genes) < N_HVG_GENES) {
    warning(sprintf(paste(
      "Only %d HVGs passed the peak threshold (requested %d).",
      "Consider reducing HVG_WINDOW_KB or MIN_PEAKS_PER_GENE in config."),
      length(hvg_target_genes), N_HVG_GENES))
  }
}

# ============================================================================
# CALCULATE GENE STATISTICS (random gene selection)
# ============================================================================
cat("=== Calculating gene statistics ===\n\n")

# Training RNA counts; non-HVG subset
rna_counts <- GetAssayData(seurat_train, assay = "RNA", layer = "counts")
rna_counts_non_hvg <- rna_counts[non_hvgs, , drop = FALSE]

# Add detection_pct to hvg_peak_df — rna_counts (all genes) is first available here
hvg_detection_pct <- 100 * Matrix::rowSums(rna_counts[hvgs, , drop = FALSE] > 0) /
                     ncol(seurat_train)
# Detection rate (%) added to the HVG table
if (nrow(hvg_peak_df) > 0) {
  hvg_peak_df$detection_pct <- unname(
    hvg_detection_pct[match(hvg_peak_df$gene, names(hvg_detection_pct))]
  )
}

# Compute detection rate (% cells expressing the gene) and mean expression
detection_rate <- Matrix::rowMeans(rna_counts_non_hvg > 0) * 100
mean_expression <- Matrix::rowMeans(rna_counts_non_hvg)

# Create statistics dataframe for all non-HVG genes
gene_stats <- data.frame(
  gene = non_hvgs,
  detection_rate = detection_rate,
  mean_expression = mean_expression,
  stringsAsFactors = FALSE
)

# Range of detection rate and mean expression
cat(sprintf("Gene statistics computed for %d non-HVG genes\n", nrow(gene_stats)))
cat(sprintf("  Detection rate - range: %.1f%% - %.1f%%\n", 
            min(gene_stats$detection_rate), max(gene_stats$detection_rate)))
cat(sprintf("  Mean expression - range: %.4f - %.2f\n\n",
            min(gene_stats$mean_expression), max(gene_stats$mean_expression)))

# ============================================================================
# FILTER ELIGIBLE GENES
# ============================================================================
cat("=== Filtering eligible genes ===\n\n")

# Apply filters
eligible_mask <- gene_stats$detection_rate >= TARGET_MIN_DETECTION &
                 gene_stats$detection_rate <= TARGET_MAX_DETECTION &
                 gene_stats$mean_expression >= TARGET_MIN_MEAN_EXPR

eligible_genes <- gene_stats$gene[eligible_mask]

# Criteria and eligible count
cat(sprintf("Eligibility criteria:\n"))
cat(sprintf("  Detection rate: %.0f%% - %.0f%%\n", TARGET_MIN_DETECTION, TARGET_MAX_DETECTION))
cat(sprintf("  Mean expression: > %.2f\n", TARGET_MIN_MEAN_EXPR))
n_eligible_expression <- length(eligible_genes)  # saved for filtering summary
random_pool_df        <- data.frame()            # populated by the peak filter block below

cat(sprintf("Eligible genes: %d / %d (%.1f%%)\n\n",
            length(eligible_genes), length(non_hvgs),
            100 * length(eligible_genes) / length(non_hvgs)))

# ============================================================================
# FILTER RANDOM GENE POOL BY ATAC PEAK THRESHOLD
# ============================================================================
# Reuse peak infrastructure (variable_peaks, peak_ranges, gene_annotation)
# built during HVG selection. Apply the same window and peak threshold so that
# random genes also have confirmed accessible chromatin signal nearby.
# Genes without annotation are excluded (same policy as HVG selection).
# ============================================================================
cat("=== Applying ATAC peak filter to random gene pool ===\n\n")

if (!is.null(gene_annotation) && length(gene_annotation) > 0 &&
    length(eligible_genes) > 0) {

  # Subset annotations to eligible non-HVG genes
  elig_annot_idx    <- which(!is.na(gene_annotation$gene_name) &
                               gene_annotation$gene_name %in% eligible_genes)
  gene_annot_elig   <- gene_annotation[elig_annot_idx]

  if (length(gene_annot_elig) == 0) {
    cat("WARNING: No eligible genes have genomic annotations.",
        "Skipping peak filter for random gene pool.\n\n")
  } else {
    # One gene-level range per eligible gene
    gene_annot_elig    <- collapse_to_gene_ranges(gene_annot_elig)

    # Build ± HVG_WINDOW_KB TSS windows (same window as HVG check)
    window_bp_elig     <- HVG_WINDOW_KB * 1000
    elig_gene_windows  <- promoters(gene_annot_elig,
                                    upstream   = window_bp_elig,
                                    downstream = window_bp_elig)
    names(elig_gene_windows) <- gene_annot_elig$gene_name

    # Count variable peaks per window
    hits_elig <- findOverlaps(peak_ranges, elig_gene_windows, ignore.strand = TRUE)
    # Peaks overlapping each window, kept if variable
    elig_to_var_peaks <- split(
      names(peak_ranges)[queryHits(hits_elig)],
      names(elig_gene_windows)[subjectHits(hits_elig)]
    )
    elig_to_var_peaks <- lapply(elig_to_var_peaks, intersect, variable_peaks)

    # Variable-peak count per window (0 when none)
    peaks_per_elig <- setNames(integer(length(elig_gene_windows)), names(elig_gene_windows))
    if (length(elig_to_var_peaks) > 0) {
      peaks_per_elig[names(elig_to_var_peaks)] <- lengths(elig_to_var_peaks)
    }

    # Passing genes; eligible genes without an annotation (excluded)
    passing_random     <- names(peaks_per_elig)[peaks_per_elig >= MIN_PEAKS_PER_GENE]
    no_annot_random    <- setdiff(eligible_genes, names(peaks_per_elig))

    # Annotated, excluded and passing counts
    cat(sprintf("Eligible genes with annotation  : %d / %d\n",
                length(gene_annot_elig), length(eligible_genes)))
    cat(sprintf("Without annotation (excluded)   : %d\n", length(no_annot_random)))
    cat(sprintf("Passing peak threshold (>= %d)  : %d / %d (%.1f%%)\n",
                MIN_PEAKS_PER_GENE,
                length(passing_random),
                length(gene_annot_elig),
                100 * length(passing_random) / max(length(gene_annot_elig), 1)))

    # Random pool reduced to the passing genes
    eligible_genes <- passing_random
    cat(sprintf("Eligible after peak filter      : %d\n\n", length(eligible_genes)))

    # Build peak filter detail table for the random gene pool
    random_pool_df <- data.frame(
      gene                  = names(peaks_per_elig),
      n_variable_peaks      = as.integer(peaks_per_elig),
      passes_peak_threshold = peaks_per_elig >= MIN_PEAKS_PER_GENE,
      peak_filter_status    = ifelse(peaks_per_elig >= MIN_PEAKS_PER_GENE,
                                     "pass", "fail_peak_threshold"),
      stringsAsFactors      = FALSE
    )
    # Genes without an annotation added with status missing_annotation
    if (length(no_annot_random) > 0) {
      random_pool_df <- rbind(random_pool_df, data.frame(
        gene                  = no_annot_random,
        n_variable_peaks      = NA_integer_,
        passes_peak_threshold = FALSE,
        peak_filter_status    = "missing_annotation",
        stringsAsFactors      = FALSE
      ))
    }
    # Detection rate and mean expression added
    random_pool_df <- merge(
      random_pool_df,
      gene_stats[, c("gene", "detection_rate", "mean_expression")],
      by = "gene", all.x = TRUE
    )
  }

} else {
  cat("Skipping peak filter (annotations not available).\n\n")
}

# ============================================================================
# SELECT RANDOM TARGET GENES
# ============================================================================
cat("=== Selecting random target genes ===\n\n")

n_targets <- N_RANDOM_TARGET_GENES

# All eligible genes when fewer than requested; otherwise a random sample
if (length(eligible_genes) < n_targets) {
  warning(sprintf("Only %d eligible genes available. Using all of them.", length(eligible_genes)))
  target_genes <- eligible_genes
} else {
  target_genes <- sample(eligible_genes, n_targets)
}

cat(sprintf("Selected %d target genes for prediction\n\n", length(target_genes)))

# Create summary data frame
target_summary <- data.frame(
  gene = target_genes,
  detection_rate = detection_rate[target_genes],
  mean_expression = mean_expression[target_genes],
  is_hvg = rep(FALSE, length(target_genes)),
  stringsAsFactors = FALSE
)

# Sort by gene name
target_summary <- target_summary[order(target_summary$gene), ]

# Annotate random pool with final selection status
if (nrow(random_pool_df) > 0) {
  random_pool_df$selected_for_prediction <- random_pool_df$gene %in% target_genes
}

# Build stage-by-stage filtering summary
# Annotated and passing HVG counts
n_hvg_annot   <- if (nrow(hvg_peak_df) > 0) sum(hvg_peak_df$has_annotation)         else 0L
n_hvg_passing <- if (nrow(hvg_peak_df) > 0) sum(hvg_peak_df$passes_peak_threshold)  else 0L

# Genes before and after each filtering stage, HVG and random
filtering_summary <- data.frame(
  stage = c(
    sprintf("HVG selection (top %d, FindVariableFeatures)", N_VARIABLE_FEATURES),
    "HVG with genomic annotation",
    sprintf("HVG passing peak filter (>= %d peaks, +/- %d kb)", MIN_PEAKS_PER_GENE, HVG_WINDOW_KB),
    sprintf("HVG selected for prediction (top %d)", N_HVG_GENES),
    sprintf("Non-HVG expression filter (det %.0f%%-%.0f%%, mean > %.2f)",
            TARGET_MIN_DETECTION, TARGET_MAX_DETECTION, TARGET_MIN_MEAN_EXPR),
    sprintf("Non-HVG peak filter (>= %d peaks, +/- %d kb)", MIN_PEAKS_PER_GENE, HVG_WINDOW_KB),
    sprintf("Random genes selected (%d)", N_RANDOM_TARGET_GENES)
  ),
  gene_set = c(rep("HVG", 4), rep("Random", 3)),
  before_count = c(
    length(all_genes),
    length(hvgs),
    n_hvg_annot,
    n_hvg_passing,
    length(non_hvgs),
    n_eligible_expression,
    length(eligible_genes)
  ),
  after_count = c(
    length(hvgs),
    n_hvg_annot,
    n_hvg_passing,
    length(hvg_target_genes),
    n_eligible_expression,
    length(eligible_genes),
    length(target_genes)
  ),
  stringsAsFactors = FALSE
)
# Genes removed and percentage retained per stage
filtering_summary$removed_or_not_selected <- filtering_summary$before_count -
                                             filtering_summary$after_count
filtering_summary$pct_retained <- round(
  100 * filtering_summary$after_count / pmax(filtering_summary$before_count, 1L), 1
)

# ============================================================================
# DISPLAY SUMMARY
# ============================================================================
cat("=== Target gene summary ===\n\n")

# Detection rate and mean expression of the selected random targets
cat(sprintf("Detection rate:\n"))
cat(sprintf("  Mean: %.1f%%\n", mean(target_summary$detection_rate)))
cat(sprintf("  Median: %.1f%%\n", median(target_summary$detection_rate)))
cat(sprintf("  Range: %.1f%% - %.1f%%\n\n",
            min(target_summary$detection_rate), max(target_summary$detection_rate)))

cat(sprintf("Mean expression:\n"))
cat(sprintf("  Mean: %.3f\n", mean(target_summary$mean_expression)))
cat(sprintf("  Median: %.3f\n", median(target_summary$mean_expression)))
cat(sprintf("  Range: %.3f - %.3f\n\n",
            min(target_summary$mean_expression), max(target_summary$mean_expression)))

# ============================================================================
# SAVE OUTPUTS
# ============================================================================
cat("=== Saving outputs ===\n\n")

# Create output directory if needed
# Output folder (created if missing)
output_dir <- path.expand(OUTPUT_TARGET_GENES_DIR)
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Define output filenames
# Output file paths
output_file_list    <- file.path(output_dir, paste0("target_genes_random_", n_targets, ".txt"))
output_file_summary <- file.path(output_dir, paste0("target_genes_random_", n_targets, "_summary.csv"))
output_file_stats   <- file.path(output_dir, "all_non_hvg_gene_stats.csv")

hvg_output_file_list    <- file.path(output_dir, paste0("target_genes_hvg_", N_HVG_GENES, ".txt"))
hvg_output_file_summary <- file.path(output_dir, paste0("target_genes_hvg_", N_HVG_GENES, "_summary.csv"))
hvg_passed_all_file     <- file.path(output_dir, "target_genes_hvg_all_passed.txt")
random_pool_file        <- file.path(output_dir, "random_gene_pool_peak_filter_details.csv")
filtering_summary_file  <- file.path(output_dir, "filtering_summary.csv")

# Save random target gene list
# Random targets: gene list, summary, statistics of all non-HVGs, peak filter details
writeLines(target_genes, output_file_list)
cat(sprintf("  Saved random target gene list  : %s\n", output_file_list))

write.csv(target_summary, output_file_summary, row.names = FALSE)
cat(sprintf("  Saved random target summary    : %s\n", output_file_summary))

write.csv(gene_stats, output_file_stats, row.names = FALSE)
cat(sprintf("  Saved all non-HVG gene stats   : %s\n", output_file_stats))

if (nrow(random_pool_df) > 0) {
  write.csv(random_pool_df, random_pool_file, row.names = FALSE)
  cat(sprintf("  Saved random pool peak details : %s\n", random_pool_file))
}

# Save HVG target gene list
# HVG targets: gene list, all passing HVGs, peak filter details
if (length(hvg_target_genes) > 0) {
  writeLines(hvg_target_genes, hvg_output_file_list)
  cat(sprintf("  Saved HVG target gene list     : %s\n", hvg_output_file_list))
}
if (length(passing_hvgs_ranked) > 0) {
  writeLines(passing_hvgs_ranked, hvg_passed_all_file)
  cat(sprintf("  Saved all passed HVGs          : %s\n", hvg_passed_all_file))
}
if (nrow(hvg_peak_df) > 0) {
  write.csv(hvg_peak_df, hvg_output_file_summary, row.names = FALSE)
  cat(sprintf("  Saved HVG peak filter details  : %s\n", hvg_output_file_summary))
}

# Save stage-by-stage filtering summary
write.csv(filtering_summary, filtering_summary_file, row.names = FALSE)
cat(sprintf("  Saved filtering summary        : %s\n", filtering_summary_file))

# ============================================================================
# DIAGNOSTIC PLOTS
# ============================================================================
cat("\n=== Generating diagnostic plots ===\n\n")

# Plots folder (created if missing)
plots_dir <- file.path(output_dir, "plots")
if (!dir.exists(plots_dir)) {
  dir.create(plots_dir, recursive = TRUE)
}

# Plot 1: Detection rate distribution
p1 <- ggplot(gene_stats, aes(x = detection_rate)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7, color = "white") +
  geom_vline(xintercept = TARGET_MIN_DETECTION, color = "red", linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = TARGET_MAX_DETECTION, color = "red", linetype = "dashed", linewidth = 1) +
  labs(title = "Detection Rate Distribution (Non-HVG Genes)",
       subtitle = sprintf("Red lines: selection range (%.0f%% - %.0f%%)", 
                         TARGET_MIN_DETECTION, TARGET_MAX_DETECTION),
       x = "Detection Rate (%)", y = "Number of Genes") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(plots_dir, "01_detection_rate_distribution.png"), p1, 
       width = 8, height = 5, dpi = 600)
cat("  ✓ Saved detection rate distribution plot\n")

# Plot 2: Mean expression distribution (log scale)
p2 <- ggplot(gene_stats, aes(x = mean_expression)) +
  geom_histogram(bins = 50, fill = "darkgreen", alpha = 0.7, color = "white") +
  geom_vline(xintercept = TARGET_MIN_MEAN_EXPR, color = "red", linetype = "dashed", linewidth = 1) +
  scale_x_log10() +
  labs(title = "Mean Expression Distribution (Non-HVG Genes)",
       subtitle = sprintf("Red line: minimum threshold (%.2f)", TARGET_MIN_MEAN_EXPR),
       x = "Mean Expression (log10)", y = "Number of Genes") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(plots_dir, "02_mean_expression_distribution.png"), p2, 
       width = 8, height = 5, dpi = 600)
cat("  ✓ Saved mean expression distribution plot\n")

# Plot 3: Detection vs Expression scatter
# Selected flag for coloring
gene_stats$selected <- gene_stats$gene %in% target_genes

# Mean expression vs detection rate, selected genes in red, with the thresholds
p3 <- ggplot(gene_stats, aes(x = mean_expression, y = detection_rate, color = selected)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_x_log10() +
  scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "red"),
                     labels = c("Not selected", "Selected"),
                     name = "Status") +
  geom_hline(yintercept = c(TARGET_MIN_DETECTION, TARGET_MAX_DETECTION), 
             linetype = "dashed", color = "blue", alpha = 0.5) +
  geom_vline(xintercept = TARGET_MIN_MEAN_EXPR, 
             linetype = "dashed", color = "blue", alpha = 0.5) +
  labs(title = "Gene Selection Space",
       subtitle = sprintf("Selected %d random target genes (red)", length(target_genes)),
       x = "Mean Expression (log10)", y = "Detection Rate (%)") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "bottom")

ggsave(file.path(plots_dir, "03_gene_selection_scatter.png"), p3, 
       width = 8, height = 6, dpi = 600)
cat("  ✓ Saved gene selection scatter plot\n")

# Plot 4: Selected genes statistics
# Detection rate histogram of the selected random targets
p4 <- ggplot(target_summary, aes(x = detection_rate)) +
  geom_histogram(bins = 20, fill = "coral", alpha = 0.7, color = "white") +
  labs(title = "Detection Rate of Selected Target Genes",
       subtitle = sprintf("n = %d genes", nrow(target_summary)),
       x = "Detection Rate (%)", y = "Count") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(plots_dir, "04_selected_genes_detection.png"), p4,
       width = 7, height = 5, dpi = 600)
cat("  Saved selected genes detection plot\n")

# Plot 5: HVG peak count distribution (if HVG selection ran)
if (nrow(hvg_peak_df) > 0) {
  # Variable peaks per annotated HVG, colored by pass/fail, with the threshold
  p5 <- ggplot(hvg_peak_df[hvg_peak_df$has_annotation, ],
               aes(x = n_variable_peaks,
                   fill = passes_peak_threshold)) +
    geom_histogram(bins = 40, color = "white", alpha = 0.85) +
    geom_vline(xintercept = MIN_PEAKS_PER_GENE,
               color = "red", linetype = "dashed", linewidth = 1) +
    scale_fill_manual(
      values = c("TRUE" = "steelblue", "FALSE" = "gray70"),
      labels = c("TRUE" = "Pass", "FALSE" = "Fail"),
      name   = "Peak threshold"
    ) +
    labs(
      title    = sprintf("Variable ATAC Peaks per HVG (window ± %d kb)", HVG_WINDOW_KB),
      subtitle = sprintf("Red line: threshold = %d peaks  |  %d / %d HVGs pass",
                         MIN_PEAKS_PER_GENE,
                         sum(hvg_peak_df$passes_peak_threshold),
                         sum(hvg_peak_df$has_annotation)),
      x = "Number of variable peaks in window",
      y = "Number of HVGs"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.title    = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5))

  ggsave(file.path(plots_dir, "05_hvg_peak_distribution.png"), p5,
         width = 8, height = 5, dpi = 600)
  cat("  Saved HVG peak distribution plot\n")
}

# Combined PDF
cat("\nCreating combined PDF report...\n")

pdf(file.path(plots_dir, "02b_Target_Genes_Report.pdf"), width = 10, height = 8)

# Title page of the PDF report
plot.new()
text(0.5, 0.65, "Step 02b: Target Gene Selection Report", cex = 2, font = 2)
text(0.5, 0.50, sprintf("Sample: %s", SAMPLE_NAME), cex = 1.2)
text(0.5, 0.40, sprintf("Random non-HVG targets: %d", length(target_genes)), cex = 1.2)
text(0.5, 0.30, sprintf("HVG targets (ATAC-validated): %d", length(hvg_target_genes)), cex = 1.2)
text(0.5, 0.20, sprintf("Date: %s", Sys.Date()), cex = 1.2)

# One page per plot (HVG peak plot only if made)
print(p1)
print(p2)
print(p3)
print(p4)
if (exists("p5")) print(p5)

dev.off()
cat("  Saved combined PDF report\n")

# ============================================================================
# COMPLETION MESSAGE
# ============================================================================
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 035 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")

# Counts at each selection stage
cat("Summary:\n")
cat(sprintf("  Total genes             : %d\n", length(all_genes)))
cat(sprintf("  HVGs (top %d)          : %d\n", N_VARIABLE_FEATURES, length(hvgs)))
cat(sprintf("  Non-HVG genes           : %d\n", length(non_hvgs)))
cat(sprintf("  Expression-eligible     : %d\n", n_eligible_expression))
cat(sprintf("  Eligible (peak-filtered): %d\n", length(eligible_genes)))
cat(sprintf("  Random targets selected : %d\n", length(target_genes)))
cat(sprintf("  HVGs passing peak check : %d\n", length(passing_hvgs_ranked)))
cat(sprintf("  HVG targets selected    : %d / %d requested\n\n",
            length(hvg_target_genes), N_HVG_GENES))

# Files written
cat("Output files:\n")
cat(sprintf("  - %s\n", basename(output_file_list)))
cat(sprintf("  - %s\n", basename(output_file_summary)))
cat(sprintf("  - %s\n", basename(output_file_stats)))
if (nrow(random_pool_df) > 0) {
  cat(sprintf("  - %s\n", basename(random_pool_file)))
}
if (length(hvg_target_genes) > 0) {
  cat(sprintf("  - %s\n", basename(hvg_output_file_list)))
}
if (length(passing_hvgs_ranked) > 0) {
  cat(sprintf("  - %s\n", basename(hvg_passed_all_file)))
}
if (nrow(hvg_peak_df) > 0) {
  cat(sprintf("  - %s\n", basename(hvg_output_file_summary)))
}
cat(sprintf("  - %s\n", basename(filtering_summary_file)))
cat(sprintf("  - plots/ (%d diagnostic plots + PDF)\n\n",
            if (nrow(hvg_peak_df) > 0) 5L else 4L))

cat("Output directory:", output_dir, "\n\n")


cat("Next step: Run Step_030 (Metacell Creation) then Step_040 (Feature Extraction)\n")
