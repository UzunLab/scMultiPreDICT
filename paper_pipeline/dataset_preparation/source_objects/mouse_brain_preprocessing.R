# Folder variables (RESULTS_ROOT, DATA_ROOT, ...) from paths.R one folder up
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "paths.R"))

# Packages for Seurat/Signac, the mm10 genome and annotation, plotting, and SingleR
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(EnsDb.Mmusculus.v79)
  library(BSgenome.Mmusculus.UCSC.mm10)
  library(GenomicRanges)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(SingleR)
  library(readr)
})

# =============================================================================
# Mouse brain multiome preprocessing
#
# Examples:
#   Rscript mouse_brain_preprocessing.R --run-mode=qc_only
#   Rscript mouse_brain_preprocessing.R --run-mode=annotate_only
#   Rscript mouse_brain_preprocessing.R --run-mode=full --cell-label=largest
#
# SLURM examples:
#   sbatch --export=ALL,RUN_MODE=qc_only mouse_brain_preprocessing.sbatch
#   sbatch --export=ALL,RUN_MODE=annotate_only mouse_brain_preprocessing.sbatch
#   sbatch --export=ALL,RUN_MODE=full,CELL_LABEL=largest mouse_brain_preprocessing.sbatch
#   sbatch --export=ALL,RUN_MODE=qc_only,QC_MIN_COUNT_RNA=1500,QC_MAX_COUNT_ATAC=22000,QC_MIN_TSS_ENRICHMENT=4 mouse_brain_preprocessing.sbatch
# =============================================================================

# TRUE for 1, true, t, yes or y (any case)
parse_bool <- function(x) {
  tolower(x) %in% c("1", "true", "t", "yes", "y")
}

# Read --key=value arguments into a named list; "-" in keys becomes "_"
parse_args <- function(args) {
  parsed <- list()

  for (arg in args) {
    if (arg %in% c("--help", "-h")) {
      parsed$help <- TRUE
      next
    }

    if (!startsWith(arg, "--") || !grepl("=", arg, fixed = TRUE)) {
      stop(sprintf("Arguments must use --key=value format. Invalid argument: %s", arg))
    }

    key_value <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    key <- gsub("-", "_", key_value[1])
    value <- paste(key_value[-1], collapse = "=")
    parsed[[key]] <- value
  }

  parsed
}

# Print the options and the current defaults
print_help <- function(defaults) {
  cat("Usage: Rscript preprocessing.R [--key=value ...]\n\n")
  cat("Important options:\n")
  cat("  --run-mode=full|qc_only|annotate_only\n")
  cat("  --sample-name=MOUSE_BRAIN\n")
  cat("  --annotation-reference=mouse_rnaseq|hpca\n")
  cat("  --celltype-column=reference.main|reference.fine|seurat_clusters\n")
  cat("  --mtx-file=/path/to/matrix.mtx.gz\n")
  cat("  --features-file=/path/to/features.tsv.gz\n")
  cat("  --barcodes-file=/path/to/barcodes.tsv.gz\n")
  cat("  --fragment-path=/path/to/atac_fragments.tsv.gz\n")
  cat("  --peak-calling-genome-size=1.87e9\n")
  cat("  --qc-min-count-rna=1000 --qc-max-count-atac=26000 --qc-min-tss-enrichment=3\n")
  cat("  --cell-label=largest\n")
  cat("  annotate_only stops after SingleR annotation and largest-cell-type selection.\n")
  cat("  Use QC arguments together rather than tuning a single cutoff in isolation.\n\n")
  cat("Current defaults:\n")
  for (nm in names(defaults)) {
    cat(sprintf("  --%s=%s\n", gsub("_", "-", nm), as.character(defaults[[nm]])))
  }
}

# Apply the parsed arguments to the defaults with each option's parser; stop on unknown options
coerce_config <- function(defaults, overrides, parsers) {
  cfg <- defaults

  for (nm in names(overrides)) {
    if (!nm %in% names(defaults)) {
      stop(sprintf("Unknown argument: --%s", gsub("_", "-", nm)))
    }

    cfg[[nm]] <- parsers[[nm]](overrides[[nm]])
  }

  cfg
}

# Replace runs of non-alphanumeric characters with "_"
safe_label <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

# Print a section title between "=" lines
cat_section <- function(title) {
  cat("\n", paste(rep("=", 80), collapse = ""), "\n", sep = "")
  cat(title, "\n")
  cat(paste(rep("=", 80), collapse = ""), "\n", sep = "")
}

# Save a plot as PDF and PNG
save_plot_bundle <- function(plot_obj, file_base, width = 12, height = 8, dpi = 150) {
  pdf_file <- paste0(file_base, ".pdf")
  png_file <- paste0(file_base, ".png")

  ggsave(pdf_file, plot_obj, width = width, height = height)
  ggsave(png_file, plot_obj, width = width, height = height, dpi = dpi)

  cat(sprintf("Saved plot: %s\n", pdf_file))
  cat(sprintf("Saved plot: %s\n", png_file))
}

# Write a named vector as a two-column TSV
write_named_table <- function(named_vector, output_file, value_col = "count") {
  df <- data.frame(
    name = names(named_vector),
    value = as.vector(named_vector),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  colnames(df) <- c("name", value_col)
  utils::write.table(df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Write a QC table with the barcodes as the first column (gzipped CSV)
write_qc_table <- function(df, output_file) {
  export_df <- data.frame(barcode = rownames(df), df, row.names = NULL, check.names = FALSE)
  con <- gzfile(output_file, open = "wt")
  on.exit(close(con), add = TRUE)
  utils::write.csv(export_df, con, row.names = FALSE)
}

# Violin and box plot of one QC metric before vs after filtering, with optional threshold lines and log scale
create_qc_violin <- function(data, y_var, y_label, threshold_low = NULL, threshold_high = NULL,
                             log_scale = FALSE) {
  plot_data <- data %>% dplyr::filter(is.finite(.data[[y_var]]))

  if (log_scale) {
    plot_data <- plot_data %>% dplyr::filter(.data[[y_var]] > 0)
  }

  p <- ggplot(plot_data, aes(x = filter_status, y = .data[[y_var]], fill = filter_status)) +
    geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
    geom_boxplot(width = 0.1, outlier.size = 0.3, alpha = 0.8) +
    scale_fill_manual(values = c("Before Filtering" = "#E74C3C", "After Filtering" = "#27AE60")) +
    labs(y = y_label, x = "", title = y_label) +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  if (!is.null(threshold_low)) {
    p <- p + geom_hline(yintercept = threshold_low, linetype = "dashed", color = "blue", linewidth = 0.8)
  }

  if (!is.null(threshold_high)) {
    p <- p + geom_hline(yintercept = threshold_high, linetype = "dashed", color = "red", linewidth = 0.8)
  }

  if (log_scale) {
    p <- p + scale_y_log10()
  }

  p
}

# Histogram of one QC metric with optional threshold lines and log scale
create_histogram <- function(data, x_var, x_label, threshold_low = NULL, threshold_high = NULL,
                             bins = 50, log_scale = FALSE) {
  plot_data <- data %>% dplyr::filter(is.finite(.data[[x_var]]))

  if (log_scale) {
    plot_data <- plot_data %>% dplyr::filter(.data[[x_var]] > 0)
  }

  p <- ggplot(plot_data, aes(x = .data[[x_var]])) +
    geom_histogram(bins = bins, fill = "#3498DB", color = "black", alpha = 0.7) +
    labs(x = x_label, y = "Cell Count", title = paste("Distribution:", x_label)) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))

  if (!is.null(threshold_low)) {
    p <- p + geom_vline(xintercept = threshold_low, linetype = "dashed", color = "blue", linewidth = 1)
  }

  if (!is.null(threshold_high)) {
    p <- p + geom_vline(xintercept = threshold_high, linetype = "dashed", color = "red", linewidth = 1)
  }

  if (log_scale) {
    p <- p + scale_x_log10()
  }

  p
}

# QC plots before and after filtering: faceted violins, per-metric violins and histograms, and scatter plots
generate_qc_plots <- function(qc_df_before, qc_df_after, cfg) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' is required for the combined QC panels.")
  }

  qc_metrics <- c(
    "TSS.enrichment",
    "nCount_ATAC",
    "nFeature_ATAC",
    "nCount_RNA",
    "nFeature_RNA",
    "nucleosome_signal",
    "percent.mt"
  )

  # Cells kept and removed
  n_cells_before <- nrow(qc_df_before)
  n_cells_after <- nrow(qc_df_after)
  n_removed <- n_cells_before - n_cells_after
  pct_removed <- if (n_cells_before > 0) 100 * n_removed / n_cells_before else 0

  # Long tables of the QC metrics before and after filtering
  qc_long_before <- qc_df_before %>%
    dplyr::select(all_of(qc_metrics)) %>%
    mutate(group = cfg$sample_name) %>%
    tidyr::pivot_longer(cols = all_of(qc_metrics), names_to = "metric", values_to = "value")
  qc_long_before$metric <- factor(qc_long_before$metric, levels = qc_metrics)

  qc_long_after <- qc_df_after %>%
    dplyr::select(all_of(qc_metrics)) %>%
    mutate(group = cfg$sample_name) %>%
    tidyr::pivot_longer(cols = all_of(qc_metrics), names_to = "metric", values_to = "value")
  qc_long_after$metric <- factor(qc_long_after$metric, levels = qc_metrics)

  # Faceted violins of all metrics before filtering
  facet_violin_before <- ggplot(qc_long_before, aes(x = group, y = value)) +
    geom_violin(fill = "white", color = "black", trim = TRUE, scale = "width") +
    geom_jitter(width = 0.3, size = 0.1, alpha = 0.25) +
    facet_wrap(~ metric, scales = "free_y", ncol = 4) +
    labs(
      x = "group",
      y = "value",
      title = sprintf("%s: QC Metrics (Before Filtering)", cfg$sample_name),
      subtitle = sprintf("Total cells: %d", n_cells_before)
    ) +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "gray90"),
      strip.text = element_text(face = "bold", size = 10),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  save_plot_bundle(facet_violin_before, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_facet_violin_before")))

  # The same after filtering
  facet_violin_after <- ggplot(qc_long_after, aes(x = group, y = value)) +
    geom_violin(fill = "white", color = "black", trim = TRUE, scale = "width") +
    geom_jitter(width = 0.3, size = 0.1, alpha = 0.25) +
    facet_wrap(~ metric, scales = "free_y", ncol = 4) +
    labs(
      x = "group",
      y = "value",
      title = sprintf("%s: QC Metrics (After Filtering)", cfg$sample_name),
      subtitle = sprintf("Filtered cells: %d (removed %d, %.1f%%)", n_cells_after, n_removed, pct_removed)
    ) +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "gray90"),
      strip.text = element_text(face = "bold", size = 10),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  save_plot_bundle(facet_violin_after, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_facet_violin_after")))

  # Before and after in one long table
  qc_long_before$status <- "Before"
  qc_long_after$status <- "After"
  qc_long_combined <- dplyr::bind_rows(qc_long_before, qc_long_after)
  qc_long_combined$status <- factor(qc_long_combined$status, levels = c("Before", "After"))

  # Faceted violins of before vs after
  facet_violin_combined <- ggplot(qc_long_combined, aes(x = status, y = value, fill = status)) +
    geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
    geom_jitter(width = 0.2, size = 0.05, alpha = 0.2) +
    scale_fill_manual(values = c("Before" = "#E74C3C", "After" = "#27AE60")) +
    facet_wrap(~ metric, scales = "free_y", ncol = 4) +
    labs(
      x = "",
      y = "value",
      title = sprintf("%s: QC Metrics Before vs After Filtering", cfg$sample_name),
      subtitle = sprintf("Before: %d | After: %d | Removed: %d (%.1f%%)", n_cells_before, n_cells_after, n_removed, pct_removed)
    ) +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "gray90"),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  save_plot_bundle(facet_violin_combined, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_facet_violin_combined")), width = 13, height = 10)

  # Per-cell QC table before and after filtering
  qc_combined <- dplyr::bind_rows(
    qc_df_before %>% dplyr::select(all_of(qc_metrics), filter_status),
    qc_df_after %>% dplyr::select(all_of(qc_metrics), filter_status)
  )
  qc_combined$filter_status <- factor(qc_combined$filter_status, levels = c("Before Filtering", "After Filtering"))

  # Per-metric violins with the QC thresholds
  violin_plots <- list(
    create_qc_violin(qc_combined, "nCount_RNA", "RNA Counts (nCount_RNA)", cfg$qc_min_count_rna, cfg$qc_max_count_rna, log_scale = TRUE),
    create_qc_violin(qc_combined, "nFeature_RNA", "RNA Features (nFeature_RNA)", cfg$qc_min_features_rna, cfg$qc_max_features_rna),
    create_qc_violin(qc_combined, "percent.mt", "Mitochondrial %", threshold_high = cfg$qc_max_percent_mt),
    create_qc_violin(qc_combined, "nCount_ATAC", "ATAC Counts (nCount_ATAC)", cfg$qc_min_count_atac, cfg$qc_max_count_atac, log_scale = TRUE),
    create_qc_violin(qc_combined, "nFeature_ATAC", "ATAC Features (nFeature_ATAC)", cfg$qc_min_features_atac, cfg$qc_max_features_atac),
    create_qc_violin(qc_combined, "TSS.enrichment", "TSS Enrichment", threshold_low = cfg$qc_min_tss_enrichment),
    create_qc_violin(qc_combined, "nucleosome_signal", "Nucleosome Signal", threshold_high = cfg$qc_max_nucleosome_signal)
  )

  combined_violin_plot <- patchwork::wrap_plots(violin_plots, ncol = 3) +
    patchwork::plot_annotation(
      title = sprintf("%s: QC Metrics Before and After Filtering", cfg$sample_name),
      subtitle = sprintf("Before: %d | After: %d | Removed: %d (%.1f%%)", n_cells_before, n_cells_after, n_removed, pct_removed),
      caption = "Blue dashed = lower threshold | Red dashed = upper threshold",
      theme = theme(
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 11)
      )
    )
  save_plot_bundle(combined_violin_plot, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_violin_before_after")), width = 14, height = 10)

  # Histograms of the unfiltered metrics with the QC thresholds
  histogram_plots <- list(
    create_histogram(qc_df_before, "nCount_RNA", "RNA Counts", cfg$qc_min_count_rna, cfg$qc_max_count_rna, log_scale = TRUE),
    create_histogram(qc_df_before, "nFeature_RNA", "RNA Features", cfg$qc_min_features_rna, cfg$qc_max_features_rna),
    create_histogram(qc_df_before, "percent.mt", "Mitochondrial %", threshold_high = cfg$qc_max_percent_mt),
    create_histogram(qc_df_before, "nCount_ATAC", "ATAC Counts", cfg$qc_min_count_atac, cfg$qc_max_count_atac, log_scale = TRUE),
    create_histogram(qc_df_before, "nFeature_ATAC", "ATAC Features", cfg$qc_min_features_atac, cfg$qc_max_features_atac),
    create_histogram(qc_df_before, "TSS.enrichment", "TSS Enrichment", threshold_low = cfg$qc_min_tss_enrichment),
    create_histogram(qc_df_before, "nucleosome_signal", "Nucleosome Signal", threshold_high = cfg$qc_max_nucleosome_signal)
  )

  histogram_panel <- patchwork::wrap_plots(histogram_plots, ncol = 3) +
    patchwork::plot_annotation(
      title = sprintf("%s: Pre-Filter QC Distributions with Current Thresholds", cfg$sample_name),
      subtitle = sprintf("Total cells: %d | Use these to tune thresholds before the full run", n_cells_before),
      caption = "Blue = lower threshold | Red = upper threshold",
      theme = theme(
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 11)
      )
    )
  save_plot_bundle(histogram_panel, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_histograms_prefilter")), width = 14, height = 10)

  # Scatter plots of the unfiltered cells with the QC thresholds (cells with zero counts dropped for the log axes)
  scatter_rna_data <- qc_df_before %>% dplyr::filter(nCount_RNA > 0)
  scatter_atac_data <- qc_df_before %>% dplyr::filter(nCount_ATAC > 0)

  scatter_rna <- ggplot(scatter_rna_data, aes(x = nCount_RNA, y = nFeature_RNA, color = percent.mt)) +
    geom_point(alpha = 0.3, size = 0.5) +
    scale_color_viridis_c(option = "plasma", name = "MT %") +
    geom_hline(yintercept = c(cfg$qc_min_features_rna, cfg$qc_max_features_rna), linetype = "dashed", color = "red") +
    geom_vline(xintercept = c(cfg$qc_min_count_rna, cfg$qc_max_count_rna), linetype = "dashed", color = "blue") +
    scale_x_log10() +
    labs(x = "RNA Counts (log10)", y = "RNA Features", title = "RNA: Counts vs Features") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))

  scatter_atac <- ggplot(scatter_atac_data, aes(x = nCount_ATAC, y = nFeature_ATAC, color = TSS.enrichment)) +
    geom_point(alpha = 0.3, size = 0.5) +
    scale_color_viridis_c(option = "viridis", name = "TSS") +
    geom_hline(yintercept = c(cfg$qc_min_features_atac, cfg$qc_max_features_atac), linetype = "dashed", color = "red") +
    geom_vline(xintercept = c(cfg$qc_min_count_atac, cfg$qc_max_count_atac), linetype = "dashed", color = "blue") +
    scale_x_log10() +
    labs(x = "ATAC Counts (log10)", y = "ATAC Features", title = "ATAC: Counts vs Features") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))

  scatter_mt <- ggplot(qc_df_before, aes(x = percent.mt, y = nFeature_RNA)) +
    geom_point(alpha = 0.3, size = 0.5, color = "#3498DB") +
    geom_vline(xintercept = cfg$qc_max_percent_mt, linetype = "dashed", color = "red") +
    geom_hline(yintercept = c(cfg$qc_min_features_rna, cfg$qc_max_features_rna), linetype = "dashed", color = "blue") +
    labs(x = "Mitochondrial %", y = "RNA Features", title = "Mitochondrial % vs RNA Features") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))

  scatter_nuc <- ggplot(qc_df_before, aes(x = nucleosome_signal, y = TSS.enrichment)) +
    geom_point(alpha = 0.3, size = 0.5, color = "#E74C3C") +
    geom_vline(xintercept = cfg$qc_max_nucleosome_signal, linetype = "dashed", color = "red") +
    geom_hline(yintercept = cfg$qc_min_tss_enrichment, linetype = "dashed", color = "blue") +
    labs(x = "Nucleosome Signal", y = "TSS Enrichment", title = "Nucleosome Signal vs TSS Enrichment") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))

  # Scatter plots in one panel
  scatter_panel <- patchwork::wrap_plots(list(scatter_rna, scatter_atac, scatter_mt, scatter_nuc), ncol = 2) +
    patchwork::plot_annotation(
      title = sprintf("%s: QC Scatter Plots (Pre-Filter)", cfg$sample_name),
      subtitle = "Dashed lines show current QC thresholds",
      theme = theme(
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 11)
      )
    )
  save_plot_bundle(scatter_panel, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_scatter_prefilter")), width = 14, height = 10)
}

# Output files of one selected cell type: barcodes, peaks, peak counts and Seurat object
build_celltype_output_paths <- function(cfg, cell_label_tag) {
  list(
    barcode_file = file.path(cfg$barcode_dir, paste0(cfg$sample_name, "_", cell_label_tag, "_barcodes.txt")),
    peaks_rds = file.path(cfg$peaks_dir, paste0(cfg$sample_name, "_", cell_label_tag, "_peaks.rds")),
    peak_counts_rds = file.path(cfg$peaks_dir, paste0(cfg$sample_name, "_", cell_label_tag, "_peak_counts.rds")),
    subset_rds = file.path(cfg$seurat_dir, paste0(cfg$sample_name, "_", cell_label_tag, "_seurat_multiome_processed.rds"))
  )
}

# Pick the cell type labels to keep: the largest type in the annotation column, or the labels given in --cell-label
choose_cell_labels <- function(seurat_obj_full, cfg) {
  metadata <- seurat_obj_full@meta.data
  selected_column <- cfg$celltype_column

  if (!selected_column %in% colnames(metadata)) {
    stop(sprintf("Cell type column '%s' not found in metadata.", selected_column))
  }

  # Fall back to the ".raw" column when the annotation column is all NA
  annotation_values <- metadata[[selected_column]]

  if (all(is.na(annotation_values))) {
    fallback_column <- paste0(selected_column, ".raw")
    if (!fallback_column %in% colnames(metadata)) {
      stop(sprintf("Column '%s' only contains NA values and no fallback raw label column was found.", selected_column))
    }

    selected_column <- fallback_column
    annotation_values <- metadata[[selected_column]]
    cat(sprintf("Column '%s' only contained NA labels; using '%s' instead.\n", cfg$celltype_column, selected_column))
  }

  # Cells per label, largest first
  annotation_values <- annotation_values[!is.na(annotation_values)]
  annotation_counts <- sort(table(annotation_values), decreasing = TRUE)

  if (length(annotation_counts) == 0) {
    stop(sprintf("No non-NA labels were found in column '%s'.", selected_column))
  }

  if (tolower(cfg$cell_label) %in% c("largest", "auto", "")) {
    selected_labels <- names(annotation_counts)[1]
    cat(sprintf(
      "Automatically selected the largest annotated cell type from %s: %s (%d cells)\n",
      selected_column,
      selected_labels,
      annotation_counts[[selected_labels]]
    ))
  } else {
    selected_labels <- trimws(strsplit(cfg$cell_label, ",")[[1]])
    cat(sprintf("Using user-specified cell label(s): %s\n", paste(selected_labels, collapse = ", ")))
  }

  list(
    selected_labels = selected_labels,
    annotation_counts = annotation_counts,
    selected_column = selected_column
  )
}

# First candidate column present in a SingleR reference's colData
find_reference_label_column <- function(ref, candidates) {
  ref_coldata <- as.data.frame(SummarizedExperiment::colData(ref))

  for (candidate in candidates) {
    if (candidate %in% colnames(ref_coldata)) {
      return(candidate)
    }
  }

  NULL
}

# Load the SingleR reference (MouseRNAseqData or HPCA) and find its main and fine label columns
load_annotation_reference <- function(reference_name) {
  reference_name <- tolower(reference_name)

  if (reference_name %in% c("mouse_rnaseq", "mouse", "mouse_rnaseqdata")) {
    ref <- celldex::MouseRNAseqData()
    source_key <- "mouse"
    display_name <- "celldex::MouseRNAseqData"
  } else if (reference_name %in% c("hpca", "human_primary_cell_atlas", "humanprimarycellatlas")) {
    ref <- celldex::HumanPrimaryCellAtlasData()
    source_key <- "hpca"
    display_name <- "celldex::HumanPrimaryCellAtlasData"
  } else {
    stop(sprintf("Unknown annotation reference: %s", reference_name))
  }

  # Fine labels are dropped when they are the same column as the main labels
  main_col <- find_reference_label_column(ref, c("label.main", "label"))
  fine_col <- find_reference_label_column(ref, c("label.fine", "label.main", "label"))

  if (is.null(main_col)) {
    stop(sprintf("Could not find a usable main label column for reference '%s'.", reference_name))
  }

  if (!is.null(fine_col) && identical(fine_col, main_col)) {
    fine_col <- NULL
  }

  list(
    ref = ref,
    source_key = source_key,
    display_name = display_name,
    main_col = main_col,
    fine_col = fine_col
  )
}

# Load the requested reference; fall back to HPCA with a warning if it fails
resolve_annotation_reference <- function(reference_name) {
  tryCatch(
    load_annotation_reference(reference_name),
    error = function(e) {
      if (tolower(reference_name) != "hpca") {
        warning(
          sprintf(
            "Failed to load annotation reference '%s' (%s). Falling back to HPCA.",
            reference_name,
            conditionMessage(e)
          ),
          call. = FALSE
        )
        return(load_annotation_reference("hpca"))
      }

      stop(e)
    }
  )
}

# Default settings; each can be overridden with --key=value
default_config <- list(
  sample_name = "MOUSE_BRAIN",
  project_name = "Mouse_Brain",
  run_mode = "full",
  annotation_reference = "mouse_rnaseq",
  mtx_file = file.path(DATA_ROOT, "MOUSE_BRAIN/filtered_feature_bc_matrix/matrix.mtx.gz"),
  features_file = file.path(DATA_ROOT, "MOUSE_BRAIN/filtered_feature_bc_matrix/features.tsv.gz"),
  barcodes_file = file.path(DATA_ROOT, "MOUSE_BRAIN/filtered_feature_bc_matrix/barcodes.tsv.gz"),
  fragment_path = file.path(DATA_ROOT, "MOUSE_BRAIN/M_Brain_Chromium_Nuc_Isolation_vs_SaltyEZ_vs_ComplexTissueDP_atac_fragments.tsv.gz"),
  macs2_path = Sys.getenv("SCMP_MACS2", "macs2"),
  peak_calling_genome_size = 1.87e9,
  qc_plots_dir = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/qc_plots"),
  seurat_dir = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj"),
  peaks_dir = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/peaks_cells_output"),
  barcode_dir = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/celltype_specific_barcodes"),
  annotation_rds = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj/Mouse_Brain_With_Cell_Annotations_Multiome_processed.rds"),
  qc_filtered_rds = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj/MOUSE_BRAIN_qc_filtered_multiome.rds"),
  selected_celltype_file = file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/seurat_obj/MOUSE_BRAIN_selected_celltype.txt"),
  cell_label = "largest",
  celltype_column = "reference.main",
  n_variable_features = 3000,
  n_pcs = 30,
  cluster_dims = 10,
  cluster_resolution = 0.5,
  marker_logfc_threshold = 0.25,
  marker_min_pct = 0.25,
  gene_frac_threshold = 0.10,
  qc_min_count_rna = 1000,
  qc_max_count_rna = 26000,
  qc_min_features_rna = 500,
  qc_max_features_rna = 5000,
  qc_max_percent_mt = 10,
  qc_min_count_atac = 500,
  qc_max_count_atac = 24000,
  qc_min_features_atac = 300,
  qc_max_features_atac = 7500,
  qc_min_tss_enrichment = 3,
  qc_max_nucleosome_signal = 1.0
)

# Parser of each option from the type of its default
config_parsers <- lapply(default_config, function(value) {
  if (is.numeric(value)) {
    as.numeric
  } else if (is.logical(value)) {
    parse_bool
  } else {
    as.character
  }
})

# Read the arguments; print the help and stop on --help
args <- parse_args(commandArgs(trailingOnly = TRUE))

if (isTRUE(args$help)) {
  print_help(default_config)
  quit(save = "no", status = 0)
}

# Apply the arguments and check the run mode
cfg <- coerce_config(default_config, args, config_parsers)

if (!cfg$run_mode %in% c("full", "qc_only", "annotate_only")) {
  stop("run_mode must be one of 'full', 'qc_only', or 'annotate_only'.")
}

# Expand "~" in the input and output paths
cfg$mtx_file <- path.expand(cfg$mtx_file)
cfg$features_file <- path.expand(cfg$features_file)
cfg$barcodes_file <- path.expand(cfg$barcodes_file)
cfg$fragment_path <- path.expand(cfg$fragment_path)
cfg$qc_plots_dir <- path.expand(cfg$qc_plots_dir)
cfg$seurat_dir <- path.expand(cfg$seurat_dir)
cfg$peaks_dir <- path.expand(cfg$peaks_dir)
cfg$barcode_dir <- path.expand(cfg$barcode_dir)
cfg$annotation_rds <- path.expand(cfg$annotation_rds)
cfg$qc_filtered_rds <- path.expand(cfg$qc_filtered_rds)
cfg$selected_celltype_file <- path.expand(cfg$selected_celltype_file)

# Create the output folders
for (dir_path in c(cfg$qc_plots_dir, cfg$seurat_dir, cfg$peaks_dir, cfg$barcode_dir)) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

# Stop if an input file or the fragment index is missing
for (required_file in c(cfg$mtx_file, cfg$features_file, cfg$barcodes_file, cfg$fragment_path, paste0(cfg$fragment_path, ".tbi"))) {
  if (!file.exists(required_file)) {
    stop(sprintf("Required file not found: %s", required_file))
  }
}

# Print the settings and save them as a TSV
cat_section("Run Configuration")
config_table <- data.frame(
  parameter = names(cfg),
  value = vapply(cfg, as.character, character(1)),
  stringsAsFactors = FALSE
)
print(config_table, row.names = FALSE)
utils::write.table(
  config_table,
  file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_run_config.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Read the 10x matrix and split its rows into genes and peaks by the feature type column
cat_section("Loading Multiome Data")
counts_all <- ReadMtx(
  mtx = cfg$mtx_file,
  features = cfg$features_file,
  cells = cfg$barcodes_file
)
feat <- readr::read_tsv(cfg$features_file, col_names = FALSE, show_col_types = FALSE)
feature_types <- feat[[3]]

rna_rows <- which(feature_types %in% c("Gene Expression", "Gene expression", "Gene"))
atac_rows <- which(feature_types %in% c("Peaks", "Peak"))

if (length(rna_rows) == 0) stop("No RNA features found in features file (check column 3 values)")
if (length(atac_rows) == 0) stop("No ATAC peak features found in features file (check column 3 values)")

# RNA and ATAC count matrices
rna_counts <- counts_all[rna_rows, , drop = FALSE]
atac_counts <- counts_all[atac_rows, , drop = FALSE]
cat(sprintf("RNA matrix dimensions: %d genes x %d cells\n", nrow(rna_counts), ncol(rna_counts)))
cat(sprintf("ATAC matrix dimensions: %d peaks x %d cells\n", nrow(atac_counts), ncol(atac_counts)))

# Seurat object with the RNA counts
seurat_obj <- CreateSeuratObject(
  counts = rna_counts,
  assay = "RNA",
  project = cfg$project_name
)

# mm10 gene annotation from Ensembl v79 with UCSC chromosome names, standard chromosomes only
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- "UCSC"
annotations <- keepStandardChromosomes(annotations, pruning.mode = "coarse")
genome(annotations) <- "mm10"

# ATAC assay from the peak counts and the fragment file
frags <- CreateFragmentObject(path = cfg$fragment_path, cells = colnames(seurat_obj), validate.fragments = TRUE)
seurat_obj[["ATAC"]] <- CreateChromatinAssay(
  counts = atac_counts,
  fragments = frags,
  genome = "mm10",
  sep = c(":", "-"),
  annotation = annotations
)
cat(sprintf("Combined Seurat object dimensions: %d features x %d cells\n", nrow(seurat_obj), ncol(seurat_obj)))

cat_section("Computing QC Metrics")
# Nucleosome signal per cell, and the fragment-length histogram split at the nucleosome-signal cutoff
DefaultAssay(seurat_obj) <- "ATAC"
seurat_obj <- NucleosomeSignal(seurat_obj)
seurat_obj$nucleosome_group <- ifelse(
  seurat_obj$nucleosome_signal > cfg$qc_max_nucleosome_signal,
  sprintf("NS > %s", cfg$qc_max_nucleosome_signal),
  sprintf("NS <= %s", cfg$qc_max_nucleosome_signal)
)
fragment_hist <- FragmentHistogram(seurat_obj, group.by = "nucleosome_group", region = "chr1-1-10000000")
save_plot_bundle(fragment_hist, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_fragment_histogram")), width = 12, height = 6)

# TSS enrichment per cell and the percentage of mitochondrial reads
seurat_obj <- TSSEnrichment(seurat_obj)
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")

# Pass or fail of each QC threshold per cell
qc_df_before <- seurat_obj@meta.data
qc_df_before$pass_ncount_rna <- qc_df_before$nCount_RNA >= cfg$qc_min_count_rna & qc_df_before$nCount_RNA <= cfg$qc_max_count_rna
qc_df_before$pass_nfeature_rna <- qc_df_before$nFeature_RNA >= cfg$qc_min_features_rna & qc_df_before$nFeature_RNA <= cfg$qc_max_features_rna
qc_df_before$pass_percent_mt <- qc_df_before$percent.mt <= cfg$qc_max_percent_mt
qc_df_before$pass_ncount_atac <- qc_df_before$nCount_ATAC >= cfg$qc_min_count_atac & qc_df_before$nCount_ATAC <= cfg$qc_max_count_atac
# Keep nFeature_ATAC as a diagnostic QC metric for plots/summary, but do not
# require it in the final pass/fail gate so methods stay consistent.
qc_df_before$pass_nfeature_atac <- qc_df_before$nFeature_ATAC >= cfg$qc_min_features_atac & qc_df_before$nFeature_ATAC <= cfg$qc_max_features_atac
qc_df_before$pass_tss <- qc_df_before$TSS.enrichment >= cfg$qc_min_tss_enrichment
qc_df_before$pass_nucleosome <- qc_df_before$nucleosome_signal <= cfg$qc_max_nucleosome_signal
# A cell passes QC when it passes every threshold except nFeature_ATAC
qc_df_before$passes_qc <- qc_df_before$pass_ncount_rna &
  qc_df_before$pass_nfeature_rna &
  qc_df_before$pass_percent_mt &
  qc_df_before$pass_ncount_atac &
  qc_df_before$pass_tss &
  qc_df_before$pass_nucleosome
qc_df_before$filter_status <- "Before Filtering"

# Cells passing and failing each threshold, saved as a TSV with the per-cell QC table
qc_filter_summary <- data.frame(
  metric = c(
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "nCount_ATAC",
    "nFeature_ATAC",
    "TSS.enrichment",
    "nucleosome_signal",
    "all_filters"
  ),
  threshold_low = c(
    cfg$qc_min_count_rna,
    cfg$qc_min_features_rna,
    NA,
    cfg$qc_min_count_atac,
    cfg$qc_min_features_atac,
    cfg$qc_min_tss_enrichment,
    NA,
    NA
  ),
  threshold_high = c(
    cfg$qc_max_count_rna,
    cfg$qc_max_features_rna,
    cfg$qc_max_percent_mt,
    cfg$qc_max_count_atac,
    cfg$qc_max_features_atac,
    NA,
    cfg$qc_max_nucleosome_signal,
    NA
  ),
  n_pass = c(
    sum(qc_df_before$pass_ncount_rna),
    sum(qc_df_before$pass_nfeature_rna),
    sum(qc_df_before$pass_percent_mt),
    sum(qc_df_before$pass_ncount_atac),
    sum(qc_df_before$pass_nfeature_atac),
    sum(qc_df_before$pass_tss),
    sum(qc_df_before$pass_nucleosome),
    sum(qc_df_before$passes_qc)
  ),
  n_fail = c(
    sum(!qc_df_before$pass_ncount_rna),
    sum(!qc_df_before$pass_nfeature_rna),
    sum(!qc_df_before$pass_percent_mt),
    sum(!qc_df_before$pass_ncount_atac),
    sum(!qc_df_before$pass_nfeature_atac),
    sum(!qc_df_before$pass_tss),
    sum(!qc_df_before$pass_nucleosome),
    sum(!qc_df_before$passes_qc)
  ),
  stringsAsFactors = FALSE
)
utils::write.table(
  qc_filter_summary,
  file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_filter_summary.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write_qc_table(qc_df_before, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_metrics_before.csv.gz")))

# Keep the cells that pass QC; stop if none do
cells_after_qc <- rownames(qc_df_before)[qc_df_before$passes_qc]
if (length(cells_after_qc) == 0) {
  stop("No cells passed QC. Please relax the thresholds and rerun.")
}

seurat_obj_full <- subset(seurat_obj, cells = cells_after_qc)
# Per-cell QC table after filtering
qc_df_after <- seurat_obj_full@meta.data
qc_df_after$filter_status <- "After Filtering"
write_qc_table(qc_df_after, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_qc_metrics_after.csv.gz")))

# Print the cells kept and removed
cat(sprintf("Cells before QC: %d\n", nrow(qc_df_before)))
cat(sprintf("Cells after QC:  %d\n", nrow(qc_df_after)))
cat(sprintf("Cells removed:   %d (%.1f%%)\n", nrow(qc_df_before) - nrow(qc_df_after),
            100 * (nrow(qc_df_before) - nrow(qc_df_after)) / nrow(qc_df_before)))

cat_section("Saving QC Plots")
# Save the QC plots and the QC-filtered object
generate_qc_plots(qc_df_before, qc_df_after, cfg)
saveRDS(seurat_obj_full, cfg$qc_filtered_rds)
cat(sprintf("Saved QC-filtered object: %s\n", cfg$qc_filtered_rds))

# qc_only mode stops here
if (cfg$run_mode == "qc_only") {
  cat_section("QC-Only Mode Complete")
  cat("QC plots and filtered object were generated.\n")
  cat("Adjust thresholds and rerun with --run-mode=full when ready.\n")
  quit(save = "no", status = 0)
}

cat_section("RNA Normalization and Clustering")
# Log-normalize, find the variable genes, scale all genes and run PCA
DefaultAssay(seurat_obj_full) <- "RNA"
seurat_obj_full <- NormalizeData(seurat_obj_full)
seurat_obj_full <- FindVariableFeatures(seurat_obj_full, selection.method = "vst", nfeatures = cfg$n_variable_features)
seurat_obj_full <- ScaleData(seurat_obj_full, features = rownames(seurat_obj_full))
seurat_obj_full <- RunPCA(seurat_obj_full, features = VariableFeatures(seurat_obj_full), npcs = cfg$n_pcs)

# Elbow plot of the PCs
elbow_plot <- ElbowPlot(seurat_obj_full, ndims = min(cfg$n_pcs, 30))
save_plot_bundle(elbow_plot, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_elbow_plot")), width = 8, height = 5)

# Neighbors, clusters and UMAP on the first cluster_dims PCs
available_pcs <- ncol(Embeddings(seurat_obj_full, reduction = "pca"))
dims_to_use <- seq_len(min(cfg$cluster_dims, available_pcs))
seurat_obj_full <- FindNeighbors(seurat_obj_full, dims = dims_to_use)
seurat_obj_full <- FindClusters(seurat_obj_full, resolution = cfg$cluster_resolution)
seurat_obj_full <- RunUMAP(seurat_obj_full, dims = dims_to_use, verbose = FALSE)

# Cells per cluster
cluster_sizes <- table(seurat_obj_full$seurat_clusters)
print(cluster_sizes)
write_named_table(cluster_sizes, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_cluster_sizes.tsv")), value_col = "cell_count")

# UMAP colored by cluster
cluster_plot <- DimPlot(seurat_obj_full, reduction = "umap", label = TRUE, repel = TRUE, label.size = 4)
save_plot_bundle(cluster_plot, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_umap_clusters")), width = 9, height = 7)

cat_section("Marker Detection")
# Positive markers of each cluster, saved as a TSV
all_markers <- FindAllMarkers(
  seurat_obj_full,
  only.pos = TRUE,
  min.pct = cfg$marker_min_pct,
  logfc.threshold = cfg$marker_logfc_threshold
)
utils::write.table(
  all_markers,
  file.path(cfg$seurat_dir, paste0(cfg$sample_name, "_cluster_markers.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Top 3 markers per cluster by log2 fold change
top3_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 3, with_ties = FALSE) %>%
  ungroup()
utils::write.table(
  top3_markers,
  file.path(cfg$seurat_dir, paste0(cfg$sample_name, "_top3_markers.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat_section("Cell Type Annotation")
# Load the SingleR reference and convert the object to a SingleCellExperiment
annotation_ref <- resolve_annotation_reference(cfg$annotation_reference)
cat(sprintf("Using annotation reference: %s\n", annotation_ref$display_name))
sce <- as.SingleCellExperiment(seurat_obj_full)
# SingleR main labels on the log-normalized data
main_labels <- SummarizedExperiment::colData(annotation_ref$ref)[[annotation_ref$main_col]]
reference_main <- SingleR(
  test = sce,
  assay.type.test = 1,
  ref = annotation_ref$ref,
  labels = main_labels
)

# Store raw and pruned labels, under reference.* and under the reference's own prefix
seurat_obj_full$reference.main.raw <- reference_main$labels
seurat_obj_full$reference.main <- reference_main$pruned.labels
seurat_obj_full[[paste0(annotation_ref$source_key, ".main.raw")]] <- reference_main$labels
seurat_obj_full[[paste0(annotation_ref$source_key, ".main")]] <- reference_main$pruned.labels

# The same for the fine labels when the reference has them
if (!is.null(annotation_ref$fine_col)) {
  fine_labels <- SummarizedExperiment::colData(annotation_ref$ref)[[annotation_ref$fine_col]]
  reference_fine <- SingleR(
    test = sce,
    assay.type.test = 1,
    ref = annotation_ref$ref,
    labels = fine_labels
  )

  seurat_obj_full$reference.fine.raw <- reference_fine$labels
  seurat_obj_full$reference.fine <- reference_fine$pruned.labels
  seurat_obj_full[[paste0(annotation_ref$source_key, ".fine.raw")]] <- reference_fine$labels
  seurat_obj_full[[paste0(annotation_ref$source_key, ".fine")]] <- reference_fine$pruned.labels
} else {
  cat("No fine-grained label column found for this reference.\n")
}

# Labels to keep, their counts and the column they come from
annotation_info <- choose_cell_labels(seurat_obj_full, cfg)
annotation_counts <- annotation_info$annotation_counts
selected_labels <- annotation_info$selected_labels
active_celltype_column <- annotation_info$selected_column
selected_label_tag <- safe_label(paste(selected_labels, collapse = "_"))

# Save the label counts and the selected labels
write_named_table(annotation_counts, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_", safe_label(active_celltype_column), "_annotation_counts.tsv")), value_col = "cell_count")
writeLines(selected_labels, cfg$selected_celltype_file)
cat(sprintf("Saved selected cell type label(s): %s\n", cfg$selected_celltype_file))

# UMAP colored by the selected label column, cells with a label only
annotation_cells <- rownames(seurat_obj_full@meta.data)[!is.na(seurat_obj_full@meta.data[[active_celltype_column]])]
if (length(annotation_cells) > 0) {
  annotated_plot_obj <- subset(seurat_obj_full, cells = annotation_cells)
  annotation_plot <- DimPlot(annotated_plot_obj, reduction = "umap", group.by = active_celltype_column, repel = TRUE, label = TRUE)
  save_plot_bundle(annotation_plot, file.path(cfg$qc_plots_dir, paste0(cfg$sample_name, "_umap_", safe_label(active_celltype_column))), width = 10, height = 8)
}

# Save the annotated object
saveRDS(seurat_obj_full, cfg$annotation_rds)
cat(sprintf("Saved annotated Seurat object: %s\n", cfg$annotation_rds))

# annotate_only mode stops here
if (cfg$run_mode == "annotate_only") {
  cat_section("Annotation-Only Mode Complete")
  cat(sprintf("Selected cell type from %s: %s\n", active_celltype_column, paste(selected_labels, collapse = ", ")))
  cat("QC outputs, annotation counts, and the annotated object were generated.\n")
  cat("Rerun with --run-mode=full to subset that cell type and call peaks.\n")
  quit(save = "no", status = 0)
}

cat_section("Cell Type Subsetting")
# Output paths of the selected cell type, and a file with the path of its object
output_paths <- build_celltype_output_paths(cfg, selected_label_tag)
writeLines(unname(output_paths$subset_rds), con = file.path(cfg$seurat_dir, paste0(cfg$sample_name, "_selected_subset_path.txt")))

# Barcodes of the selected cell type, saved one per line
hcells_barcodes <- rownames(seurat_obj_full@meta.data)[seurat_obj_full@meta.data[[active_celltype_column]] %in% selected_labels]
cat(sprintf("Cells matching %s in %s: %d\n", paste(selected_labels, collapse = ", "), active_celltype_column, length(hcells_barcodes)))

write.table(hcells_barcodes, file = output_paths$barcode_file, quote = FALSE, row.names = FALSE, col.names = FALSE)
cat(sprintf("Saved barcode list: %s\n", output_paths$barcode_file))

# Join the RNA layers and keep the selected cells present in the counts
seurat_obj <- seurat_obj_full
seurat_obj[["RNA"]] <- JoinLayers(seurat_obj[["RNA"]])
raw_counts <- GetAssayData(seurat_obj, assay = "RNA", layer = "counts")
valid_cells <- intersect(colnames(raw_counts), hcells_barcodes)
cat(sprintf("Valid cells after RNA layer join: %d\n", length(valid_cells)))

# Stop if no cell is left
if (length(valid_cells) == 0) {
  stop("No valid cells were found for the requested cell label(s).")
}

# New Seurat object with the RNA counts and metadata of those cells
subset_counts <- raw_counts[, valid_cells]
seurat_subset <- CreateSeuratObject(
  counts = subset_counts,
  meta.data = seurat_obj@meta.data[valid_cells, , drop = FALSE]
)

# ATAC assay of those cells with their fragments; add the gene annotation if it is missing
raw_atac <- GetAssayData(seurat_obj, assay = "ATAC", layer = "counts")
subset_atac <- raw_atac[, valid_cells]
frags_subset <- CreateFragmentObject(path = cfg$fragment_path, cells = valid_cells, validate.fragments = TRUE)

chrom_assay <- CreateChromatinAssay(
  counts = subset_atac,
  fragments = frags_subset,
  sep = c(":", "-"),
  genome = "mm10",
  annotation = annotations
)
if (length(Annotation(chrom_assay)) == 0) {
  Annotation(chrom_assay) <- annotations
}
seurat_subset[["ATAC"]] <- chrom_assay
cat(sprintf("Subset Seurat object dimensions: %d features x %d cells\n", nrow(seurat_subset), ncol(seurat_subset)))

# Call peaks on the selected cells with MACS2
cat_section("Peak Calling")
cat(sprintf("Using MACS2 effective genome size: %.3g\n", cfg$peak_calling_genome_size))
peaks_subset <- CallPeaks(
  object = seurat_subset,
  assay = "ATAC",
  name = selected_label_tag,
  macs2.path = cfg$macs2_path,
  outdir = normalizePath(cfg$peaks_dir, mustWork = FALSE),
  effective.genome.size = cfg$peak_calling_genome_size
)

# Keep standard chromosomes; drop blacklist regions when a blacklist_mm10_unified object exists
peaks_subset <- keepStandardChromosomes(peaks_subset, pruning.mode = "coarse")
if (exists("blacklist_mm10_unified")) {
  peaks_subset <- subsetByOverlaps(peaks_subset, blacklist_mm10_unified, invert = TRUE)
} else {
  message("blacklist_mm10_unified not found - skipping blacklist filtering")
}
saveRDS(peaks_subset, output_paths$peaks_rds)
cat(sprintf("Saved called peaks: %s\n", output_paths$peaks_rds))

# Count fragments in the new peaks
frag <- Fragments(seurat_subset[["ATAC"]])[[1]]
peak_counts <- FeatureMatrix(
  fragments = frag,
  features = peaks_subset,
  cells = colnames(seurat_subset)
)
saveRDS(peak_counts, output_paths$peak_counts_rds)
cat(sprintf("Saved peak count matrix: %s\n", output_paths$peak_counts_rds))

# Replace the ATAC assay with the new peak counts
seurat_subset[["ATAC"]] <- CreateChromatinAssay(
  counts = peak_counts,
  fragments = frag,
  annotation = annotations
)
if (length(Annotation(seurat_subset[["ATAC"]])) == 0) {
  Annotation(seurat_subset[["ATAC"]]) <- annotations
}
DefaultAssay(seurat_subset) <- "ATAC"

cat_section("Filtering Low-Expression Genes")
# Keep genes detected in at least gene_frac_threshold of the cells
DefaultAssay(seurat_subset) <- "RNA"
num_cells <- ncol(seurat_subset)
gene_counts <- GetAssayData(seurat_subset, assay = "RNA", layer = "counts")
gene_frac <- Matrix::rowSums(gene_counts > 0) / num_cells
genes_keep <- names(gene_frac[gene_frac >= cfg$gene_frac_threshold])
n_genes_before <- nrow(seurat_subset[["RNA"]])
seurat_subset[["RNA"]] <- subset(seurat_subset[["RNA"]], features = genes_keep)
n_genes_after <- nrow(seurat_subset[["RNA"]])
# Print the genes kept and removed
cat(sprintf("Gene filter threshold: >= %.2f of filtered cells\n", cfg$gene_frac_threshold))
cat(sprintf("Genes before: %d\n", n_genes_before))
cat(sprintf("Genes after:  %d\n", n_genes_after))
cat(sprintf("Genes removed: %d (%.1f%%)\n", n_genes_before - n_genes_after, 100 * (n_genes_before - n_genes_after) / n_genes_before))

# Save the final object
saveRDS(seurat_subset, output_paths$subset_rds)
cat(sprintf("Saved final subset object: %s\n", output_paths$subset_rds))

cat_section("Final Save Verification")
# Reload the saved object and check that the ATAC gene annotation was kept
cat(sprintf("Annotation before save: %d\n", length(Annotation(seurat_subset[["ATAC"]]))))
kidney_check <- readRDS(output_paths$subset_rds)
cat(sprintf("Annotation after reload: %d\n", length(Annotation(kidney_check[["ATAC"]]))))
stopifnot(length(Annotation(kidney_check[["ATAC"]])) > 0)

cat_section("Pipeline Complete")
cat(sprintf("Preprocessing finished successfully for cell type(s): %s\n", paste(selected_labels, collapse = ", ")))
