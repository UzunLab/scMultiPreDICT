#!/usr/bin/env Rscript
# ============================================================================
# Step 08: Aggregate SHAP Feature Importance Results
# ============================================================================
# Aggregates per-gene outputs from 07_shap_feature_importance.R for one backend
# and one or more gene sets.
#
# Usage:
#   Rscript 08_aggregate_shap_results.R --config /path/config.R --backend deepnn
#   Rscript 08_aggregate_shap_results.R --config /path/config.R --backend random_forest --gene-set HVG
# ============================================================================

# Record start time
start_time <- Sys.time()

# ----------------------------------------------------------------------------
# Helpers: command line, config and output folders
# ----------------------------------------------------------------------------
# Folder of this script (from Rscript --file=), "." when sourced interactively
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  "."
}

# Help text printed by --help
print_usage <- function() {
  cat("
Aggregate SHAP Results

Usage:
  Rscript 08_aggregate_shap_results.R [options]

Options:
  --config PATH       Dataset config.R. Defaults to SCMULTIPREDICT_CONFIG.
  --backend BACKEND   deepnn, random_forest, rf, nn. Defaults from SHAP_MODEL_BACKEND.
  --gene-set SET      Target-set label or both. Defaults from MODEL_GENE_SET.
  --feature-arm LABEL ATAC feature arm, e.g. peak_approach or bins_500bp_genomewide.
  --top-n N           Number of features to show in summary plots.
  --help              Show this help.
")
}

# Named options from the command line; unnamed arguments are read as [gene set] [backend]
parse_cli <- function(args) {
  # Defaults for every option
  opts <- list(config = NULL, backend = NULL, gene_set = NULL, feature_arm = NULL, top_n = NULL, help = FALSE)
  positional <- character(0)
  i <- 1L
  # Read each flag and its value
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("--help", "-h")) {
      opts$help <- TRUE
      i <- i + 1L
    } else if (arg %in% c("--config", "-c")) {
      opts$config <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--backend", "--model", "-b")) {
      opts$backend <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--gene-set", "--geneset", "-s")) {
      opts$gene_set <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--feature-arm", "--feature-approach", "--atac-feature-arm")) {
      opts$feature_arm <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg == "--top-n") {
      opts$top_n <- as.integer(args[[i + 1L]])
      i <- i + 2L
    } else {
      positional <- c(positional, arg)
      i <- i + 1L
    }
  }

  # Fill gene set and backend from unnamed arguments if not given as flags
  if (is.null(opts$gene_set) && length(positional) >= 1L) opts$gene_set <- positional[[1L]]
  if (is.null(opts$backend) && length(positional) >= 2L) opts$backend <- positional[[2L]]
  opts
}


# Feature arm label trimmed; NULL when empty
normalize_feature_arm <- function(feature_arm) {
  if (is.null(feature_arm)) return(NULL)
  feature_arm <- trimws(as.character(feature_arm[[1L]]))
  if (!nzchar(feature_arm)) return(NULL)
  feature_arm
}

# Feature arm from --feature-arm, else SHAP_FEATURE_ARM, else the config's ATAC_FEATURE_APPROACH_LABEL
feature_arm_from_cli_env_or_config <- function(cli_feature_arm = NULL) {
  cli_feature_arm <- normalize_feature_arm(cli_feature_arm)
  if (!is.null(cli_feature_arm)) return(cli_feature_arm)

  env_feature_arm <- normalize_feature_arm(Sys.getenv("SHAP_FEATURE_ARM", unset = ""))
  if (!is.null(env_feature_arm)) return(env_feature_arm)

  if (exists("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)) {
    return(normalize_feature_arm(get("ATAC_FEATURE_APPROACH_LABEL", inherits = TRUE)))
  }
  NULL
}

# TRUE for the default called-peak arm, whose outputs sit directly in the SHAP folder
is_default_peak_arm <- function(feature_arm) {
  is.null(feature_arm) || !nzchar(feature_arm) || identical(feature_arm, "peak_approach")
}

# Sets the feature arm in the config and rebuilds the SHAP and figure folders from the config's parameter folders
apply_feature_arm_override <- function(feature_arm) {
  feature_arm <- normalize_feature_arm(feature_arm)
  if (is.null(feature_arm)) return(NULL)

  # Set the arm globally
  ATAC_FEATURE_APPROACH_LABEL <<- feature_arm

  # Rebuild the folders only if all path parts are defined in the config
  required <- c(
    "BASE_RESULTS_DIR", "SAMPLE_NAME", "DIMRED_METHOD_SUFFIX",
    "METACELL_PARAM_DIR", "FEATURE_PARAM_DIR"
  )
  if (all(vapply(required, exists, logical(1), inherits = TRUE))) {
    OUTPUT_SHAP_DIR <<- file.path(
      path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
      "shap_analysis",
      get("SAMPLE_NAME", inherits = TRUE),
      get("DIMRED_METHOD_SUFFIX", inherits = TRUE),
      get("METACELL_PARAM_DIR", inherits = TRUE),
      get("FEATURE_PARAM_DIR", inherits = TRUE)
    )
    OUTPUT_FIGURES_DIR <<- file.path(
      path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
      "figures",
      get("SAMPLE_NAME", inherits = TRUE),
      get("DIMRED_METHOD_SUFFIX", inherits = TRUE),
      get("METACELL_PARAM_DIR", inherits = TRUE),
      get("FEATURE_PARAM_DIR", inherits = TRUE)
    )
  }

  feature_arm
}

# Output folder of a feature arm: the base folder for peaks, <base>/<arm> otherwise (e.g. bins)
feature_arm_output_root <- function(base_dir, feature_arm) {
  base_dir <- path.expand(base_dir)
  if (is_default_peak_arm(feature_arm)) return(base_dir)
  if (identical(basename(base_dir), feature_arm)) return(base_dir)
  file.path(base_dir, feature_arm)
}

# Backend name mapped to random_forest or deepnn (aliases accepted)
normalize_backend <- function(backend) {
  backend <- tolower(trimws(as.character(backend[[1L]])))
  if (backend %in% c("rf", "randomforest", "random_forest", "random-forest")) {
    return("random_forest")
  }
  if (backend %in% c("nn", "deepnn", "deep_nn", "neural_network", "neural-network", "keras")) {
    return("deepnn")
  }
  stop("Unknown SHAP backend: ", backend, ". Use deepnn or random_forest.")
}

# Folder name of a backend (RandomForest or DeepNN)
backend_label <- function(backend) {
  switch(
    backend,
    random_forest = "RandomForest",
    deepnn = "DeepNN",
    backend
  )
}

# Value of a config variable, or the default when the config does not set it
config_value <- function(name, default = NULL) {
  if (exists(name, inherits = TRUE)) {
    return(get(name, inherits = TRUE))
  }
  default
}

# x, or y when x is NULL
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Config file from --config, else SCMULTIPREDICT_CONFIG, else config_template.R / config.R next to the script
resolve_config_path <- function(config_arg, script_dir) {
  if (!is.null(config_arg) && nzchar(config_arg)) {
    return(normalizePath(path.expand(config_arg), mustWork = TRUE))
  }

  # Use the config given in SCMULTIPREDICT_CONFIG
  env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
  if (nzchar(env_config)) {
    return(normalizePath(path.expand(env_config), mustWork = TRUE))
  }

  # Fall back to a config in the script folder or the working folder
  candidates <- c(
    file.path(script_dir, "config_template.R"),
    file.path(script_dir, "config.R"),
    "config_template.R",
    "config.R"
  )
  for (candidate in candidates) {
    if (file.exists(candidate)) {
      return(normalizePath(candidate, mustWork = TRUE))
    }
  }

  stop("No config found. Pass --config /path/to/config.R or set SCMULTIPREDICT_CONFIG.")
}

# Gene sets to aggregate: --gene-set, else MODEL_GENE_SET; "both" = HVG and Random_genes
gene_sets_from_config <- function(gene_set_arg) {
  if (!is.null(gene_set_arg) && nzchar(gene_set_arg)) {
    if (identical(gene_set_arg, "both")) {
      return(c("HVG", "Random_genes"))
    }
    return(gene_set_arg)
  }

  model_gene_set <- config_value("MODEL_GENE_SET", "HVG")
  if (identical(model_gene_set, "both")) {
    c("HVG", "Random_genes")
  } else {
    model_gene_set
  }
}

# Modality of each feature: ATAC for every feature in the ATAC-only arm
infer_source <- function(feature_vec) {
  rep("ATAC", length(feature_vec))
}

# CSV as a tibble; NULL when the file is missing or unreadable
safe_read_csv <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(readr::read_csv(path, show_col_types = FALSE), error = function(e) NULL)
}

# ----------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------
# Parse the command-line options; print help and exit if asked
opts <- parse_cli(commandArgs(trailingOnly = TRUE))
if (isTRUE(opts$help)) {
  print_usage()
  quit(status = 0)
}

# Load the dataset config (defines the output folders and defaults below)
script_dir <- get_script_dir()
config_path <- resolve_config_path(opts$config, script_dir)
cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Load libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

# Backend, gene sets, number of features in the plots and feature arm (command line first, then config)
backend <- normalize_backend(opts$backend %||% config_value("SHAP_MODEL_BACKEND", "deepnn"))
backend_dir <- backend_label(backend)
gene_sets_to_process <- gene_sets_from_config(opts$gene_set)
top_n <- opts$top_n %||% as.integer(config_value("SHAP_TOP_N_FEATURES", 30L))
feature_arm <- apply_feature_arm_override(feature_arm_from_cli_env_or_config(opts$feature_arm))

# Fallback output folders when the config does not define them
if (!exists("OUTPUT_SHAP_DIR", inherits = TRUE)) {
  OUTPUT_SHAP_DIR <- file.path(
    path.expand(config_value("BASE_RESULTS_DIR", ".")),
    "shap_analysis",
    config_value("SAMPLE_NAME", "sample"),
    config_value("DIMRED_METHOD_SUFFIX", "method")
  )
}
if (!exists("OUTPUT_FIGURES_DIR", inherits = TRUE)) {
  OUTPUT_FIGURES_DIR <- file.path(path.expand(OUTPUT_SHAP_DIR), "figures")
}

# SHAP and figure folders from the config path parts
if (all(vapply(c("BASE_RESULTS_DIR", "SAMPLE_NAME", "DIMRED_METHOD_SUFFIX"), exists, logical(1), inherits = TRUE))) {
  path_parts <- c(
    path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
    "shap_analysis",
    get("SAMPLE_NAME", inherits = TRUE),
    get("DIMRED_METHOD_SUFFIX", inherits = TRUE)
  )
  figure_parts <- c(
    path.expand(get("BASE_RESULTS_DIR", inherits = TRUE)),
    "figures",
    get("SAMPLE_NAME", inherits = TRUE),
    get("DIMRED_METHOD_SUFFIX", inherits = TRUE)
  )
  if (exists("METACELL_PARAM_DIR", inherits = TRUE)) {
    path_parts <- c(path_parts, get("METACELL_PARAM_DIR", inherits = TRUE))
    figure_parts <- c(figure_parts, get("METACELL_PARAM_DIR", inherits = TRUE))
  }
  if (exists("FEATURE_PARAM_DIR", inherits = TRUE)) {
    path_parts <- c(path_parts, get("FEATURE_PARAM_DIR", inherits = TRUE))
    figure_parts <- c(figure_parts, get("FEATURE_PARAM_DIR", inherits = TRUE))
  }
  OUTPUT_SHAP_DIR <- do.call(file.path, as.list(path_parts))
  OUTPUT_FIGURES_DIR <- do.call(file.path, as.list(figure_parts))
}

# Run settings in the log
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 080: Aggregate SHAP Feature Importance\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", config_value("SAMPLE_NAME", "unknown")))
cat(sprintf("  Backend: %s\n", backend_dir))
cat(sprintf("  Feature arm: %s\n", feature_arm %||% "default"))
cat(sprintf("  Gene sets: %s\n", paste(gene_sets_to_process, collapse = ", ")))
cat(sprintf("  SHAP dir: %s\n", path.expand(feature_arm_output_root(OUTPUT_SHAP_DIR, feature_arm))))
cat("\n")

# ----------------------------------------------------------------------------
# Aggregation, one gene set at a time
# ----------------------------------------------------------------------------
for (gene_set_name in gene_sets_to_process) {
  # Print a header for this gene set
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Processing Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")

  # Per-gene SHAP folders of this backend and gene set; aggregated tables and figures go to "aggregated" subfolders
  shap_base <- file.path(path.expand(feature_arm_output_root(OUTPUT_SHAP_DIR, feature_arm)), backend_dir, gene_set_name)
  output_dir <- file.path(shap_base, "aggregated")
  fig_dir <- file.path(path.expand(feature_arm_output_root(OUTPUT_FIGURES_DIR, feature_arm)), "SHAP", backend_dir, gene_set_name, "aggregated")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

  # One folder per target gene (the aggregated folder excluded)
  gene_dirs <- list.dirs(shap_base, recursive = FALSE, full.names = TRUE)
  gene_dirs <- gene_dirs[basename(gene_dirs) != "aggregated"]

  # Per-gene tables and genes without results
  shap_results <- list()
  genes_missing <- character(0)

  # Read each gene's SHAP table; genes without a readable, non-empty table are counted as missing
  for (gene_dir in gene_dirs) {
    gene_name <- basename(gene_dir)
    shap_file <- file.path(gene_dir, "shap_feature_importance.csv")
    shap_df <- safe_read_csv(shap_file)

    if (is.null(shap_df) || nrow(shap_df) == 0) {
      genes_missing <- c(genes_missing, gene_name)
      next
    }

    # Fill identifier columns missing from a per-gene table (a random forest table without SHAPExplainer is labelled
    # KernelExplainer_legacy)
    if (!"Gene" %in% names(shap_df)) shap_df$Gene <- gene_name
    if (!"GeneSet" %in% names(shap_df)) shap_df$GeneSet <- gene_set_name
    if (!"ModelBackend" %in% names(shap_df)) shap_df$ModelBackend <- backend_dir
    if (!"SHAPExplainer" %in% names(shap_df)) {
      shap_df$SHAPExplainer <- if (identical(backend_dir, "RandomForest")) {
        "KernelExplainer_legacy"
      } else {
        "KernelExplainer"
      }
    }
    if (!"MeanSHAP" %in% names(shap_df)) shap_df$MeanSHAP <- NA_real_

    # Same column types in every gene's table so the tables can be stacked
    character_columns <- intersect(
      c("Gene", "GeneSet", "ModelBackend", "ModelSource", "SHAPExplainer", "Feature", "Source"),
      names(shap_df)
    )
    shap_df[character_columns] <- lapply(shap_df[character_columns], as.character)
    numeric_columns <- intersect(c("MeanAbsSHAP", "MeanSHAP", "N_Cells_Explained"), names(shap_df))
    shap_df[numeric_columns] <- lapply(shap_df[numeric_columns], as.numeric)

    shap_results[[gene_name]] <- shap_df
  }

  # Print the gene counts
  cat(sprintf("  Genes with SHAP results: %d\n", length(shap_results)))
  cat(sprintf("  Gene directories missing readable SHAP results: %d\n", length(genes_missing)))

  # Skip the gene set if no gene has SHAP results
  if (length(shap_results) == 0) {
    cat("  WARNING: No SHAP results found. Run 07_shap_feature_importance.R first.\n")
    next
  }

  # All genes in one table, each feature labelled RNA or ATAC
  all_shap <- dplyr::bind_rows(shap_results)
  all_shap <- all_shap %>%
    mutate(Source = infer_source(Feature))

  # Stop if the genes were explained with different SHAP explainers (their values are not comparable)
  explainer_values <- sort(unique(na.omit(as.character(all_shap$SHAPExplainer))))
  if (length(explainer_values) == 0L) {
    explainer_values <- "unknown"
  }
  if (length(explainer_values) > 1L) {
    stop(
      "Mixed SHAP explainers found in ", shap_base, ": ",
      paste(explainer_values, collapse = ", "),
      ". Rerun all genes with the same SHAP script before aggregating."
    )
  }
  shap_explainer_label <- explainer_values[[1L]]
  cat(sprintf("  SHAP explainer: %s\n", shap_explainer_label))

  # Combined table: one row per gene and feature
  combined_file <- file.path(output_dir, "all_genes_shap_combined.csv")
  readr::write_csv(all_shap, combined_file)

  # Global importance per feature: mean, median and SD of its mean |SHAP| across genes, its mean and median signed
  # SHAP, and the number of genes it was a feature of; ranked by mean |SHAP|
  global_importance <- all_shap %>%
    group_by(Feature, Source, ModelBackend, GeneSet, SHAPExplainer) %>%
    summarise(
      Mean_SHAP = mean(MeanAbsSHAP, na.rm = TRUE),
      Median_SHAP = median(MeanAbsSHAP, na.rm = TRUE),
      SD_SHAP = sd(MeanAbsSHAP, na.rm = TRUE),
      MeanSignedSHAP = mean(MeanSHAP, na.rm = TRUE),
      MedianSignedSHAP = median(MeanSHAP, na.rm = TRUE),
      N_Genes = n_distinct(Gene),
      .groups = "drop"
    ) %>%
    arrange(desc(Mean_SHAP))
  readr::write_csv(global_importance, file.path(output_dir, "global_feature_importance.csv"))

  # The same features ranked by the size of their mean signed SHAP (direction of effect)
  global_signed_importance <- global_importance %>%
    filter(is.finite(MeanSignedSHAP)) %>%
    mutate(AbsMeanSignedSHAP = abs(MeanSignedSHAP)) %>%
    arrange(desc(AbsMeanSignedSHAP))
  readr::write_csv(global_signed_importance, file.path(output_dir, "global_signed_feature_effects.csv"))

  # Top 20 features of each gene by mean |SHAP|
  top20_per_gene <- all_shap %>%
    group_by(Gene) %>%
    slice_max(order_by = MeanAbsSHAP, n = 20, with_ties = FALSE) %>%
    ungroup()

  # Number and percentage of genes with each feature among their top 20
  feature_frequency <- top20_per_gene %>%
    count(Feature, Source, name = "Frequency") %>%
    arrange(desc(Frequency)) %>%
    mutate(Pct_Genes = 100 * Frequency / n_distinct(all_shap$Gene))
  readr::write_csv(feature_frequency, file.path(output_dir, "feature_frequency_in_top20.csv"))

  # Per gene and modality: total, mean and signed SHAP of its top-20 features and the modality's share of the top-20
  # total |SHAP|
  per_gene_source_contribution <- top20_per_gene %>%
    group_by(Gene, Source) %>%
    summarise(
      Top20_TotalAbsSHAP = sum(MeanAbsSHAP, na.rm = TRUE),
      Top20_MeanAbsSHAP = mean(MeanAbsSHAP, na.rm = TRUE),
      Top20_MeanSignedSHAP = mean(MeanSHAP, na.rm = TRUE),
      N_Top20_Features = n(),
      .groups = "drop_last"
    ) %>%
    mutate(
      Top20_TotalAbsSHAP_AllSources = sum(Top20_TotalAbsSHAP, na.rm = TRUE),
      Top20_Proportion = ifelse(Top20_TotalAbsSHAP_AllSources > 0, Top20_TotalAbsSHAP / Top20_TotalAbsSHAP_AllSources, NA_real_)
    ) %>%
    ungroup() %>%
    arrange(Gene, Source)
  readr::write_csv(per_gene_source_contribution, file.path(output_dir, "per_gene_source_contribution_top20.csv"))

  # RNA vs ATAC over all gene-feature pairs: number of features and mean, median and total |SHAP|
  source_comparison <- all_shap %>%
    group_by(Source, SHAPExplainer) %>%
    summarise(
      N_Features = n_distinct(Feature),
      Mean_SHAP = mean(MeanAbsSHAP, na.rm = TRUE),
      Median_SHAP = median(MeanAbsSHAP, na.rm = TRUE),
      Total_SHAP = sum(MeanAbsSHAP, na.rm = TRUE),
      .groups = "drop"
    )
  readr::write_csv(source_comparison, file.path(output_dir, "source_comparison.csv"))

  # One-row summary of the gene set: counts, mean |SHAP| per modality and the top feature
  summary_stats <- data.frame(
    ModelBackend = backend_dir,
    GeneSet = gene_set_name,
    SHAPExplainer = shap_explainer_label,
    N_Genes = dplyr::n_distinct(all_shap$Gene),
    N_Features = dplyr::n_distinct(all_shap$Feature),
    N_ATAC_Features = dplyr::n_distinct(all_shap$Feature[all_shap$Source == "ATAC"]),
    N_RNA_Features = dplyr::n_distinct(all_shap$Feature[all_shap$Source == "RNA"]),
    Mean_ATAC_SHAP = mean(all_shap$MeanAbsSHAP[all_shap$Source == "ATAC"], na.rm = TRUE),
    Mean_RNA_SHAP = mean(all_shap$MeanAbsSHAP[all_shap$Source == "RNA"], na.rm = TRUE),
    Top_Feature = global_importance$Feature[[1L]],
    Top_Feature_SHAP = global_importance$Mean_SHAP[[1L]],
    stringsAsFactors = FALSE
  )
  readr::write_csv(summary_stats, file.path(output_dir, "summary_statistics.csv"))

  # --------------------------------------------------------------------------
  # Summary plots (PNG and PDF)
  # --------------------------------------------------------------------------
  # Colours of the modalities and of the effect directions
  source_palette <- c("RNA" = "#4C78A8", "ATAC" = "#59A14F")
  direction_palette <- c("Pushes prediction up" = "#C44E5C", "Pushes prediction down" = "#4C78A8")

  # Labels cut to `width` characters with "..."
  shorten_labels <- function(x, width = 42L) {
    x <- as.character(x)
    too_long <- nchar(x) > width
    x[too_long] <- paste0(substr(x[too_long], 1L, width - 3L), "...")
    x
  }
  # Shortened labels, numbered when shortening makes two the same
  make_display_labels <- function(features, width = 42L) {
    labels <- shorten_labels(features, width = width)
    if (anyDuplicated(labels)) {
      labels <- paste0(labels, " [", seq_along(labels), "]")
    }
    labels
  }
  # Plot theme: white background, framed panel, legend at the bottom
  shap_plot_theme <- function(base_size = 11) {
    theme_classic(base_size = base_size, base_family = "sans") +
      theme(
        text = element_text(family = "sans", color = "#000000"),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        panel.border = element_rect(fill = NA, color = "#333333", linewidth = 0.55),
        axis.line = element_line(color = "#333333", linewidth = 0.45),
        axis.ticks = element_line(color = "#333333", linewidth = 0.4),
        axis.text = element_text(color = "#000000"),
        axis.title = element_text(color = "#000000", size = base_size + 1),
        plot.title = element_text(color = "#000000", size = base_size + 5, hjust = 0, face = "bold"),
        plot.subtitle = element_text(color = "#4D4D4D", size = base_size + 0.5, hjust = 0, margin = margin(b = 8)),
        legend.title = element_text(color = "#000000"),
        legend.text = element_text(color = "#000000"),
        legend.position = "bottom",
        plot.margin = margin(10, 14, 10, 10)
      )
  }
  # Saves a plot as PNG and as PDF (cairo when available) with the same name
  save_plot_pair <- function(path_png, plot, width, height, dpi = 450, bg = "white") {
    path_pdf <- sub("\\.png$", ".pdf", path_png)
    ggplot2::ggsave(path_png, plot, width = width, height = height, dpi = dpi, bg = bg, limitsize = FALSE)
    pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
    ggplot2::ggsave(path_pdf, plot, width = width, height = height, device = pdf_device, bg = bg, limitsize = FALSE)
    invisible(c(png = path_png, pdf = path_pdf))
  }

  # 01: top features by mean |SHAP| across genes, coloured by modality
  p1_data <- global_importance %>%
    slice_head(n = top_n) %>%
    mutate(
      Feature_Label = make_display_labels(Feature, width = 46L),
      Feature_Label = factor(Feature_Label, levels = rev(Feature_Label))
    )
  p1 <- ggplot(p1_data, aes(x = Mean_SHAP, y = Feature_Label, fill = Source)) +
    geom_col(width = 0.72, alpha = 0.95) +
    scale_fill_manual(values = source_palette, na.value = "#8C8C8C") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.06)), labels = scales::label_number(accuracy = 0.001)) +
    labs(
      title = "Global SHAP feature importance",
      subtitle = sprintf("%s | %s | top %d features", backend_dir, shap_explainer_label, top_n),
      x = "Mean absolute SHAP across target genes",
      y = NULL,
      fill = "Feature type"
    ) +
    shap_plot_theme(base_size = 11) +
    theme(axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)))
  save_plot_pair(file.path(fig_dir, "01_global_feature_importance.png"), p1, width = 10.2, height = max(6.2, top_n * 0.23))

  # 02: features most often among the genes' top 20
  p2_data <- feature_frequency %>%
    slice_head(n = top_n) %>%
    mutate(
      Feature_Label = make_display_labels(Feature, width = 46L),
      Feature_Label = factor(Feature_Label, levels = rev(Feature_Label))
    )
  p2 <- ggplot(p2_data, aes(x = Frequency, y = Feature_Label, fill = Source)) +
    geom_col(width = 0.72, alpha = 0.95) +
    scale_fill_manual(values = source_palette, na.value = "#8C8C8C") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.06)), breaks = scales::pretty_breaks()) +
    labs(
      title = "Feature recurrence in top SHAP rankings",
      subtitle = sprintf("Number of target genes where feature appears in the top 20 | %s", gene_set_name),
      x = "Number of target genes",
      y = NULL,
      fill = "Feature type"
    ) +
    shap_plot_theme(base_size = 11) +
    theme(axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)))
  save_plot_pair(file.path(fig_dir, "02_feature_frequency_top20.png"), p2, width = 10.2, height = max(6.2, top_n * 0.23))

  # 03: distribution of mean |SHAP| of the ATAC gene-feature pairs (log scale, zeros left out)
  p3 <- all_shap %>%
    filter(is.finite(MeanAbsSHAP), MeanAbsSHAP > 0) %>%
    mutate(Predictor_Group = "ATAC predictors") %>%
    ggplot(aes(x = Predictor_Group, y = MeanAbsSHAP)) +
    geom_violin(fill = source_palette[["ATAC"]], alpha = 0.58, trim = FALSE, color = NA) +
    geom_boxplot(
      width = 0.16, fill = source_palette[["ATAC"]], alpha = 0.9,
      outlier.shape = NA, color = "#2F3437"
    ) +
    scale_y_log10(labels = scales::label_scientific(digits = 2)) +
    labs(
      title = "ATAC predictor importance distribution",
      subtitle = sprintf(
        "%s | %s | each value is one predictor-target pair",
        backend_dir, shap_explainer_label
      ),
      x = NULL,
      y = "Mean |SHAP| (log scale)"
    ) +
    shap_plot_theme(base_size = 11) +
    theme(
      legend.position = "none",
      panel.grid.major.y = element_line(color = "#E7E9EC", linewidth = 0.35),
      panel.grid.major.x = element_blank()
    )
  save_plot_pair(file.path(fig_dir, "03_source_shap_distribution.png"), p3, width = 6.8, height = 5.6)

  # Remove plots 04, 05 and 07 if present in the folder (this script does not make them)
  unlink(file.path(fig_dir, "04_source_composition_top20.png"))
  unlink(file.path(fig_dir, "04_source_composition_top20.pdf"))
  unlink(file.path(fig_dir, c(
    "05_shap_heatmap.png",
    "05_shap_heatmap.pdf",
    "07_signed_shap_heatmap.png",
    "07_signed_shap_heatmap.pdf"
  )))

  # 06: genes ranked by the ATAC share of their top-20 |SHAP| (genes with no ATAC feature in the top 20 left out;
  # a placeholder plot when no gene has one)
  atac_contribution <- per_gene_source_contribution %>%
    filter(Source == "ATAC") %>%
    mutate(
      ATAC_Proportion = Top20_Proportion,
      ATAC_TotalAbsSHAP = Top20_TotalAbsSHAP,
      Gene_Label = make_display_labels(Gene, width = 38L)
    ) %>%
    filter(is.finite(ATAC_Proportion), ATAC_Proportion > 0) %>%
    arrange(desc(ATAC_Proportion), desc(ATAC_TotalAbsSHAP))

  if (nrow(atac_contribution) > 0L) {
    p6_data <- atac_contribution %>%
      slice_head(n = min(top_n, nrow(atac_contribution))) %>%
      mutate(Gene_Label = factor(Gene_Label, levels = rev(Gene_Label)))

    p6 <- ggplot(p6_data, aes(x = ATAC_Proportion, y = Gene_Label)) +
      geom_col(width = 0.72, fill = source_palette[["ATAC"]], alpha = 0.95) +
      geom_text(
        aes(label = scales::percent(ATAC_Proportion, accuracy = 0.1)),
        hjust = -0.12,
        size = 3.2,
        color = "#2F3437"
      ) +
      scale_x_continuous(
        labels = scales::percent_format(accuracy = 1),
        expand = expansion(mult = c(0, 0.18))
      ) +
      labs(
        title = "Target genes with ATAC contribution",
        subtitle = "ATAC share among each target gene's top 20 absolute SHAP features; genes with 0% ATAC omitted",
        x = "ATAC share of top-20 absolute SHAP",
        y = NULL
      ) +
      shap_plot_theme(base_size = 11) +
      theme(axis.text.y = element_text(size = 9))
    save_plot_pair(
      file.path(fig_dir, "06_per_gene_source_contribution_top20.png"),
      p6,
      width = 9.2,
      height = max(4.8, nrow(p6_data) * 0.34)
    )
  } else {
    p6 <- ggplot(data.frame(x = 0, y = 0), aes(x, y)) +
      geom_text(
        label = "No ATAC features appeared among the top 20 SHAP features for any target gene.",
        size = 4.2,
        color = "#2F3437"
      ) +
      labs(
        title = "Target genes with ATAC contribution",
        subtitle = "ATAC share among each target gene's top 20 absolute SHAP features",
        x = NULL,
        y = NULL
      ) +
      shap_plot_theme(base_size = 11) +
      theme(
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank()
      )
    save_plot_pair(file.path(fig_dir, "06_per_gene_source_contribution_top20.png"), p6, width = 8.2, height = 4.5)
  }


  # 08: top features by size of mean signed SHAP, coloured by direction
  if (nrow(global_signed_importance) > 0L) {
    p8_data <- global_signed_importance %>%
      slice_head(n = top_n) %>%
      mutate(
        Feature_Label = make_display_labels(Feature, width = 46L),
        Direction = ifelse(MeanSignedSHAP >= 0, "Pushes prediction up", "Pushes prediction down"),
        Feature_Label = factor(Feature_Label, levels = rev(Feature_Label))
      )
    p8 <- ggplot(p8_data, aes(x = MeanSignedSHAP, y = Feature_Label, fill = Direction)) +
      geom_vline(xintercept = 0, color = "#2F3437", linewidth = 0.35) +
      geom_col(width = 0.72, alpha = 0.95) +
      scale_fill_manual(values = direction_palette) +
      scale_x_continuous(expand = expansion(mult = c(0.08, 0.08)), labels = scales::label_number(accuracy = 0.001)) +
      labs(
        title = "Global signed SHAP effects",
        subtitle = sprintf("%s | top %d by absolute signed effect", gene_set_name, top_n),
        x = "Mean signed SHAP across target genes",
        y = NULL,
        fill = NULL
      ) +
      shap_plot_theme(base_size = 11) +
      theme(axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)))
    save_plot_pair(file.path(fig_dir, "08_global_signed_feature_effects.png"), p8, width = 10.2, height = max(6.2, top_n * 0.23))
  }

  # Print the output paths
  cat(sprintf("  Saved combined CSV: %s\n", combined_file))
  cat(sprintf("  Saved aggregate outputs: %s\n", output_dir))
  cat(sprintf("  Saved aggregate figures: %s\n", fig_dir))
}

# Total run time in the log
end_time <- Sys.time()
runtime <- difftime(end_time, start_time, units = "mins")

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 080 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Total runtime: %.2f minutes\n", as.numeric(runtime)))
