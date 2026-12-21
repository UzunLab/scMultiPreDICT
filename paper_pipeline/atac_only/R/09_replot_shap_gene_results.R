#!/usr/bin/env Rscript
# ============================================================================
# Step 09: Replot Existing SHAP Gene Results
# ============================================================================
# Reloads saved per-gene SHAP outputs from 07_shap_feature_importance.R and
# regenerates publication-quality PNG/PDF figures without recomputing SHAP.
# ============================================================================

# Record start time
start_time <- Sys.time()

# Folder of this script, taken from the --file= argument ("." if not run with Rscript)
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  "."
}

# Print the command-line help text
print_usage <- function() {
  cat("
Replot Existing SHAP Gene Results

Usage:
  Rscript 09_replot_shap_gene_results.R --config /path/config.R --gene GENE [options]

Options:
  --config PATH                  Dataset config.R. Defaults to SCMULTIPREDICT_CONFIG.
  --gene GENE                    Target gene to replot. Required.
  --gene-set SET                 Target-set label. Defaults from MODEL_GENE_SET.
  --backend BACKEND              deepnn, random_forest, rf, nn. Defaults from SHAP_MODEL_BACKEND.
  --feature-arm LABEL            ATAC feature arm, e.g. peak_approach or bins_500bp_genomewide.
  --top-n N                      Number of features in the summary bar plot.
  --help                         Show this help.
")
}

# Parse the command-line options into a list
parse_cli <- function(args) {
  # Defaults for every option
  opts <- list(
    config = NULL,
    gene = NULL,
    gene_set = NULL,
    backend = NULL,
    feature_arm = NULL,
    top_n = NULL,
    help = FALSE
  )
  # Arguments without a flag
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
    } else if (arg %in% c("--gene", "-g")) {
      opts$gene <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--gene-set", "--geneset", "-s")) {
      opts$gene_set <- args[[i + 1L]]
      i <- i + 2L
    } else if (arg %in% c("--backend", "--model", "-b")) {
      opts$backend <- args[[i + 1L]]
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

  # Fill gene, gene set and backend from positional arguments if not given as flags
  if (is.null(opts$gene) && length(positional) >= 1L) opts$gene <- positional[[1L]]
  if (is.null(opts$gene_set) && length(positional) >= 2L) opts$gene_set <- positional[[2L]]
  if (is.null(opts$backend) && length(positional) >= 3L) opts$backend <- positional[[3L]]
  opts
}

# x if not NULL, else y
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Map backend aliases to deepnn or random_forest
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

# Folder label for a backend
backend_label <- function(backend) {
  switch(
    backend,
    random_forest = "RandomForest",
    deepnn = "DeepNN",
    backend
  )
}

# Value of a config variable, or the default if it is not defined
config_value <- function(name, default = NULL) {
  if (exists(name, inherits = TRUE)) {
    return(get(name, inherits = TRUE))
  }
  default
}

# Config path from --config, else SCMULTIPREDICT_CONFIG, else a config next to this script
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

# Cairo bitmaps and a sans font for PDF and PostScript output
options(bitmapType = "cairo")
try(grDevices::pdf.options(family = "sans"), silent = TRUE)
try(grDevices::ps.options(family = "sans"), silent = TRUE)

# Trimmed feature-arm label, or NULL if empty
normalize_feature_arm <- function(feature_arm) {
  if (is.null(feature_arm)) return(NULL)
  feature_arm <- trimws(as.character(feature_arm[[1L]]))
  if (!nzchar(feature_arm)) return(NULL)
  feature_arm
}

# Feature arm from the command line, else SHAP_FEATURE_ARM, else the config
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

# TRUE for the default peak arm (NULL, empty or peak_approach)
is_default_peak_arm <- function(feature_arm) {
  is.null(feature_arm) || !nzchar(feature_arm) || identical(feature_arm, "peak_approach")
}

# Add the arm subfolder unless it is the default peak arm or already in the path
feature_arm_output_root <- function(base_dir, feature_arm) {
  base_dir <- path.expand(base_dir)
  if (is_default_peak_arm(feature_arm)) return(base_dir)
  if (identical(basename(base_dir), feature_arm)) return(base_dir)
  file.path(base_dir, feature_arm)
}

# Feature type: every feature is ATAC in the ATAC-only arm
infer_feature_source <- function(feature) {
  rep("ATAC", length(feature))
}

# Cut labels longer than width and add "..."
shorten_labels <- function(x, width = 42L) {
  x <- as.character(x)
  too_long <- nchar(x) > width
  x[too_long] <- paste0(substr(x[too_long], 1L, width - 3L), "...")
  x
}

# Short labels, numbered if any are duplicated
make_display_labels <- function(features, width = 42L) {
  labels <- shorten_labels(features, width = width)
  if (anyDuplicated(labels)) {
    labels <- paste0(labels, " [", seq_along(labels), "]")
  }
  labels
}

# ggplot theme for the SHAP plots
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

# Save a plot as PNG and PDF
save_plot_pair <- function(path_png, plot, width, height, dpi = 450, bg = "white") {
  # HPC-safe plot saving for ATAC SHAP plots.
  # Some compute nodes fail while drawing ggplot/grid text with:
  #   invalid font type
  # Plot files are useful, but plot-saving errors should not kill replot jobs.
  path_pdf <- sub("\\.png$", ".pdf", path_png)

  plot <- plot + ggplot2::theme(text = ggplot2::element_text(family = "sans"))

  png_device <- if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png
  } else if (isTRUE(capabilities("cairo"))) {
    function(filename, width, height, units, res, bg, ...) {
      grDevices::png(
        filename = filename, width = width, height = height,
        units = units, res = res, bg = bg, type = "cairo", ...
      )
    }
  } else {
    "png"
  }

  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"

  png_ok <- tryCatch({
    ggplot2::ggsave(
      filename = path_png, plot = plot, width = width, height = height,
      dpi = dpi, bg = bg, device = png_device, limitsize = FALSE
    )
    TRUE
  }, error = function(e) {
    warning("PNG plot save failed for ", path_png, ": ", conditionMessage(e))
    FALSE
  })

  pdf_ok <- tryCatch({
    ggplot2::ggsave(
      filename = path_pdf, plot = plot, width = width, height = height,
      bg = bg, device = pdf_device, limitsize = FALSE
    )
    TRUE
  }, error = function(e) {
    warning("PDF plot save failed for ", path_pdf, ": ", conditionMessage(e))
    FALSE
  })

  if (!png_ok && !pdf_ok) {
    warning("Both PNG and PDF plot saves failed. Continuing without this plot.")
  }

  invisible(c(
    png = if (png_ok) path_png else NA_character_,
    pdf = if (pdf_ok) path_pdf else NA_character_
  ))
}

# Parse the command-line options
opts <- parse_cli(commandArgs(trailingOnly = TRUE))
# Print help and exit if asked
if (isTRUE(opts$help)) {
  print_usage()
  quit(status = 0)
}
# Stop if no gene is given
if (is.null(opts$gene) || !nzchar(opts$gene)) {
  print_usage()
  stop("--gene is required.")
}

# Find and load the config
script_dir <- get_script_dir()
config_path <- resolve_config_path(opts$config, script_dir)
cat("Loading configuration from:", config_path, "\n")
source(config_path)

# Target gene and gene set (from the options, else the config, else HVG)
gene_name <- trimws(opts$gene)
gene_set_name <- if (!is.null(opts$gene_set) && nzchar(opts$gene_set)) {
  trimws(opts$gene_set)
} else if (exists("MODEL_GENE_SET", inherits = TRUE) &&
           !identical(MODEL_GENE_SET, "both")) {
  as.character(MODEL_GENE_SET)
} else {
  "HVG"
}
# Backend, its folder label and number of plotted features
backend <- normalize_backend(opts$backend %||% config_value("SHAP_MODEL_BACKEND", "deepnn"))
backend_dir <- backend_label(backend)
SHAP_TOP_N_FEATURES <- opts$top_n %||% as.integer(config_value("SHAP_TOP_N_FEATURES", 30L))

# Default SHAP folder if not defined in the config
if (!exists("OUTPUT_SHAP_DIR", inherits = TRUE)) {
  OUTPUT_SHAP_DIR <- file.path(
    path.expand(config_value("BASE_RESULTS_DIR", ".")),
    "shap_analysis",
    config_value("SAMPLE_NAME", "sample"),
    config_value("DIMRED_METHOD_SUFFIX", "method")
  )
}
# Default figure folder if not defined in the config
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

# Feature arm and the SHAP and figure folders for it
feature_arm <- feature_arm_from_cli_env_or_config(opts$feature_arm)
shap_root_dir <- feature_arm_output_root(OUTPUT_SHAP_DIR, feature_arm)
figures_root_dir <- feature_arm_output_root(OUTPUT_FIGURES_DIR, feature_arm)

# SHAP and figure folders of this gene
shap_out_dir <- file.path(path.expand(shap_root_dir), backend_dir, gene_set_name, gene_name)
fig_dir <- file.path(path.expand(figures_root_dir), "SHAP", backend_dir, gene_set_name, gene_name)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Saved raw SHAP file; stop if missing
raw_file <- file.path(shap_out_dir, "shap_values_raw.rds")
if (!file.exists(raw_file)) {
  stop("Saved raw SHAP file not found: ", raw_file)
}

# Load libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

# Print the run settings
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 090: Replot Existing SHAP Results\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", config_value("SAMPLE_NAME", "unknown")))
cat(sprintf("  Gene: %s\n", gene_name))
cat(sprintf("  Gene set: %s\n", gene_set_name))
cat(sprintf("  Backend: %s\n", backend_dir))
cat(sprintf("  Feature arm: %s\n", feature_arm %||% "default"))
cat(sprintf("  Raw SHAP file: %s\n", raw_file))
cat("\n")

# Load the saved SHAP values and feature values
raw <- readRDS(raw_file)
shap_vals <- as.matrix(raw$shap_values)
feature_values <- as.matrix(raw$feature_values)

# Feature names from the saved file, else from the matrix columns
feature_names <- raw$feature_names %||% colnames(shap_vals) %||% colnames(feature_values)
if (is.null(feature_names)) {
  stop("Could not determine feature names from saved SHAP output: ", raw_file)
}
feature_names <- as.character(feature_names)

# Transpose if features are in rows; stop if the columns still do not match
if (ncol(shap_vals) != length(feature_names) && nrow(shap_vals) == length(feature_names)) {
  shap_vals <- t(shap_vals)
}
if (ncol(shap_vals) != length(feature_names)) {
  stop("Saved SHAP matrix columns do not match feature names for gene: ", gene_name)
}
colnames(shap_vals) <- feature_names

# Name the feature value columns and rows
if (ncol(feature_values) == length(feature_names)) {
  colnames(feature_values) <- feature_names
}
if (!is.null(raw$cell_ids) && nrow(feature_values) == length(raw$cell_ids)) {
  rownames(feature_values) <- raw$cell_ids
}

# Colors for feature type and SHAP direction
source_palette <- c("RNA" = "#4C78A8", "ATAC" = "#59A14F")
direction_palette <- c("Net positive" = "#C44E5C", "Net negative" = "#4C78A8")

# Per-feature mean |SHAP|, mean signed SHAP and fraction of positive and negative values
mean_abs_shap <- colMeans(abs(shap_vals), na.rm = TRUE)
mean_signed_shap <- colMeans(shap_vals, na.rm = TRUE)
positive_fraction <- colMeans(shap_vals > 0, na.rm = TRUE)
negative_fraction <- colMeans(shap_vals < 0, na.rm = TRUE)
# Explainer and model source from the saved file, else defaults
shap_explainer <- raw$shap_explainer %||% ifelse(identical(backend, "random_forest"), "TreeSHAP_ranger", "KernelExplainer")
model_source <- raw$model_source %||% "saved_shap_values_raw.rds"

# Per-feature importance table
imp_df <- data.frame(
  Gene = gene_name,
  GeneSet = raw$gene_set %||% gene_set_name,
  ModelBackend = raw$backend %||% backend_dir,
  ModelSource = model_source,
  SHAPExplainer = shap_explainer,
  Feature = feature_names,
  Source = infer_feature_source(feature_names),
  MeanAbsSHAP = mean_abs_shap,
  MeanSignedSHAP = mean_signed_shap,
  PositiveFraction = positive_fraction,
  NegativeFraction = negative_fraction,
  # Retained for compatibility with existing aggregation scripts.
  MeanSHAP = mean_signed_shap,
  N_Cells_Explained = nrow(shap_vals),
  stringsAsFactors = FALSE
)
# Sort by mean |SHAP|, highest first
imp_df <- imp_df[order(imp_df$MeanAbsSHAP, decreasing = TRUE), , drop = FALSE]

# Save the importance table
imp_csv <- file.path(shap_out_dir, "shap_feature_importance.csv")
readr::write_csv(imp_df, imp_csv)

# Top features for the plots
top_n <- min(SHAP_TOP_N_FEATURES, nrow(imp_df))
plot_df <- imp_df[seq_len(top_n), , drop = FALSE]
plot_df$FeatureLabel <- make_display_labels(plot_df$Feature, width = 44L)
plot_df$FeatureLabel <- factor(plot_df$FeatureLabel, levels = rev(plot_df$FeatureLabel))
# Plot height grows with the number of features
plot_height <- max(5.8, top_n * 0.22)

# Bar plot of mean |SHAP| colored by feature type
plot_path <- file.path(
  fig_dir,
  paste0("shap_summary_", backend_dir, "_", gene_name, ".png")
)
p <- ggplot(plot_df, aes(x = MeanAbsSHAP, y = FeatureLabel, fill = Source)) +
  geom_col(width = 0.72, alpha = 0.95) +
  scale_fill_manual(values = source_palette, na.value = "#8C8C8C") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06)), labels = scales::label_number(accuracy = 0.001)) +
  labs(
    title = gene_name,
    subtitle = sprintf("%s %s feature importance | top %d features", backend_dir, shap_explainer, top_n),
    x = "Mean absolute SHAP value",
    y = NULL,
    fill = "Feature type"
  ) +
  shap_plot_theme(base_size = 11) +
  theme(axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)))
# Save the bar plot
save_plot_pair(plot_path, p, width = 9.5, height = plot_height)

# Lollipop plot of mean signed SHAP for the top features
signed_plot_path <- file.path(
  fig_dir,
  paste0("shap_signed_summary_", backend_dir, "_", gene_name, ".png")
)
signed_df <- plot_df
signed_df$Direction <- ifelse(signed_df$MeanSignedSHAP >= 0, "Net positive", "Net negative")
p_signed <- ggplot(signed_df, aes(y = FeatureLabel)) +
  geom_vline(xintercept = 0, color = "#2F3437", linewidth = 0.35) +
  geom_segment(
    aes(x = 0, xend = MeanSignedSHAP, yend = FeatureLabel, color = Direction),
    linewidth = 0.75, alpha = 0.80
  ) +
  geom_point(
    aes(x = MeanSignedSHAP, color = Direction, size = MeanAbsSHAP),
    alpha = 0.95
  ) +
  scale_color_manual(values = direction_palette) +
  scale_size_continuous(range = c(2.2, 6.2), name = "Mean |SHAP|") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.08)), labels = scales::label_number(accuracy = 0.001)) +
  labs(
    title = paste0(gene_name, " - net SHAP direction"),
    subtitle = sprintf("Top %d features ranked by mean |SHAP|; point size shows importance", top_n),
    x = "Mean signed SHAP value",
    y = NULL,
    color = "Net direction"
  ) +
  shap_plot_theme(base_size = 10.5) +
  theme(
    axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)),
    panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.30),
    legend.box = "horizontal"
  )
# Save the signed plot
save_plot_pair(signed_plot_path, p_signed, width = 10.5, height = plot_height)

# Beeswarm plot of per-cell SHAP values colored by feature value rank
beeswarm_plot_path <- NA_character_
if (top_n > 0L && nrow(feature_values) > 0L) {
  # Top features and any without saved feature values
  beeswarm_features <- plot_df$Feature
  missing_beeswarm_features <- setdiff(beeswarm_features, colnames(feature_values))
  # Plot only if all top features have saved values
  if (length(missing_beeswarm_features) == 0L) {
    label_lookup <- stats::setNames(as.character(plot_df$FeatureLabel), plot_df$Feature)
    # Per-cell SHAP and feature value rank (0-1) for each top feature
    beeswarm_df <- do.call(rbind, lapply(beeswarm_features, function(feature_name) {
      feature_value <- as.numeric(feature_values[, feature_name])
      relative_value <- rep(NA_real_, length(feature_value))
      finite <- is.finite(feature_value)
      if (any(finite)) {
        relative_value[finite] <- rank(feature_value[finite], ties.method = "average") / sum(finite)
      }
      data.frame(
        Feature = feature_name,
        FeatureLabel = unname(label_lookup[[feature_name]]),
        SHAP = as.numeric(shap_vals[, feature_name]),
        RelativeFeatureValue = relative_value,
        stringsAsFactors = FALSE
      )
    }))
    # Order the labels as in the bar plot
    beeswarm_df$FeatureLabel <- factor(beeswarm_df$FeatureLabel, levels = levels(plot_df$FeatureLabel))
    beeswarm_plot_path <- file.path(
      fig_dir, paste0("shap_beeswarm_", backend_dir, "_", gene_name, ".png")
    )
    # Points jittered vertically, blue for low and red for high feature values
    p_beeswarm <- ggplot(
      beeswarm_df,
      aes(x = SHAP, y = FeatureLabel, color = RelativeFeatureValue)
    ) +
      geom_vline(xintercept = 0, color = "#2F3437", linewidth = 0.35) +
      geom_point(
        position = position_jitter(width = 0, height = 0.17, seed = 123L),
        alpha = 0.72, size = 1.15
      ) +
      scale_color_gradient2(
        low = "#2166AC", mid = "#D9D9D9", high = "#B2182B",
        midpoint = 0.5, limits = c(0, 1),
        breaks = c(0, 1), labels = c("Low", "High"),
        name = "Feature value",
        guide = guide_colorbar(
          direction = "vertical", title.position = "top", title.hjust = 0.5,
          barheight = grid::unit(4.5, "cm"), barwidth = grid::unit(0.35, "cm")
        )
      ) +
      labs(
        title = paste0(gene_name, " - SHAP effects"),
        subtitle = sprintf("%s | top %d features ranked by mean |SHAP|", backend_dir, top_n),
        x = "Signed SHAP value", y = NULL
      ) +
      shap_plot_theme(base_size = 10.5) +
      theme(
        axis.text.y = element_text(size = ifelse(top_n > 25, 8.5, 9.5)),
        panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.30),
        legend.position = "right",
        legend.title = element_text(size = 9.5),
        legend.text = element_text(size = 8.5)
      )
    # Save the beeswarm plot
    save_plot_pair(beeswarm_plot_path, p_beeswarm, width = 10.5, height = plot_height)
  } else {
    cat("Skipping beeswarm; missing feature values for: ", paste(missing_beeswarm_features, collapse = ", "), "\n")
  }
}

# Dependence plots for up to 10 top features
dependence_n <- min(10L, top_n, nrow(imp_df))
dependence_plot_path <- NA_character_
if (dependence_n > 0L && nrow(feature_values) > 0L) {
  # Top features and any without saved feature values
  dependence_features <- imp_df$Feature[seq_len(dependence_n)]
  missing_features <- setdiff(dependence_features, colnames(feature_values))
  if (length(missing_features) == 0L) {
    # Feature values and SHAP values of these features with cell IDs
    X_dependence <- as.data.frame(as.matrix(feature_values[, dependence_features, drop = FALSE]))
    shap_dependence <- as.data.frame(shap_vals[, dependence_features, drop = FALSE])
    cell_ids <- raw$cell_ids %||% rownames(feature_values) %||% paste0("cell_", seq_len(nrow(feature_values)))
    X_dependence$CellID <- cell_ids
    shap_dependence$CellID <- cell_ids

    # Long tables of feature values and SHAP values
    value_long <- tidyr::pivot_longer(
      X_dependence,
      cols = -CellID,
      names_to = "Feature",
      values_to = "FeatureValue"
    )
    shap_long <- tidyr::pivot_longer(
      shap_dependence,
      cols = -CellID,
      names_to = "Feature",
      values_to = "SHAP"
    )
    # Join by cell and feature and add display labels
    dependence_df <- dplyr::left_join(shap_long, value_long, by = c("CellID", "Feature"))
    dependence_labels <- make_display_labels(dependence_features, width = 34L)
    names(dependence_labels) <- dependence_features
    dependence_df$FeatureLabel <- factor(
      dependence_labels[as.character(dependence_df$Feature)],
      levels = dependence_labels
    )

    # SHAP vs feature value, one panel per feature
    dependence_plot_path <- file.path(
      fig_dir,
      paste0("shap_dependence_top_features_", backend_dir, "_", gene_name, ".png")
    )
    p_dependence <- ggplot(dependence_df, aes(x = FeatureValue, y = SHAP, color = FeatureValue)) +
      geom_point(alpha = 0.78, size = 1.45) +
      facet_wrap(~ FeatureLabel, scales = "free_x", ncol = 2) +
      scale_color_viridis_c(option = "viridis", name = "Feature value") +
      labs(
        title = gene_name,
        subtitle = sprintf("%s SHAP dependence | top %d features", backend_dir, dependence_n),
        x = "Scaled feature value",
        y = "SHAP value"
      ) +
      theme_classic(base_size = 10.5, base_family = "sans") +
      theme(
        text = element_text(family = "sans", color = "#000000"),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        panel.border = element_rect(fill = NA, color = "#333333", linewidth = 0.5),
        axis.line = element_line(color = "#333333", linewidth = 0.4),
        axis.ticks = element_line(color = "#333333", linewidth = 0.35),
        strip.background = element_rect(fill = "#D9D9D9", color = "#666666", linewidth = 0.35),
        strip.text = element_text(size = 10, color = "#000000", family = "sans"),
        plot.title = element_text(color = "#000000", size = 17, hjust = 0, face = "plain"),
        plot.subtitle = element_text(color = "#4D4D4D", size = 12.5, hjust = 0, margin = margin(b = 8)),
        axis.text = element_text(color = "#000000", size = 8.5),
        axis.title = element_text(color = "#000000", size = 11),
        legend.position = "bottom",
        legend.key.width = grid::unit(1.1, "cm"),
        plot.margin = margin(10, 14, 10, 10)
      )
    # Save the dependence plots
    save_plot_pair(dependence_plot_path, p_dependence, width = 10.5, height = max(6.2, ceiling(dependence_n / 2) * 1.85))
  } else {
    cat("Skipping dependence plot; missing feature values for: ", paste(missing_features, collapse = ", "), "\n")
  }
}

# Total runtime in minutes
end_time <- Sys.time()
runtime <- difftime(end_time, start_time, units = "mins")

# Print the completion summary and output paths
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 090 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Runtime: %.2f minutes\n", as.numeric(runtime)))
cat("Outputs:\n")
cat(sprintf("  Feature importance: %s\n", imp_csv))
cat(sprintf("  Summary plot:       %s\n", plot_path))
cat(sprintf("  Signed plot:        %s\n", signed_plot_path))
if (!is.na(beeswarm_plot_path)) {
  cat(sprintf("  Beeswarm plot:      %s\n", beeswarm_plot_path))
}
if (!is.na(dependence_plot_path)) {
  cat(sprintf("  Dependence plot:    %s\n", dependence_plot_path))
}
