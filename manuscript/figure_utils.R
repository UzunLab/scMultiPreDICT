# Shared paths, population annotations, result loaders and figure style for the manuscript figures.
# Sourced by every figure script; not run on its own.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ragg)
})

# Project folders (RESULTS_ROOT, DATA_ROOT, RUNS_ROOT, SOURCE_ROOT, FIGURES_ROOT) from paths.R next to this file
# This file's folder: the innermost source() call that is reading it, otherwise the folder of the running script
sourced_files <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
utils_dir <- if (length(sourced_files)) dirname(normalizePath(tail(sourced_files, 1)[[1]])) else
  dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(utils_dir, "paths.R"))
# Folders this figure set writes to
FIG_ROOT <- FIGURES_ROOT
FIG_DIR <- file.path(FIG_ROOT, "figures")
TABLE_DIR <- file.path(FIG_ROOT, "tables")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# Models in display order with their family folder and label
MODEL_INFO <- tibble::tribble(
  ~Model,         ~Label,          ~Family,
  "OLS",          "OLS",           "Linear",
  "Ridge",        "Ridge",         "Linear",
  "Lasso",        "Lasso",         "Linear",
  "ElasticNet",   "Elastic net",   "Linear",
  "RandomForest", "Random forest", "Tree",
  "XGBoost",      "XGBoost",       "Tree",
  "MLP",          "MLP",           "Neural net",
  "ResNet",       "ResNet",        "Neural net"
) %>% mutate(Label = factor(Label, levels = Label))

# The 29 main-analysis populations (5 whole tissues, 24 cell types) of the 1,000-target runs: tissue, level and display label
INTERNAL_TISSUES <- c("Mouse embryo", "Mouse brain", "Human PBMC", "Human heart", "Human lung")
INTERNAL_CONTEXTS <- tibble::tribble(
  ~Dataset,                                   ~Tissue,         ~Level,       ~Label,
  "E7.5_rep2",                                "Mouse embryo",  "Tissue",     "Mouse embryo",
  "E7.5_rep2_ExE_ectoderm",                   "Mouse embryo",  "Cell type",  "ExE ectoderm",
  "E7.5_rep2_ExE_endoderm",                   "Mouse embryo",  "Cell type",  "ExE endoderm",
  "E7.5_rep2_Mesenchyme",                     "Mouse embryo",  "Cell type",  "Mesenchyme",
  "E7.5_rep2_Nascent_mesoderm",               "Mouse embryo",  "Cell type",  "Nascent mesoderm",
  "E7.5_rep2_Rostral_neurectoderm",           "Mouse embryo",  "Cell type",  "Rostral neurectoderm",
  "MOUSE_BRAIN_All",                          "Mouse brain",   "Tissue",     "Mouse brain",
  "MOUSE_BRAIN_Astrocytes",                   "Mouse brain",   "Cell type",  "Astrocytes",
  "MOUSE_BRAIN_Endothelial",                  "Mouse brain",   "Cell type",  "Endothelial cells",
  "MOUSE_BRAIN_Microglia",                    "Mouse brain",   "Cell type",  "Microglia",
  "MOUSE_BRAIN_Neurons",                      "Mouse brain",   "Cell type",  "Neurons",
  "MOUSE_BRAIN_Oligodendrocytes",             "Mouse brain",   "Cell type",  "Oligodendrocytes",
  "PBMC_10K_D1_All",                          "Human PBMC",    "Tissue",     "PBMC",
  "PBMC_10K_D1_Bcell",                        "Human PBMC",    "Cell type",  "B cells",
  "PBMC_10K_D1_Mono",                         "Human PBMC",    "Cell type",  "Monocytes",
  "PBMC_10K_D1_NK",                           "Human PBMC",    "Cell type",  "NK cells",
  "PBMC_10K_D1_Tcells",                       "Human PBMC",    "Cell type",  "T cells",
  "HUMAN_HEART_RV_All",                       "Human heart",   "Tissue",     "Heart",
  "HUMAN_HEART_RV_Endothelial",               "Human heart",   "Cell type",  "Endothelial cells",
  "HUMAN_HEART_RV_Fibroblasts",               "Human heart",   "Cell type",  "Fibroblasts",
  "HUMAN_HEART_RV_Macrophages",               "Human heart",   "Cell type",  "Macrophages",
  "HUMAN_HEART_RV_Pericytes",                 "Human heart",   "Cell type",  "Pericytes",
  "HUMAN_HEART_RV_Ventricular_cardiomyocytes", "Human heart",  "Cell type",  "Ventricular cardiomyocytes",
  "HUMAN_LUNG_All",                           "Human lung",    "Tissue",     "Lung",
  "HUMAN_LUNG_AT1",                           "Human lung",    "Cell type",  "AT1 cells",
  "HUMAN_LUNG_AT2",                           "Human lung",    "Cell type",  "AT2 cells",
  "HUMAN_LUNG_Endothelial",                   "Human lung",    "Cell type",  "Endothelial cells",
  "HUMAN_LUNG_Fibroblasts",                   "Human lung",    "Cell type",  "Fibroblasts",
  "HUMAN_LUNG_Macrophages",                   "Human lung",    "Cell type",  "Macrophages"
) %>% mutate(Tissue = factor(Tissue, levels = INTERNAL_TISSUES), Level = factor(Level, levels = c("Tissue", "Cell type")))
# Whole-tissue dataset of each context
INTERNAL_CONTEXTS$Parent <- INTERNAL_CONTEXTS$Dataset[INTERNAL_CONTEXTS$Level == "Tissue"][match(
  INTERNAL_CONTEXTS$Tissue, INTERNAL_CONTEXTS$Tissue[INTERNAL_CONTEXTS$Level == "Tissue"])]
# Whole-tissue datasets named by tissue
INTERNAL_TISSUE_DATASETS <- setNames(as.character(INTERNAL_CONTEXTS$Tissue[INTERNAL_CONTEXTS$Level == "Tissue"]),
                                     INTERNAL_CONTEXTS$Dataset[INTERNAL_CONTEXTS$Level == "Tissue"])
# Tissue colours for scatter plots coloured by tissue
INTERNAL_TISSUE_COLOURS <- c("Mouse embryo" = "#762a83", "Mouse brain" = "#e08214", "Human PBMC" = "#2166ac",
                             "Human heart" = "#b2182b", "Human lung" = "#525252")
# Cell-type labels of the split objects that are not a cell type
UNLABELLED <- c("Unassigned", "Unknown", "unknown", "NA")

# One colour per model, used in every figure (no red and green; validated for colour blindness in the comparison figure)
MODEL_COLOURS <- c("OLS" = "#5e5e5e", "Ridge" = "#56b4e9", "Lasso" = "#0072b2", "Elastic net" = "#3f1f7a",
                   "Random forest" = "#e69f00", "XGBoost" = "#8c510a", "MLP" = "#cc79a7", "ResNet" = "#f0e442")
# Levels of a grouping column ordered by the median of a value, highest first (box plots are drawn in this order)
levels_by_median <- function(group, value) {
  m <- tapply(value, as.character(group), median, na.rm = TRUE)
  names(sort(m, decreasing = TRUE))
}
# Position of each model within each facet: models ordered by their median in that facet, highest first; ref holds the
# rows that set the order (e.g. peaks only when peaks and bins are drawn side by side)
facet_model_positions <- function(ref, facet = "Tissue", value = "Spearman") {
  ref %>% group_by(.data[[facet]], Model_label) %>% summarise(Median = median(.data[[value]], na.rm = TRUE), .groups = "drop") %>%
    arrange(.data[[facet]], desc(Median)) %>% group_by(.data[[facet]]) %>% mutate(pos = row_number()) %>% ungroup() %>%
    mutate(Key = paste(.data[[facet]], Model_label, sep = "|"), Key = factor(Key, levels = Key))
}
# x axis of models ordered within each facet (facets need scales = "free_x"): model names at positions 1, 2, ...
facet_model_axis <- function(pos) {
  list(geom_blank(data = pos, aes(x = Key), inherit.aes = FALSE),
       scale_x_discrete(labels = function(k) sub("^[^|]*\\|", "", k), expand = expansion(add = 0.5)))
}
# Lighter tint of a colour (fraction of the way to white), used for bins next to peaks
tint <- function(colours, amount = 0.5) {
  m <- grDevices::col2rgb(colours) / 255
  setNames(grDevices::rgb(t(m + (1 - m) * amount)), names(colours))
}

# Arms with display labels and colours (colour-blind-safe set, validated all-pairs)
ARM_LABELS <- c(rna = "RNA-only", atac = "ATAC-only", combined = "Combined")
ARM_COLOURS <- c("RNA-only" = "#2a78d6", "ATAC-only" = "#1baf7a", "Combined" = "#eb6834")
# Feature arms in the current figures (RNA only blue, ATAC only orange, RNA + ATAC near-black; distinct in normal vision,
# under deuteranopia and protanopia and in greyscale; no red)
FEATURE_ARM_COLOURS <- c(`RNA only` = "#2166ac", `ATAC only` = "#e08214", `RNA + ATAC` = "#333333")
# Neutral inks for text, reference lines and secondary marks
INK <- "#0b0b0b"
INK_SECONDARY <- "#52514e"
INK_MUTED <- "#8f8e88"

# Result folder pattern below results/models/<FAMILY>/<dataset>/ for each arm, parameter set and approach
arm_subpath <- function(arm, k = 20, hvg = 1000, window_kb = 250, gene_set = "HVG", approach = "peak_approach") {
  switch(arm,
         combined = sprintf("pca_lsi/k%s/w%skb_hvg%s/*/%s/%s", k, window_kb, hvg, approach, gene_set),
         rna      = sprintf("pca/k%s/hvg%s/*/%s", k, hvg, gene_set),
         atac     = sprintf("lsi/k%s/w%skb/*/%s/%s", k, window_kb, approach, gene_set))
}
# Arm folder of each arm; model family folders
ARM_DIR <- c(combined = "scRNA_scATAC", rna = "scRNA_only", atac = "scATAC_only")
FAMILY_DIRS <- c("LINEAR_AND_TREE_BASED", "XGBOOST", "MLP", "RESNET")

# Most recent non-empty metrics file in the folders matching a pattern
latest_metrics_file <- function(pattern) {
  # Matching folders, target-specific runs excluded
  dirs <- Sys.glob(pattern)
  dirs <- dirs[!grepl("target-specific", dirs)]
  if (length(dirs) == 0) return(NA_character_)
  # Either metrics file name; non-empty ones only; newest returned
  files <- unlist(lapply(dirs, function(d) file.path(d, c("all_genes_combined_metrics.csv", "aggregated_metrics.csv"))))
  files <- files[file.exists(files) & file.size(files) > 0]
  if (length(files) == 0) return(NA_character_)
  files[which.max(file.mtime(files))]
}

# Metrics file plus the ATAC-only genes fitted separately, if present: single-peak genes
# (aggregated_metrics_single_peak.csv) and genes dropped by a failed model (aggregated_metrics_model_failure.csv)
read_metrics <- function(f) {
  # Gene read as text so the mouse gene "T" is not parsed as TRUE
  m <- read.csv(f, colClasses = c(Gene = "character"))
  for (extra in file.path(dirname(f), c("aggregated_metrics_single_peak.csv", "aggregated_metrics_model_failure.csv"))) {
    if (file.exists(extra) && file.size(extra) > 0) {
      m <- bind_rows(m, read.csv(extra, colClasses = c(Gene = "character")))
    }
  }
  m
}

# Test-set metrics for one arm, the given populations (default: main analysis) and all model families, one row per population/model/gene
load_test_metrics <- function(arm, k = 20, hvg = 1000, window_kb = 250, gene_set = "HVG",
                              datasets = INTERNAL_CONTEXTS$Dataset, root = RESULTS_ROOT, approach = "peak_approach") {
  rows <- list()
  for (ds in datasets) {
    for (fam in FAMILY_DIRS) {
      f <- latest_metrics_file(file.path(root, ARM_DIR[[arm]], "results/models", fam, ds,
                                         arm_subpath(arm, k, hvg, window_kb, gene_set, approach)))
      if (is.na(f)) next
      # Test-split rows only
      m <- read_metrics(f)
      m <- m[tolower(m$Split) == "test", , drop = FALSE]
      # The PyTorch MLP family folder holds a single model
      if (fam == "MLP") m$Model <- "MLP"
      rows[[length(rows) + 1]] <- data.frame(Dataset = ds, Arm = ARM_LABELS[[arm]], Model = m$Model,
                                             Gene = m$Gene, Spearman = m$Spearman, R2 = m$R2, RMSE = m$RMSE)
    }
  }
  if (length(rows) == 0) return(bind_rows(rows))
  # A model that predicts one value for every test cell (e.g. lasso with all coefficients shrunk to zero) has no defined
  # Spearman; it is scored 0 when the gene's observed test values vary (OLS or random forest has a score). Genes whose
  # observed test values are constant stay NA for every model. A model with no predictions (no RMSE, e.g. OLS not
  # estimable) stays NA.
  bind_rows(rows) %>%
    group_by(Dataset, Arm, Gene) %>%
    mutate(Constant_prediction = is.na(Spearman) & !is.na(RMSE) &
             any(Model %in% c("OLS", "RandomForest") & !is.na(Spearman)),
           Spearman = ifelse(Constant_prediction, 0, Spearman)) %>%
    ungroup()
}

# Arial figure theme sized for print (Liberation Sans is installed with Arial metrics)
FONT <- "Arial"
theme_pub <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(text = element_text(colour = INK),
          axis.text = element_text(colour = INK, size = rel(0.9)),
          axis.title = element_text(colour = INK),
          axis.line = element_line(colour = INK_SECONDARY, linewidth = 0.3),
          axis.ticks = element_line(colour = INK_SECONDARY, linewidth = 0.3),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = rel(1)),
          panel.grid.major.y = element_line(colour = "#ebeae6", linewidth = 0.25),
          legend.title = element_text(size = rel(0.95)),
          legend.text = element_text(size = rel(0.9)),
          legend.key.size = unit(3.2, "mm"),
          legend.background = element_blank(),
          plot.tag = element_text(face = "bold", size = rel(1.3)),
          plot.margin = margin(3, 4, 3, 3))
}

# ----------------------------------------------------------------------------
# Box plots in the lab template style: pastel boxes without outline, thin black median, dashed whiskers with
# end caps, no outlier points, full frame, horizontal y labels.
# ----------------------------------------------------------------------------
# Pastel box fills of the arms (Pastel1 blue, green and red of the template)
ARM_FILLS <- c("RNA-only" = "#b3cde3", "ATAC-only" = "#ccebc5", "Combined" = "#fbb4ae")

# Box statistics per group: quartiles, median, and whiskers at the most extreme values within 1.5 IQR
template_box_stats <- function(df, value, ...) {
  df %>% group_by(...) %>%
    summarise(lower = quantile({{ value }}, 0.25, na.rm = TRUE), middle = median({{ value }}, na.rm = TRUE),
              upper = quantile({{ value }}, 0.75, na.rm = TRUE),
              ymin = min({{ value }}[{{ value }} >= lower - 1.5 * (upper - lower)], na.rm = TRUE),
              ymax = max({{ value }}[{{ value }} <= upper + 1.5 * (upper - lower)], na.rm = TRUE),
              n = sum(!is.na({{ value }})), .groups = "drop")
}

# TRUE for fill colours dark enough to need a white median line (luminance below 0.4; missing colours count as light)
dark_fill <- function(colours) {
  lum <- colSums(grDevices::col2rgb(ifelse(is.na(colours), "white", colours)) * c(0.299, 0.587, 0.114)) / 255
  lum < 0.4
}

# Layers drawing template boxes from box statistics with a numeric x column and a fill column
template_box_layers <- function(stats, width = 0.6, fill_values = ARM_FILLS) {
  list(
    # Dashed whiskers from the box to the most extreme values within 1.5 IQR
    geom_segment(data = stats, aes(x = x, xend = x, y = upper, yend = ymax), linetype = "dashed", linewidth = 0.3,
                 colour = INK, inherit.aes = FALSE),
    geom_segment(data = stats, aes(x = x, xend = x, y = lower, yend = ymin), linetype = "dashed", linewidth = 0.3,
                 colour = INK, inherit.aes = FALSE),
    # Whisker end caps, half the box width
    geom_segment(data = stats, aes(x = x - width / 4, xend = x + width / 4, y = ymax, yend = ymax), linewidth = 0.3,
                 colour = INK, inherit.aes = FALSE),
    geom_segment(data = stats, aes(x = x - width / 4, xend = x + width / 4, y = ymin, yend = ymin), linewidth = 0.3,
                 colour = INK, inherit.aes = FALSE),
    # Pastel box without outline
    geom_rect(data = stats, aes(xmin = x - width / 2, xmax = x + width / 2, ymin = lower, ymax = upper, fill = fill),
              colour = NA, inherit.aes = FALSE),
    # Thin median, black on light fills and white on dark fills
    geom_segment(data = stats[!dark_fill(fill_values[stats$fill]), ],
                 aes(x = x - width / 2, xend = x + width / 2, y = middle, yend = middle),
                 linewidth = 0.35, colour = INK, inherit.aes = FALSE),
    geom_segment(data = stats[dark_fill(fill_values[stats$fill]), ],
                 aes(x = x - width / 2, xend = x + width / 2, y = middle, yend = middle),
                 linewidth = 0.35, colour = "white", inherit.aes = FALSE),
    # Legend in the order of the fill values
    scale_fill_manual(values = fill_values, breaks = names(fill_values), name = NULL)
  )
}

# Theme of the template: full black frame, horizontal y labels, no grid
theme_template <- function(base_size = 8) {
  theme_pub(base_size) +
    theme(panel.border = element_rect(colour = INK, fill = NA, linewidth = 0.4), axis.line = element_blank(),
          panel.grid.major.y = element_blank(), axis.ticks = element_line(colour = INK, linewidth = 0.3),
          axis.text.y = element_text(angle = 0, hjust = 1))
}

# Save the data behind a figure next to the figures
save_table <- function(df, name) {
  write.csv(df, file.path(TABLE_DIR, paste0(name, ".csv")), row.names = FALSE)
}

# ----------------------------------------------------------------------------
# Panels of the current design (one colour per model, boxes ordered by median)
# ----------------------------------------------------------------------------
# Box fills of each model, with bins in a lighter tint: names "<model>" for peaks/RNA and "<model> bins" for bins
MODEL_FILLS <- c(MODEL_COLOURS, setNames(tint(MODEL_COLOURS, 0.55), paste(names(MODEL_COLOURS), "bins")))
# Fill name of a model and approach (Peaks or NA: full colour; Bins: tint)
model_fill <- function(model, approach = NA) ifelse(!is.na(approach) & approach == "Bins", paste(model, "bins"), as.character(model))

# Per-gene boxes by model, one facet per tissue, models ordered by their median within each facet (by peaks when an
# Approach column holds Peaks and Bins; the two are then drawn side by side, bins in the lighter tint)
model_boxes <- function(d, title, y_label = "Test Spearman per gene", ylim = c(-0.5, 1), base = 7) {
  # Peaks and bins side by side when both are present
  two <- "Approach" %in% names(d) && n_distinct(d$Approach) > 1
  if (!"Approach" %in% names(d)) d$Approach <- NA_character_
  # Model order per facet; box statistics with fill name and x position (bins shifted right of peaks)
  pos <- facet_model_positions(if (two) dplyr::filter(d, Approach == "Peaks") else d)
  stats <- template_box_stats(d, Spearman, Tissue, Model_label, Approach) %>%
    inner_join(pos %>% dplyr::select(Tissue, Model_label, pos), by = c("Tissue", "Model_label")) %>%
    mutate(fill = model_fill(Model_label, Approach), x = pos + if (two) ifelse(Approach == "Bins", 0.2, -0.2) else 0)
  # Zero line, boxes, one facet per tissue, rotated model names
  ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) + facet_model_axis(pos) +
    template_box_layers(stats, width = if (two) 0.36 else 0.7, fill_values = MODEL_FILLS) +
    facet_wrap(~ Tissue, nrow = 1, drop = FALSE, scales = "free_x") + coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = y_label, title = title) +
    theme_template(base) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none",
                                 plot.title = element_text(face = "bold", size = base + 1))
}

# Save one panel as PNG (600 dpi unless given) and PDF in a folder
save_panel_to <- function(p, dir, name, w, h, dpi = 600) {
  # With SCMP_PLOT_RDS set, only the plot object and its size are saved to that folder (<name>.rds), no figure files
  rds_dir <- Sys.getenv("SCMP_PLOT_RDS")
  if (nzchar(rds_dir)) {
    dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(list(plot = p, w = w, h = h), file.path(rds_dir, paste0(name, ".rds")))
    return(invisible(NULL))
  }
  # Otherwise PNG (ragg) and PDF (cairo) written, size in mm
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(dir, paste0(name, ".", ext)), p, width = w, height = h, units = "mm", bg = "white",
           device = if (ext == "png") ragg::agg_png else cairo_pdf, dpi = dpi)
  }
}

# Current tissue name of a tissue label from older tables (e.g. "PBMC" or "Heart" -> "Human PBMC", "Human heart")
current_tissue <- function(x) {
  x <- as.character(x)
  short <- sub("^Human (.)", "\\U\\1", INTERNAL_TISSUES, perl = TRUE)
  factor(ifelse(x %in% INTERNAL_TISSUES, x, INTERNAL_TISSUES[match(x, short)]), levels = INTERNAL_TISSUES)
}

# Featured cell type of each tissue in the Figure 6 main panels (tissue order)
FEATURED_CELLTYPES <- c("E7.5_rep2_ExE_endoderm", "MOUSE_BRAIN_Neurons", "PBMC_10K_D1_Tcells", "HUMAN_HEART_RV_Endothelial",
                        "HUMAN_LUNG_Macrophages")

# Supplementary figure folder of main figure n: figures/supplementary/Figure_<n> below root
supp_dir <- function(n, root = FIG_ROOT) file.path(root, "figures", "supplementary", paste0("Figure_", n))

# Main-analysis RNA-only SHAP targets of the Figure 6 analyses: every target (shap_gene_sets_v3.csv,
# 04_feature_importance/04b_shap_gene_sets_all_targets.R), in populations whose targets all have a SHAP result (others
# are left out). have = the targets with a SHAP result (Context, Gene); returns Context and Gene of the targets to analyse
shap_internal_targets <- function(have) {
  # All targets; those with a result; populations where every target has one; left-out populations reported
  all_t <- unique(data.table::fread(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "shap_genes_v3", "shap_gene_sets_v3.csv"))[
    , .(Context, Gene)])
  done <- merge(all_t, unique(data.table::as.data.table(have)[, .(Context, Gene)]), by = c("Context", "Gene"))
  n <- merge(all_t[, .(Targets = .N), by = Context], done[, .(Done = .N), by = Context], by = "Context", all.x = TRUE)
  complete <- n[!is.na(Done) & Done == Targets, Context]
  message("All-target SHAP: ", length(complete), " of ", nrow(n), " populations complete; left out: ",
          paste(n[!Context %in% complete, sprintf("%s (%d of %d)", Context, ifelse(is.na(Done), 0L, Done), Targets)], collapse = ", "))
  all_t[Context %in% complete]
}
