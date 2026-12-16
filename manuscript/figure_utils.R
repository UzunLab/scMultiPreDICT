# Shared paths, dataset annotations, result loaders and figure style for the manuscript figures.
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

# Datasets: tissue, level (whole tissue or cell type), cell type, parent whole-tissue dataset,
# display label, and whether the dataset belongs to the internal benchmark
DATASET_INFO <- tibble::tribble(
  ~Dataset,                  ~Tissue,         ~Level,       ~CellType,                       ~Parent,              ~Label,              ~Internal,
  "E7.5_rep1",               "Mouse embryo",  "Tissue",     "Whole tissue",                  "E7.5_rep1",          "E7.5 rep1",         TRUE,
  "E7.5_rep2",               "Mouse embryo",  "Tissue",     "Whole tissue",                  "E7.5_rep2",          "E7.5 rep2",         TRUE,
  "E7.75_rep1",              "Mouse embryo",  "Tissue",     "Whole tissue",                  "E7.75_rep1",         "E7.75 rep1",        TRUE,
  "E8.0_rep1",               "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.0_rep1",          "E8.0 rep1",         TRUE,
  "E8.0_rep2",               "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.0_rep2",          "E8.0 rep2",         TRUE,
  "E8.5_rep1",               "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.5_rep1",          "E8.5 rep1",         TRUE,
  "E8.5_rep2",               "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.5_rep2",          "E8.5 rep2",         TRUE,
  "E8.75_rep1",              "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.75_rep1",         "E8.75 rep1",        TRUE,
  "E8.75_rep2",              "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.75_rep2",         "E8.75 rep2",        TRUE,
  "E8.5_CRISPR_T_WT",        "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.5_CRISPR_T_WT",   "E8.5 T WT",         TRUE,
  "E8.5_CRISPR_T_KO",        "Mouse embryo",  "Tissue",     "Whole tissue",                  "E8.5_CRISPR_T_KO",   "E8.5 T KO",         TRUE,
  "PBMC_10K_D1_All",         "PBMC",          "Tissue",     "Whole tissue",                  "PBMC_10K_D1_All",    "PBMC",              TRUE,
  "BMMC_s4d1_All",           "BMMC",          "Tissue",     "Whole tissue",                  "BMMC_s4d1_All",      "BMMC",              TRUE,
  "MOUSE_BRAIN_All",         "Mouse brain",   "Tissue",     "Whole tissue",                  "MOUSE_BRAIN_All",    "Mouse brain",       TRUE,
  "E7.5_rep1_ExE_endoderm",  "Mouse embryo",  "Cell type",  "ExE endoderm",                  "E7.5_rep1",          "E7.5 rep1 ExE endo",  TRUE,
  "E7.5_rep2_ExE_endoderm",  "Mouse embryo",  "Cell type",  "ExE endoderm",                  "E7.5_rep2",          "E7.5 rep2 ExE endo",  TRUE,
  "E8.0_rep1_ExE_endoderm",  "Mouse embryo",  "Cell type",  "ExE endoderm",                  "E8.0_rep1",          "E8.0 rep1 ExE endo",  TRUE,
  "E8.0_rep2_ExE_endoderm",  "Mouse embryo",  "Cell type",  "ExE endoderm",                  "E8.0_rep2",          "E8.0 rep2 ExE endo",  TRUE,
  "E8.5_rep1_ExE_endoderm",  "Mouse embryo",  "Cell type",  "ExE endoderm",                  "E8.5_rep1",          "E8.5 rep1 ExE endo",  TRUE,
  "E8.5_rep2_ExE_endoderm",  "Mouse embryo",  "Cell type",  "ExE endoderm",                  "E8.5_rep2",          "E8.5 rep2 ExE endo",  TRUE,
  "E8.5_rep1_FMH",           "Mouse embryo",  "Cell type",  "Forebrain/midbrain/hindbrain",  "E8.5_rep1",          "E8.5 rep1 FMH",     TRUE,
  "E8.5_rep2_FMH",           "Mouse embryo",  "Cell type",  "Forebrain/midbrain/hindbrain",  "E8.5_rep2",          "E8.5 rep2 FMH",     TRUE,
  "E8.75_rep1_FMH",          "Mouse embryo",  "Cell type",  "Forebrain/midbrain/hindbrain",  "E8.75_rep1",         "E8.75 rep1 FMH",    TRUE,
  "E8.75_rep2_FMH",          "Mouse embryo",  "Cell type",  "Forebrain/midbrain/hindbrain",  "E8.75_rep2",         "E8.75 rep2 FMH",    TRUE,
  "E8.5_CRISPR_T_WT_FMH",    "Mouse embryo",  "Cell type",  "Forebrain/midbrain/hindbrain",  "E8.5_CRISPR_T_WT",   "E8.5 T WT FMH",     TRUE,
  "E8.5_CRISPR_T_KO_FMH",    "Mouse embryo",  "Cell type",  "Forebrain/midbrain/hindbrain",  "E8.5_CRISPR_T_KO",   "E8.5 T KO FMH",     TRUE,
  "PBMC_10K_D1_Bcell",       "PBMC",          "Cell type",  "B cells",                       "PBMC_10K_D1_All",    "PBMC B cells",      TRUE,
  "PBMC_10K_D1_Mono",        "PBMC",          "Cell type",  "Monocytes",                     "PBMC_10K_D1_All",    "PBMC monocytes",    TRUE,
  "PBMC_10K_D1_Tcells",      "PBMC",          "Cell type",  "T cells",                       "PBMC_10K_D1_All",    "PBMC T cells",      TRUE,
  "BMMC_s4d1_NK",            "BMMC",          "Cell type",  "NK cells",                      "BMMC_s4d1_All",      "BMMC NK cells",     TRUE,
  "BMMC_s4d1_CD8pos_T",      "BMMC",          "Cell type",  "CD8+ T cells",                  "BMMC_s4d1_All",      "BMMC CD8+ T cells", TRUE,
  "BMMC_s4d1_CD14pos_Mono",  "BMMC",          "Cell type",  "CD14+ monocytes",               "BMMC_s4d1_All",      "BMMC CD14+ mono",   TRUE,
  "MOUSE_BRAIN_Neurons",     "Mouse brain",   "Cell type",  "Neurons",                       "MOUSE_BRAIN_All",    "Brain neurons",     TRUE,
  # Not in the internal benchmark: second PBMC donor, pooled-donor BMMC, endothelial
  "PBMC_10K_D2_Bcell",       "PBMC",          "Cell type",  "B cells",                       NA,                   "PBMC D2 B cells",   FALSE,
  "PBMC_10K_D2_Mono",        "PBMC",          "Cell type",  "Monocytes",                     NA,                   "PBMC D2 monocytes", FALSE,
  "PBMC_10K_D2_Tcells",      "PBMC",          "Cell type",  "T cells",                       NA,                   "PBMC D2 T cells",   FALSE,
  "BMMC_CD14pos_Mono",       "BMMC",          "Cell type",  "CD14+ monocytes",               NA,                   "BMMC pooled CD14+ mono", FALSE,
  "BMMC_CD8pos_T",           "BMMC",          "Cell type",  "CD8+ T cells",                  NA,                   "BMMC pooled CD8+ T", FALSE,
  "BMMC_Erythroblast",       "BMMC",          "Cell type",  "Erythroblasts",                 NA,                   "BMMC pooled erythroblasts", FALSE,
  "Endo_Nor",                "Endothelial",   "Cell type",  "Endothelial",                   NA,                   "Endothelial normoxia", FALSE,
  "Endo_Hypo",               "Endothelial",   "Cell type",  "Endothelial",                   NA,                   "Endothelial hypoxia",  FALSE
) %>%
  mutate(Tissue = factor(Tissue, levels = c("Mouse embryo", "PBMC", "BMMC", "Mouse brain", "Endothelial")),
         Level = factor(Level, levels = c("Tissue", "Cell type")),
         Label = factor(Label, levels = Label))

# Internal-benchmark datasets used by the main figures
INTERNAL_DATASETS <- DATASET_INFO$Dataset[DATASET_INFO$Internal]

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

# Internal benchmark contexts of the 1,000-target design (BMMC removed): tissue, level and display label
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
# Alternative: one colour family per model type (linear blues, tree oranges, neural purples)
MODEL_FAMILY_COLOURS <- c("OLS" = "#9ecae1", "Ridge" = "#6baed6", "Lasso" = "#3182bd", "Elastic net" = "#08519c",
                          "Random forest" = "#fd8d3c", "XGBoost" = "#a63603", "MLP" = "#9e9ac8", "ResNet" = "#54278f")
# Published tools of the external benchmark (Figure 7): RNA tools in greens, ATAC tools in teals (hues not used by
# MODEL_COLOURS; no red, so no red-green pairs)
TOOL_COLOURS <- c(GENIE3 = "#1b7837", GRNBoost2 = "#5aae61", scGeneRAI = "#a6dba0",
                  SCARlink = "#01665e", ArchR = "#35978f", MetaFR = "#80cdc1")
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
# Combined minus RNA-only classes: better in the combined colour, worse in the RNA-only colour
CHANGE_COLOURS <- c(Better = "#eb6834", Same = "#c9c8c3", Worse = "#2a78d6")
# Neutral inks for text, reference lines and secondary marks
INK <- "#0b0b0b"
INK_SECONDARY <- "#52514e"
INK_MUTED <- "#8f8e88"

# ATAC feature approaches and their result-folder label
APPROACH_DIRS <- c(Peaks = "peak_approach", Bins = "bins_500bp_genomewide")

# Result folder pattern below results/models/<FAMILY>/<dataset>/ for each arm, parameter set and approach
arm_subpath <- function(arm, k = 20, hvg = 1000, window_kb = 250, gene_set = "HVG", approach = "peak_approach") {
  switch(arm,
         combined = sprintf("pca_lsi/k%s/w%skb_hvg%s/*/%s/%s", k, window_kb, hvg, approach, gene_set),
         rna      = sprintf("pca/k%s/hvg%s/*/%s", k, hvg, gene_set),
         atac     = sprintf("lsi/k%s/w%skb/*/%s/%s", k, window_kb, approach, gene_set))
}
ARM_DIR <- c(combined = "scRNA_scATAC", rna = "scRNA_only", atac = "scATAC_only")
FAMILY_DIRS <- c("LINEAR_AND_TREE_BASED", "XGBOOST", "MLP", "RESNET")

# Most recent non-empty metrics file in the folders matching a pattern
latest_metrics_file <- function(pattern) {
  dirs <- Sys.glob(pattern)
  dirs <- dirs[!grepl("target-specific", dirs)]
  if (length(dirs) == 0) return(NA_character_)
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

# Test-set metrics for one arm, all datasets and model families, one row per dataset/model/gene
load_test_metrics <- function(arm, k = 20, hvg = 1000, window_kb = 250, gene_set = "HVG",
                              datasets = DATASET_INFO$Dataset, root = RESULTS_ROOT, approach = "peak_approach") {
  rows <- list()
  for (ds in datasets) {
    for (fam in FAMILY_DIRS) {
      f <- latest_metrics_file(file.path(root, ARM_DIR[[arm]], "results/models", fam, ds,
                                         arm_subpath(arm, k, hvg, window_kb, gene_set, approach)))
      if (is.na(f)) next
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

# Test metrics for all three arms in one table
load_all_arms <- function(...) {
  bind_rows(lapply(names(ARM_LABELS), function(a) load_test_metrics(a, ...))) %>%
    mutate(Arm = factor(Arm, levels = ARM_LABELS))
}

# Default-parameter peak results of all datasets and arms, cached for the session's figure scripts
CACHE_FILE <- file.path(TABLE_DIR, "cache_default_test_metrics.rds")
load_default_metrics <- function(refresh = FALSE) {
  if (!refresh && file.exists(CACHE_FILE) && difftime(Sys.time(), file.mtime(CACHE_FILE), units = "hours") < 6) {
    return(readRDS(CACHE_FILE))
  }
  m <- load_all_arms() %>% left_join(DATASET_INFO, by = "Dataset")
  # Datasets with random forest results in all three arms (drops runs still in progress)
  complete <- m %>% filter(Model == "RandomForest") %>% distinct(Dataset, Arm) %>% count(Dataset) %>%
    filter(n == length(ARM_LABELS)) %>% pull(Dataset)
  m <- m %>% filter(Dataset %in% complete)
  saveRDS(m, CACHE_FILE)
  m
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

# Save a figure at print size (millimetres) as 600 dpi PNG and font-embedded PDF
save_figure <- function(plot, name, width_mm, height_mm) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = width_mm, height = height_mm, units = "mm",
         dpi = 600, device = ragg::agg_png, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf, bg = "white")
  message("Saved ", file.path(FIG_DIR, name), " (.png, .pdf)")
}

# Save single panels as their own PDF and PNG in figures/panels/ for editing in Illustrator;
# panels is a named list of list(plot, width_mm, height_mm), saved as <name>_<panel letter>
save_panels <- function(panels, name) {
  panel_dir <- file.path(FIG_DIR, "panels")
  dir.create(panel_dir, showWarnings = FALSE)
  for (letter in names(panels)) {
    p <- panels[[letter]]
    file_base <- file.path(panel_dir, paste0(name, "_", letter))
    ggsave(paste0(file_base, ".pdf"), p[[1]], width = p[[2]], height = p[[3]], units = "mm", device = cairo_pdf, bg = "white")
    ggsave(paste0(file_base, ".png"), p[[1]], width = p[[2]], height = p[[3]], units = "mm", dpi = 600,
           device = ragg::agg_png, bg = "white")
  }
  message("Saved panels ", paste(names(panels), collapse = ", "), " of ", name, " in ", panel_dir)
}

# ----------------------------------------------------------------------------
# Box plots in the lab template style: pastel boxes without outline, thin black median, dashed whiskers with
# end caps, no outlier points, full frame, horizontal y labels, n under each group, p-value brackets.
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

# Bracket between two x positions at height y with a p-value above it
template_p_bracket <- function(brackets, tick = 0.03, text_size = 1.9) {
  list(
    geom_segment(data = brackets, aes(x = x1, xend = x2, y = y, yend = y), linewidth = 0.3, colour = INK, inherit.aes = FALSE),
    geom_segment(data = brackets, aes(x = x1, xend = x1, y = y, yend = y - tick), linewidth = 0.3, colour = INK, inherit.aes = FALSE),
    geom_segment(data = brackets, aes(x = x2, xend = x2, y = y, yend = y - tick), linewidth = 0.3, colour = INK, inherit.aes = FALSE),
    geom_text(data = brackets, aes(x = (x1 + x2) / 2, y = y + tick, label = label), size = text_size, family = FONT,
              colour = INK, vjust = 0, inherit.aes = FALSE)
  )
}

# p-value text as in the template, e.g. "p=2.1e-45"
format_p <- function(p) paste0("p=", format(p, digits = 2, scientific = TRUE))

# Theme of the template: full black frame, horizontal y labels, no grid
theme_template <- function(base_size = 8) {
  theme_pub(base_size) +
    theme(panel.border = element_rect(colour = INK, fill = NA, linewidth = 0.4), axis.line = element_blank(),
          panel.grid.major.y = element_blank(), axis.ticks = element_line(colour = INK, linewidth = 0.3),
          axis.text.y = element_text(angle = 0, hjust = 1))
}

# Save the data behind a figure next to the figures
# Folder of a main-figure file: figures/main/Figure_<n>/ for a name starting fig<n> (e.g. fig2a_... -> Figure_2), else
# the folder given
main_figure_dir <- function(name, default_dir) {
  n <- regmatches(name, regexpr("^fig[0-9]+", name))
  if (length(n) == 0) return(default_dir)
  d <- file.path(FIG_ROOT, "figures", "main", paste0("Figure_", sub("^fig", "", n)))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

save_table <- function(df, name) {
  write.csv(df, file.path(TABLE_DIR, paste0(name, ".csv")), row.names = FALSE)
}

# Change classes for combined minus RNA-only Spearman
classify_delta <- function(delta, margin = 0.05) {
  factor(ifelse(delta > margin, "Better", ifelse(delta < -margin, "Worse", "Same")),
         levels = c("Better", "Same", "Worse"))
}

# Script directory of the running figure script, used to source this file
script_directory <- function() {
  dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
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
  two <- "Approach" %in% names(d) && n_distinct(d$Approach) > 1
  if (!"Approach" %in% names(d)) d$Approach <- NA_character_
  pos <- facet_model_positions(if (two) dplyr::filter(d, Approach == "Peaks") else d)
  stats <- template_box_stats(d, Spearman, Tissue, Model_label, Approach) %>%
    inner_join(pos %>% dplyr::select(Tissue, Model_label, pos), by = c("Tissue", "Model_label")) %>%
    mutate(fill = model_fill(Model_label, Approach), x = pos + if (two) ifelse(Approach == "Bins", 0.2, -0.2) else 0)
  ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) + facet_model_axis(pos) +
    template_box_layers(stats, width = if (two) 0.36 else 0.7, fill_values = MODEL_FILLS) +
    facet_wrap(~ Tissue, nrow = 1, drop = FALSE, scales = "free_x") + coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = y_label, title = title) +
    theme_template(base) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none",
                                 plot.title = element_text(face = "bold", size = base + 1))
}

# Per-gene boxes of each cell type for the given models (side by side), cell types ordered by the first model's median
# within each tissue; d holds cell-type rows with Tissue, Label, Model_label and Spearman
celltype_strip <- function(d, models, title, ylim = c(-0.5, 1), base = 7) {
  d <- d %>% dplyr::filter(Model_label %in% models) %>% mutate(Model_label = factor(as.character(Model_label), levels = models))
  first <- d %>% dplyr::filter(Model_label == models[1])
  ct_order <- bind_rows(lapply(split(first, first$Tissue, drop = TRUE), function(x) {
    tibble::tibble(Tissue = x$Tissue[1], Label = levels_by_median(x$Label, x$Spearman))
  })) %>% mutate(Tissue = factor(Tissue, levels = INTERNAL_TISSUES)) %>% arrange(Tissue) %>% mutate(pos = row_number())
  n <- length(models)
  offsets <- setNames(if (n == 1) 0 else seq(-0.2, 0.2, length.out = n), models)
  stats <- template_box_stats(d, Spearman, Tissue, Label, Model_label) %>% inner_join(ct_order, by = c("Tissue", "Label")) %>%
    mutate(fill = as.character(Model_label), x = pos + offsets[fill])
  ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
    template_box_layers(stats, width = if (n == 1) 0.65 else 0.72 / n, fill_values = MODEL_COLOURS[models]) +
    scale_x_continuous(breaks = ct_order$pos, labels = ct_order$Label, expand = expansion(add = 0.5)) +
    facet_grid(~ Tissue, scales = "free_x", space = "free_x") + coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = "Test Spearman per gene", title = title) +
    theme_template(base) + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                                 legend.position = if (n > 1) "top" else "none",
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

# Internal RNA-only SHAP targets of the Figure 6 analyses, set by SHAP_TARGETS:
#   all        every target, in populations whose targets all have a SHAP result (others are left out) (default)
#   random500  the 500 random targets per population of the second SHAP round (retired)
# Outputs of an "all" run go below FIG_ROOT; a "random500" run goes below MANUSCRIPT_FIGURES/random500, same layout
SHAP_TARGETS <- Sys.getenv("SHAP_TARGETS", unset = "all")
if (!SHAP_TARGETS %in% c("random500", "all")) stop("SHAP_TARGETS must be random500 or all")
SHAP_OUT_ROOT <- if (SHAP_TARGETS == "all") FIG_ROOT else file.path(FIG_ROOT, "random500")
# Context and Gene of the internal targets to analyse; have = the internal targets with a SHAP result (Context, Gene)
shap_internal_targets <- function(have) {
  if (SHAP_TARGETS == "random500") {
    return(data.table::fread(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "shap_genes_v2", "shap_gene_sets_v2.csv"))[
      Set == "rna_random500", .(Context, Gene)])
  }
  all_t <- unique(data.table::fread(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "shap_genes_v3", "shap_gene_sets_v3.csv"))[
    , .(Context, Gene)])
  done <- merge(all_t, unique(data.table::as.data.table(have)[, .(Context, Gene)]), by = c("Context", "Gene"))
  n <- merge(all_t[, .(Targets = .N), by = Context], done[, .(Done = .N), by = Context], by = "Context", all.x = TRUE)
  complete <- n[!is.na(Done) & Done == Targets, Context]
  message("All-target SHAP: ", length(complete), " of ", nrow(n), " populations complete; left out: ",
          paste(n[!Context %in% complete, sprintf("%s (%d of %d)", Context, ifelse(is.na(Done), 0L, Done), Targets)], collapse = ", "))
  all_t[Context %in% complete]
}
