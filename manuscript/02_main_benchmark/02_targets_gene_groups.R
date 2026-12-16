# Predicted vs not predicted genes of the target redesign (cell types): each gene's score is the median over the
# regularised models (all but OLS) of its mean validation and test Spearman in the combined arm, grouped as
# predicted (>= 0.4), partly predicted (0.1-0.4) or not predicted (< 0.1), then compared on gene properties:
#   targets1000_D_gene_groups_per_context   share of each group per cell type
#   targets1000_E_gene_group_properties     HVG rank, detection, target spread in test cells, peaks, ATAC-only score by group
# Outputs: figures/targets1000_preliminary/, tables/targets1000_preliminary/
# Usage: Rscript 02_main_benchmark/02_targets_gene_groups.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
FIG_DIR <- file.path(FIG_ROOT, "figures", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# Cell types of the redesign with tissue and display label (contexts complete per arm come from script 02_main_benchmark/01_targets_preliminary.R)
CELL_TYPES <- INTERNAL_CONTEXTS %>% dplyr::filter(Level == "Cell type") %>% dplyr::select(Dataset, Tissue, Label) %>%
  mutate(Label = factor(Label, levels = unique(Label)))

GROUP_LEVELS <- c("Predicted", "Partly predicted", "Not predicted")
GROUP_FILLS <- c("Predicted" = "#2a78d6", "Partly predicted" = "#9ec5ea", "Not predicted" = "#d9d8d3")
# Regularised models used for the gene score
SCORE_MODELS <- c("Ridge", "Lasso", "ElasticNet", "RandomForest", "XGBoost", "MLP", "ResNet")

# Validation and test Spearman of every model for one arm and context, one row per model and gene
load_val_test <- function(arm, ds) {
  m <- bind_rows(lapply(FAMILY_DIRS, function(fam) {
    f <- latest_metrics_file(file.path(T1000_ROOT, ARM_DIR[[arm]], "results/models", fam, ds, arm_subpath(arm)))
    if (is.na(f)) return(NULL)
    m <- read_metrics(f)
    m <- m[tolower(m$Split) %in% c("val", "validation", "test"), , drop = FALSE]
    if (fam == "MLP") m$Model <- "MLP"
    data.frame(Model = m$Model, Gene = m$Gene, Split = ifelse(tolower(m$Split) == "test", "Test", "Val"), Spearman = m$Spearman,
               N_Peaks = if ("N_Peaks" %in% names(m)) m$N_Peaks else NA_real_)
  }))
  if (nrow(m) == 0) return(NULL)
  m %>%
    # A constant prediction scores 0 when the gene's observed values vary (as in load_test_metrics)
    group_by(Gene, Split) %>%
    mutate(Spearman = ifelse(is.na(Spearman) & any(Model %in% c("OLS", "RandomForest") & !is.na(Spearman)), 0, Spearman)) %>%
    ungroup()
}
# Gene score: median over the score models of the mean validation and test Spearman
gene_scores <- function(arm, ds) {
  m <- load_val_test(arm, ds)
  if (is.null(m) || nrow(m) == 0) return(NULL)
  m %>% filter(Model %in% SCORE_MODELS) %>% group_by(Gene, Model) %>%
    summarise(Score = mean(Spearman, na.rm = TRUE), N_Peaks = suppressWarnings(max(N_Peaks, na.rm = TRUE)), .groups = "drop") %>%
    group_by(Gene) %>% summarise(Score = median(Score, na.rm = TRUE), N_Peaks = suppressWarnings(max(N_Peaks[is.finite(N_Peaks)])),
                                 n_models = n(), .groups = "drop") %>% mutate(N_Peaks = ifelse(is.finite(N_Peaks), N_Peaks, NA))
}
# Spread (SD) and mean of the smoothed target over the test cells, from the combined arm's random forest predictions
target_spread <- function(ds, genes) {
  dir <- Sys.glob(file.path(T1000_ROOT, ARM_DIR[["combined"]], "results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath("combined")))[1]
  bind_rows(lapply(genes, function(g) {
    f <- file.path(dir, g, "predictions_test.csv")
    if (!file.exists(f)) return(NULL)
    y <- as.numeric(read.csv(f)[[2]])
    data.frame(Gene = g, Test_target_SD = sd(y, na.rm = TRUE), Test_target_mean = mean(y, na.rm = TRUE))
  }))
}

rows <- list()
for (i in seq_len(nrow(CELL_TYPES))) {
  ds <- CELL_TYPES$Dataset[i]
  comb <- gene_scores("combined", ds)
  if (is.null(comb) || nrow(comb) < 990) { message("Skipped ", ds, ": combined arm not complete"); next }
  atac <- gene_scores("atac", ds)
  # Selection statistics of the targets from step 02b (HVG rank and detection in training cells)
  sel <- read.csv(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/target_genes", ds, "target_genes_hvg_1000_summary.csv"),
                  colClasses = c(gene = "character")) %>%
    filter(selected_for_prediction) %>% select(Gene = gene, Target_rank = selection_rank_if_passed, Detection_pct = detection_pct,
                                               Peaks_25kb = n_variable_peaks)
  d <- comb %>% left_join(sel, by = "Gene") %>%
    left_join(if (!is.null(atac)) atac %>% select(Gene, ATAC_score = Score) else tibble(Gene = character(), ATAC_score = numeric()), by = "Gene") %>%
    left_join(target_spread(ds, comb$Gene), by = "Gene") %>%
    mutate(Dataset = ds, Group = factor(case_when(Score >= 0.4 ~ "Predicted", Score >= 0.1 ~ "Partly predicted", TRUE ~ "Not predicted"),
                                        levels = GROUP_LEVELS))
  rows[[length(rows) + 1]] <- d
  message(ds, ": ", paste(names(table(d$Group)), table(d$Group), collapse = ", "))
}
genes <- bind_rows(rows) %>% left_join(CELL_TYPES, by = "Dataset")
save_table(genes, "targets1000_D_gene_scores_and_properties")

# ---------------------------------------------------------------------------------------------------------------
# D. Share of predicted, partly predicted and not predicted genes per cell type
# ---------------------------------------------------------------------------------------------------------------
shares <- genes %>% count(Dataset, Label, Tissue, Group) %>% group_by(Dataset) %>% mutate(Percent = 100 * n / sum(n)) %>% ungroup()
save_table(shares, "targets1000_D_gene_groups_per_context")
p_d <- ggplot(shares, aes(Percent, Label, fill = Group)) +
  geom_col(width = 0.7) +
  # Percent of predicted genes at the start of each bar
  geom_text(data = filter(shares, Group == "Predicted", Percent >= 4), aes(x = 1, label = sprintf("%.0f%%", Percent)),
            hjust = 0, size = 2.1, family = FONT, colour = "white") +
  scale_fill_manual(values = GROUP_FILLS, name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_y_discrete(limits = rev) +
  facet_grid(Tissue ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Target genes (%), combined arm", y = NULL) +
  theme_pub(8) + theme(strip.text.y = element_text(angle = 0, hjust = 0), panel.grid.major.y = element_blank(), legend.position = "top")
save_figure(p_d, "targets1000_D_gene_groups_per_context", 130, 120)

# ---------------------------------------------------------------------------------------------------------------
# E. Gene properties by group, all cell types pooled
# ---------------------------------------------------------------------------------------------------------------
PROPERTIES <- c(Target_rank = "Target rank (1 = most variable)", Detection_pct = "Detection in training cells (%)",
                Test_target_SD = "SD of target in test cells", Test_target_mean = "Mean of target in test cells",
                N_Peaks = "Peaks in the 250 kb feature window", ATAC_score = "ATAC-only score")
long <- genes %>% select(Dataset, Gene, Group, all_of(names(PROPERTIES))) %>%
  pivot_longer(all_of(names(PROPERTIES)), names_to = "Property", values_to = "Value") %>% filter(is.finite(Value)) %>%
  mutate(Property = factor(PROPERTIES[Property], levels = PROPERTIES))
stats <- template_box_stats(long, Value, Property, Group) %>% mutate(x = as.integer(Group), fill = Group)
save_table(stats, "targets1000_E_gene_group_properties")
p_e <- ggplot() +
  template_box_layers(stats, width = 0.6, fill_values = GROUP_FILLS) +
  geom_text(data = stats, aes(x = x, y = -Inf, label = paste0("n=", n)), vjust = -0.5, size = 1.8, family = FONT, colour = INK_SECONDARY) +
  scale_x_continuous(breaks = seq_along(GROUP_LEVELS), labels = c("Predicted", "Partly", "Not")) +
  facet_wrap(~ Property, scales = "free_y", nrow = 2) +
  labs(x = NULL, y = NULL) +
  theme_template(8) + theme(legend.position = "none")
save_figure(p_e, "targets1000_E_gene_group_properties", 170, 100)

# ---------------------------------------------------------------------------------------------------------------
# F. Share of predicted genes by detection in training cells, one line per cell type
# ---------------------------------------------------------------------------------------------------------------
DETECTION_BREAKS <- c(0, 20, 40, 60, 80, 100)
DETECTION_LABELS <- c("10-20", "20-40", "40-60", "60-80", "80-100")
TISSUE_COLOURS <- INTERNAL_TISSUE_COLOURS
by_detection <- genes %>% filter(!is.na(Detection_pct)) %>%
  mutate(Detection_bin = cut(Detection_pct, DETECTION_BREAKS, labels = DETECTION_LABELS, include.lowest = TRUE)) %>%
  group_by(Dataset, Label, Tissue, Detection_bin) %>%
  summarise(n_genes = n(), Percent_predicted = 100 * mean(Group == "Predicted"), Median_score = median(Score, na.rm = TRUE),
            .groups = "drop") %>%
  # Bins with fewer than 20 genes left out as too noisy
  filter(n_genes >= 20)
save_table(by_detection, "targets1000_F_predicted_by_detection")
p_f <- ggplot(by_detection, aes(Detection_bin, Percent_predicted, group = Dataset, colour = Tissue)) +
  geom_line(linewidth = 0.4, alpha = 0.8) +
  geom_point(size = 1) +
  scale_colour_manual(values = TISSUE_COLOURS, name = NULL) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = "Detection in training cells (%)", y = "Predicted genes (%)") +
  theme_template(8) + theme(legend.position = "top")
save_figure(p_f, "targets1000_F_predicted_by_detection", 90, 80)
