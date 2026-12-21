# Gene scores and gene groups of the cell types (main analysis). Each gene's score is the median over the regularised
# models (all but OLS) of its mean validation and test Spearman in the RNA + ATAC arm; genes are grouped as predicted
# (>= 0.4), partly predicted (0.1-0.4) or not predicted (< 0.1) and compared on gene properties:
#   targets1000_D_gene_scores_and_properties  per gene: score, group, HVG rank, detection, target spread, peaks, ATAC-only
#                                             score (read by 02_main_benchmark/03_targets_gene_checks.R)
#   targets1000_D_gene_groups_per_context     share of each group per cell type
#   targets1000_E_gene_group_properties       box statistics of each property by group
#   targets1000_F_predicted_by_detection      share of predicted genes by detection in training cells, per cell type
# Inputs: validation and test metrics and test predictions of the main runs; target gene summaries of the data split step
# Outputs: tables/targets1000_preliminary/<table>.csv
# Usage: Rscript 02_main_benchmark/02_targets_gene_groups.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Results of the main runs and the folder this script writes to
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# Cell types with tissue and display label
CELL_TYPES <- INTERNAL_CONTEXTS %>% dplyr::filter(Level == "Cell type") %>% dplyr::select(Dataset, Tissue, Label) %>%
  mutate(Label = factor(Label, levels = unique(Label)))

# Gene groups by score, in display order
GROUP_LEVELS <- c("Predicted", "Partly predicted", "Not predicted")
# Regularised models used for the gene score
SCORE_MODELS <- c("Ridge", "Lasso", "ElasticNet", "RandomForest", "XGBoost", "MLP", "ResNet")

# Validation and test Spearman of every model for one arm and population, one row per model and gene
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
# Spread (SD) and mean of the smoothed target over the test cells, from the RNA + ATAC arm's random forest predictions
target_spread <- function(ds, genes) {
  dir <- Sys.glob(file.path(T1000_ROOT, ARM_DIR[["combined"]], "results/models/LINEAR_AND_TREE_BASED", ds, arm_subpath("combined")))[1]
  bind_rows(lapply(genes, function(g) {
    f <- file.path(dir, g, "predictions_test.csv")
    if (!file.exists(f)) return(NULL)
    y <- as.numeric(read.csv(f)[[2]])
    data.frame(Gene = g, Test_target_SD = sd(y, na.rm = TRUE), Test_target_mean = mean(y, na.rm = TRUE))
  }))
}

# Per cell type: RNA + ATAC gene scores (skipped if fewer than 990 genes are scored), ATAC-only scores, selection
# statistics and target spread, and the gene group
rows <- list()
for (i in seq_len(nrow(CELL_TYPES))) {
  ds <- CELL_TYPES$Dataset[i]
  comb <- gene_scores("combined", ds)
  if (is.null(comb) || nrow(comb) < 990) { message("Skipped ", ds, ": combined arm not complete"); next }
  atac <- gene_scores("atac", ds)
  # Selection statistics of the targets from the target gene selection (HVG rank and detection in training cells)
  sel <- read.csv(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/target_genes", ds, "target_genes_hvg_1000_summary.csv"),
                  colClasses = c(gene = "character")) %>%
    filter(selected_for_prediction) %>% select(Gene = gene, Target_rank = selection_rank_if_passed, Detection_pct = detection_pct,
                                               Peaks_25kb = n_variable_peaks)
  # Gene table of the cell type; group: score >= 0.4 predicted, 0.1-0.4 partly predicted, below 0.1 not predicted
  d <- comb %>% left_join(sel, by = "Gene") %>%
    left_join(if (!is.null(atac)) atac %>% select(Gene, ATAC_score = Score) else tibble(Gene = character(), ATAC_score = numeric()), by = "Gene") %>%
    left_join(target_spread(ds, comb$Gene), by = "Gene") %>%
    mutate(Dataset = ds, Group = factor(case_when(Score >= 0.4 ~ "Predicted", Score >= 0.1 ~ "Partly predicted", TRUE ~ "Not predicted"),
                                        levels = GROUP_LEVELS))
  rows[[length(rows) + 1]] <- d
  message(ds, ": ", paste(names(table(d$Group)), table(d$Group), collapse = ", "))
}
# All cell types in one table, with tissue and label
genes <- bind_rows(rows) %>% left_join(CELL_TYPES, by = "Dataset")
save_table(genes, "targets1000_D_gene_scores_and_properties")

# ---------------------------------------------------------------------------------------------------------------
# D. Share of predicted, partly predicted and not predicted genes per cell type
# ---------------------------------------------------------------------------------------------------------------
shares <- genes %>% count(Dataset, Label, Tissue, Group) %>% group_by(Dataset) %>% mutate(Percent = 100 * n / sum(n)) %>% ungroup()
save_table(shares, "targets1000_D_gene_groups_per_context")

# ---------------------------------------------------------------------------------------------------------------
# E. Gene properties by group, all cell types pooled
# ---------------------------------------------------------------------------------------------------------------
# Gene properties compared between groups, with display names
PROPERTIES <- c(Target_rank = "Target rank (1 = most variable)", Detection_pct = "Detection in training cells (%)",
                Test_target_SD = "SD of target in test cells", Test_target_mean = "Mean of target in test cells",
                N_Peaks = "Peaks in the 250 kb feature window", ATAC_score = "ATAC-only score")
# One row per gene and property (non-finite values dropped), then box statistics per property and group
long <- genes %>% select(Dataset, Gene, Group, all_of(names(PROPERTIES))) %>%
  pivot_longer(all_of(names(PROPERTIES)), names_to = "Property", values_to = "Value") %>% filter(is.finite(Value)) %>%
  mutate(Property = factor(PROPERTIES[Property], levels = PROPERTIES))
stats <- template_box_stats(long, Value, Property, Group) %>% mutate(x = as.integer(Group), fill = Group)
save_table(stats, "targets1000_E_gene_group_properties")

# ---------------------------------------------------------------------------------------------------------------
# F. Share of predicted genes by detection in training cells, one line per cell type
# ---------------------------------------------------------------------------------------------------------------
# Detection bins (% of training cells; targets are detected in >= 10%, so the first bin is 10-20)
DETECTION_BREAKS <- c(0, 20, 40, 60, 80, 100)
DETECTION_LABELS <- c("10-20", "20-40", "40-60", "60-80", "80-100")
# Per cell type and detection bin: genes, % predicted and median score
by_detection <- genes %>% filter(!is.na(Detection_pct)) %>%
  mutate(Detection_bin = cut(Detection_pct, DETECTION_BREAKS, labels = DETECTION_LABELS, include.lowest = TRUE)) %>%
  group_by(Dataset, Label, Tissue, Detection_bin) %>%
  summarise(n_genes = n(), Percent_predicted = 100 * mean(Group == "Predicted"), Median_score = median(Score, na.rm = TRUE),
            .groups = "drop") %>%
  # Bins with fewer than 20 genes left out as too noisy
  filter(n_genes >= 20)
save_table(by_detection, "targets1000_F_predicted_by_detection")
