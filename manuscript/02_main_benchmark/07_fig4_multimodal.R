# Figure 4 tables (adding ATAC to RNA, main analysis, called peaks, default parameters). The Figure 4 panels are drawn
# from these tables by 02_main_benchmark/09_fig4_print.R.
#   fig4_source_data    per gene, population and model: RNA-only, ATAC-only and RNA + ATAC test Spearman and the change
#                       from adding ATAC (RNA + ATAC - RNA only; same genes and test cells)
#   fig4_change_shares  random forest, per population: share of genes improved (change >= +0.05), within +/-0.05 or
#                       reduced (<= -0.05)
# Inputs: per-gene test metrics (load_test_metrics); tables/targets1000_preliminary/targets1000_complete_contexts.csv
#         (02_main_benchmark/01_targets_preliminary.R)
# Outputs: tables/main/fig4_source_data.csv, fig4_change_shares.csv
# Usage: Rscript 02_main_benchmark/07_fig4_multimodal.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Results of the main runs and the folders this script reads and writes
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
PRELIM_TABLES <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
# Change in test Spearman that counts as improved or reduced
MARGIN <- 0.05
# Change classes, in display order
CLASSES <- c("Improved", "Within ±0.05", "Reduced")

# Populations complete in all three arms
complete <- read.csv(file.path(PRELIM_TABLES, "targets1000_complete_contexts.csv")) %>% count(Dataset) %>% dplyr::filter(n == 3)
contexts <- INTERNAL_CONTEXTS %>% dplyr::filter(Dataset %in% complete$Dataset)
message("Contexts: ", nrow(contexts), " (missing: ", paste(setdiff(INTERNAL_CONTEXTS$Dataset, contexts$Dataset), collapse = ", "), ")")
# Finite test Spearman of one arm per population, model and gene
arm <- function(a) load_test_metrics(a, root = T1000_ROOT, datasets = contexts$Dataset) %>% dplyr::filter(is.finite(Spearman)) %>%
  dplyr::select(Dataset, Model, Gene, Spearman)
# RNA + ATAC - RNA only per gene and model, with the gene's ATAC-only test Spearman of the same model
delta <- arm("combined") %>% rename(Combined = Spearman) %>%
  inner_join(arm("rna") %>% rename(RNA = Spearman), by = c("Dataset", "Model", "Gene")) %>%
  left_join(arm("atac") %>% rename(ATAC = Spearman), by = c("Dataset", "Model", "Gene")) %>%
  mutate(Spearman = Combined - RNA) %>% inner_join(contexts, by = "Dataset") %>%
  mutate(Model_label = MODEL_INFO$Label[match(Model, MODEL_INFO$Model)])
write.csv(delta, file.path(TABLE_DIR, "fig4_source_data.csv"), row.names = FALSE)

# Random forest: share of genes improved, within the margin or reduced, per population
shares <- delta %>% dplyr::filter(Model == "RandomForest") %>%
  mutate(Class = factor(ifelse(Spearman >= MARGIN, CLASSES[1], ifelse(Spearman <= -MARGIN, CLASSES[3], CLASSES[2])),
                        levels = CLASSES)) %>%
  count(Dataset, Class, .drop = FALSE) %>% group_by(Dataset) %>% mutate(Share = 100 * n / sum(n)) %>% ungroup() %>%
  inner_join(contexts %>% dplyr::select(Dataset, Tissue, Level, Label), by = "Dataset")
write.csv(shares, file.path(TABLE_DIR, "fig4_change_shares.csv"), row.names = FALSE)
message("Done")
