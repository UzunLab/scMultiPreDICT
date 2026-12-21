# Supplementary Figure S7: sensitivity of the random forest test Spearman to k (smoothing neighbours) and the number of
# predictor HVGs. Each of the 9 sensitivity populations (3 whole tissues, 6 cell types) was rerun on 100 of its targets
# for every non-default value; the default value (k 20, 1,000 HVGs) is the main run restricted to the same 100 genes.
# Values a population could not run (k 50 in cell types with too few cells) are missing for that population. The TSS
# window, run the same way, is in the table and in Figure 3d, e (02_main_benchmark/06_fig3_atac_only.R).
# Thin lines: populations; thick line and points: median across the populations that ran every value; dashed line:
# default value. Rows: whole tissues and cell types. Colour: feature set.
# Inputs: per-gene test metrics (load_test_metrics); target lists of the sensitivity runs
#         (RUNS_ROOT/sensitivity_runs/targets1000/target_genes); tables/targets1000_preliminary/targets1000_A_median_spearman.csv
#         (02_main_benchmark/01_targets_preliminary.R)
# Outputs: figures/supplementary/Figure_2/suppfig_sensitivity_k, suppfig_sensitivity_hvg (.pdf/.png);
#          tables/supplementary/suppfig_sensitivity_context_medians.csv
# Usage: Rscript 02_main_benchmark/11_sensitivity.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Results of the main and sensitivity runs and the folders this script reads and writes
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TARGET_DIR <- file.path(RUNS_ROOT, "sensitivity_runs", "targets1000", "target_genes")
FIG_DIR <- supp_dir(2)
TABLE_DIR <- file.path(FIG_ROOT, "tables", "supplementary")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
# Model shown, base font size (pt)
MODEL <- "RandomForest"
BASE <- 7
# Sensitivity populations; the BMMC target lists in the same folder are not part of the analysis
CONTEXTS <- grep("^BMMC", sub("\\.txt$", "", list.files(TARGET_DIR, pattern = "\\.txt$")), value = TRUE, invert = TRUE)
# Label, tissue and level of each sensitivity population, and its 100 targets
contexts <- read.csv(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "targets1000_A_median_spearman.csv")) %>%
  distinct(Dataset, Label, Tissue, Level) %>% dplyr::filter(Dataset %in% CONTEXTS)
targets <- bind_rows(lapply(CONTEXTS, function(ds) data.frame(Dataset = ds, Gene = readLines(file.path(TARGET_DIR, paste0(ds, ".txt"))))))
# Parameter grid: values, default, the arms the parameter changes, and the load_test_metrics argument
GRID <- list(
  list(Parameter = "k (neighbours)", Values = c(5, 10, 15, 20, 30, 50), Default = 20, Arms = c("rna", "atac", "combined"), Arg = "k"),
  list(Parameter = "Predictor HVGs", Values = c(500, 1000, 1500, 2000), Default = 1000, Arms = c("rna", "combined"), Arg = "hvg"),
  list(Parameter = "TSS window (kb)", Values = c(25, 50, 100, 250, 500, 750, 1000), Default = 250, Arms = c("atac", "combined"),
       Arg = "window_kb"))

# Median random forest test Spearman of each population's 100 targets, per parameter value and arm
rows <- list()
for (g in GRID) for (arm in g$Arms) for (v in g$Values) {
  # Test metrics of this arm with the parameter set to v (others at default); skipped when no run exists
  args <- list(arm = arm, root = T1000_ROOT, datasets = CONTEXTS)
  args[[g$Arg]] <- v
  m <- do.call(load_test_metrics, args)
  if (nrow(m) == 0) next
  # Random forest, the population's 100 targets: median and number of scored genes
  rows[[length(rows) + 1]] <- m %>% dplyr::filter(Model == MODEL) %>% inner_join(targets, by = c("Dataset", "Gene")) %>%
    group_by(Dataset) %>% summarise(Median_Spearman = median(Spearman, na.rm = TRUE), N_genes = sum(!is.na(Spearman)),
                                    .groups = "drop") %>%
    mutate(Parameter = g$Parameter, Value = v, Default = g$Default, Arm = ARM_LABELS[[arm]])
}
sens <- bind_rows(rows) %>% dplyr::filter(N_genes > 0) %>% inner_join(contexts, by = "Dataset") %>%
  # Feature-set names and order of the paper (FEATURE_ARM_COLOURS)
  mutate(Arm = factor(c(`RNA-only` = "RNA only", `ATAC-only` = "ATAC only", Combined = "RNA + ATAC")[as.character(Arm)],
                      levels = names(FEATURE_ARM_COLOURS)),
         Parameter = factor(Parameter, levels = sapply(GRID, `[[`, "Parameter")),
         Level = factor(Level, levels = c("Tissue", "Cell type"), labels = c("Whole tissues", "Cell types")))
write.csv(sens, file.path(TABLE_DIR, "suppfig_sensitivity_context_medians.csv"), row.names = FALSE)
# Median across the populations that ran every value of the parameter in that arm
summary_lines <- sens %>% group_by(Parameter, Level, Arm) %>% mutate(N_values = n_distinct(Value)) %>%
  group_by(Parameter, Level, Arm, Dataset) %>% dplyr::filter(n_distinct(Value) == first(N_values)) %>%
  group_by(Parameter, Level, Arm, Value) %>%
  summarise(Median = median(Median_Spearman), N_contexts = n(), .groups = "drop")

# One parameter: populations as thin lines, their median as a thick line, whole tissues and cell types as rows
parameter_panel <- function(parameter) {
  d <- sens %>% dplyr::filter(Parameter == parameter)
  s <- summary_lines %>% dplyr::filter(Parameter == parameter)
  # Dashed default value, thin population lines, thick median line with points, log x with the tested values
  ggplot(d, aes(Value, Median_Spearman, colour = Arm)) +
    geom_vline(xintercept = d$Default[1], linetype = "dashed", colour = INK_MUTED, linewidth = 0.3) +
    geom_line(aes(group = interaction(Dataset, Arm)), linewidth = 0.25, alpha = 0.35) +
    geom_line(data = s, aes(y = Median), linewidth = 0.7) +
    geom_point(data = s, aes(y = Median), size = 1.1) +
    facet_grid(Level ~ ., drop = FALSE) +
    scale_x_log10(breaks = unique(d$Value)) +
    scale_colour_manual(values = FEATURE_ARM_COLOURS, name = NULL, drop = TRUE) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = parameter, y = "Median test Spearman (random forest)", title = parameter) +
    theme_template(BASE) + theme(legend.position = "top", strip.text = element_text(face = "bold"),
                                 axis.text.x = element_text(angle = 45, hjust = 1),
                                 plot.title = element_text(face = "bold", size = BASE + 1, hjust = 0.5))
}
# S7  one panel each for k and predictor HVGs
save_panel_to(parameter_panel("k (neighbours)"), FIG_DIR, "suppfig_sensitivity_k", 60, 100)
save_panel_to(parameter_panel("Predictor HVGs"), FIG_DIR, "suppfig_sensitivity_hvg", 60, 100)

# Median lines of every parameter, level and feature set in the log
print(as.data.frame(summary_lines %>% mutate(Median = round(Median, 3))), row.names = FALSE)
message("Saved sensitivity figures in ", FIG_DIR)
