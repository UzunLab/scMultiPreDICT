# Supplementary figure: sensitivity of the random forest test Spearman to k (smoothing neighbours), the number of
# predictor HVGs and the TSS window, in the 1,000-target design (run_2026-11-03_targets1000). Each of the 9 contexts
# (3 whole tissues, 6 cell types; the BMMC contexts of the run are left out, as BMMC is not in the benchmark) was rerun on 100 of its targets for every non-default value; the default value
# (k 20, 1,000 HVGs, 250 kb) is the main run restricted to the same 100 genes. Values a context could not run (k 50 in
# cell types with too few cells) are missing for that context.
# Thin lines: contexts; thick line and points: median across the contexts that ran every value; dashed line: default value.
# Rows: whole tissues and cell types; columns: parameter. Colour: arm.
# Inputs: per-gene test metrics (load_test_metrics), target lists in Peak_Approach/sensitivity_runs/targets1000/target_genes
# Outputs: figures/supplementary/suppfig_sensitivity.pdf/png, suppfig_sensitivity_<parameter>.pdf/png;
#          tables/supplementary/suppfig_sensitivity_context_medians.csv
# Usage: Rscript 02_main_benchmark/11_sensitivity.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(patchwork))

T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TARGET_DIR <- file.path(RUNS_ROOT, "sensitivity_runs", "targets1000", "target_genes")
# Supplementary folder of each parameter: k and predictor HVGs with Figure 2, TSS window with Figure 3
FIG_DIRS <- c(k = supp_dir(2), hvg = supp_dir(2), window = supp_dir(3))
TABLE_DIR <- file.path(FIG_ROOT, "tables", "supplementary")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
MODEL <- "RandomForest"
BASE <- 7
# Sensitivity contexts without BMMC (not in the internal benchmark)
CONTEXTS <- grep("^BMMC", sub("\\.txt$", "", list.files(TARGET_DIR, pattern = "\\.txt$")), value = TRUE, invert = TRUE)
contexts <- read.csv(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "targets1000_A_median_spearman.csv")) %>%
  distinct(Dataset, Label, Tissue, Level) %>% dplyr::filter(Dataset %in% CONTEXTS)
targets <- bind_rows(lapply(CONTEXTS, function(ds) data.frame(Dataset = ds, Gene = readLines(file.path(TARGET_DIR, paste0(ds, ".txt"))))))
# Parameter grid: values, default, the arms the parameter changes, and the load_test_metrics argument
GRID <- list(
  list(Parameter = "k (neighbours)", Values = c(5, 10, 15, 20, 30, 50), Default = 20, Arms = c("rna", "atac", "combined"), Arg = "k"),
  list(Parameter = "Predictor HVGs", Values = c(500, 1000, 1500, 2000), Default = 1000, Arms = c("rna", "combined"), Arg = "hvg"),
  list(Parameter = "TSS window (kb)", Values = c(25, 50, 100, 250, 500, 750, 1000), Default = 250, Arms = c("atac", "combined"),
       Arg = "window_kb"))

# Median random forest test Spearman of each context's 100 targets, per parameter value and arm
rows <- list()
for (g in GRID) for (arm in g$Arms) for (v in g$Values) {
  args <- list(arm = arm, root = T1000_ROOT, datasets = CONTEXTS)
  args[[g$Arg]] <- v
  m <- do.call(load_test_metrics, args)
  if (nrow(m) == 0) next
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
# Median across the contexts that ran every value of the parameter in that arm
summary_lines <- sens %>% group_by(Parameter, Level, Arm) %>% mutate(N_values = n_distinct(Value)) %>%
  group_by(Parameter, Level, Arm, Dataset) %>% dplyr::filter(n_distinct(Value) == first(N_values)) %>%
  group_by(Parameter, Level, Arm, Value) %>%
  summarise(Median = median(Median_Spearman), N_contexts = n(), .groups = "drop")

# One parameter: contexts as thin lines, the median across contexts as a thick line, whole tissues and cell types as rows
parameter_panel <- function(parameter) {
  d <- sens %>% dplyr::filter(Parameter == parameter)
  s <- summary_lines %>% dplyr::filter(Parameter == parameter)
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
# One figure per parameter, in the supplementary folder of its main figure
panels <- lapply(levels(sens$Parameter), parameter_panel)
file_names <- c("k", "hvg", "window")
# k and predictor HVGs only; the TSS window is Figure 3d, e (02_main_benchmark/06_fig3_atac_only.R)
for (i in which(file_names %in% c("k", "hvg"))) save_panel_to(panels[[i]], FIG_DIRS[[file_names[i]]], paste0("suppfig_sensitivity_", file_names[i]), 60, 100)

print(as.data.frame(summary_lines %>% mutate(Median = round(Median, 3))), row.names = FALSE)
message("Saved sensitivity figures in ", paste(unique(FIG_DIRS), collapse = ", "))
