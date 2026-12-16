# Compute cost of the 1,000-target runs (peak approach, default parameters), at the tissue and cell-type level.
# Pipeline steps: elapsed, user CPU and system CPU time and peak RAM of each Slurm job (06_compute_cost/01_slurm_jobs.py); the
# linear-models and XGBoost steps also get their parallel workers' CPU time from the per-gene logs (not recorded by Slurm).
# Slurm samples memory every 30 s, so peak RAM of jobs shorter than 60 s that record under 50 MB is treated as not measured.
# Models: wall time and peak RAM of each model on each gene (06_compute_cost/02_gene_models.py).
# Outputs: tables/compute/supp_table_compute_pipeline.csv  per context and arm: time and peak RAM of each step and in total
#          tables/compute/supp_table_compute_models.csv    per context, arm and model: time per gene, total time, peak RAM
#          tables/compute/supp_table_compute_models_end_to_end.csv  per context, arm and model: end-to-end time and peak RAM
#          figures/compute/compute_pipeline_time_<level>      elapsed, user and system time of the pipeline by cells
#          figures/compute/compute_pipeline_memory_<level>    peak RAM of each model (per gene) and pipeline step by cells
#          figures/compute/compute_model_time_<level>         elapsed, user and system time of each model end to end
#          figures/compute/compute_model_memory_<level>       peak RAM of each model end to end by cells
# Usage: Rscript 06_compute_cost/03_compute_cost.R [internal|all]   (internal = the 29 internal-benchmark contexts, default)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(tidyr); library(patchwork) })

scope <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else "internal"
COMPUTE_TABLES <- file.path(FIG_ROOT, "tables", "compute")
COMPUTE_FIGS <- file.path(FIG_ROOT, "figures", "compute")
dir.create(COMPUTE_FIGS, recursive = TRUE, showWarnings = FALSE)
ARMS <- c("RNA only", "ATAC only", "Combined")
ARM_FILL <- c(`RNA only` = "#2a78d6", `ATAC only` = "#eb6834", Combined = "#1baf7a")
TIME_FILL <- c(Elapsed = "#2a78d6", User = "#1baf7a", System = "#eb6834")
STEP_LABELS <- c(metacell = "Metacells", feature_extract = "Feature extraction", linear_models = "Linear models and RF",
                 xgboost = "XGBoost", pytorch_export = "Export for MLP/ResNet", mlp = "MLP", resnet = "ResNet")
MODEL_LABELS <- c(OLS = "OLS", Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic net", RandomForest = "Random forest",
                  XGBoost = "XGBoost", MLP = "MLP", ResNet = "ResNet")
MODEL_COLOURS <- c(OLS = "#9e9e9e", Ridge = "#2a78d6", Lasso = "#5aa9e6", `Elastic net` = "#8a5cc2", `Random forest` = "#1baf7a",
                   XGBoost = "#eb6834", MLP = "#d7301f", ResNet = "#7a4a12")

# Cells of each context: redesign, time-course, cross-sample, heart and lung manifests
manifests <- c(file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-22/redesign_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-03/timecourse_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-04/crosssample_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-06/heart_rv_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-06/lung_manifest.tsv"))
cells <- bind_rows(lapply(manifests, function(f) read.delim(f) %>% dplyr::select(Context = dataset, Cells = n_cells))) %>%
  dplyr::filter(!is.na(Cells)) %>%
  distinct(Context, .keep_all = TRUE)
INTERNAL_SAMPLES <- c("E7.5_rep2", "PBMC_10K_D1", "MOUSE_BRAIN", "HUMAN_HEART_RV", "HUMAN_LUNG")
TISSUES <- c("E7.5_rep2", "E7.5_rep1", "E8.0_rep1", "E8.5_rep1", "E8.75_rep1", "PBMC_10K_D1_All", "PBMC_10K_D2_All",
             "MOUSE_BRAIN_All", "HUMAN_HEART_RV_All", "HUMAN_LUNG_All")
contexts <- cells %>%
  mutate(Level = ifelse(Context %in% TISSUES, "Tissue", "Cell type"),
         Internal = grepl(paste0("^(", paste(gsub(".", "\\.", INTERNAL_SAMPLES, fixed = TRUE), collapse = "|"), ")"), Context)) %>%
  dplyr::filter(scope == "all" | Internal)
# Axis label of a context: short name and cells
short_name <- function(x) {
  x <- sub("_All$", "", x)
  x <- sub("^PBMC_10K_", "PBMC ", x); x <- sub("^MOUSE_BRAIN", "Mouse brain", x)
  x <- sub("^HUMAN_HEART_RV", "Human heart", x); x <- sub("^HUMAN_LUNG", "Human lung", x)
  x <- gsub("pos", "+", x); gsub("_", " ", x)
}
contexts <- contexts %>% mutate(Label = sprintf("%s (%s cells)", short_name(Context), format(Cells, big.mark = ",", trim = TRUE)))

# Pipeline steps (peak approach) of the contexts in scope
steps <- read.delim(file.path(COMPUTE_TABLES, "targets1000_slurm_steps.tsv")) %>%
  dplyr::filter(Approach == "Peaks", Step %in% names(STEP_LABELS)) %>%
  inner_join(contexts, by = "Context") %>%
  mutate(Max_RSS_MB = ifelse(Longest_task_s < 60 & Max_RSS_MB < 50, NA, Max_RSS_MB))
# Slurm does not record the CPU time of the parallel workers of the linear-models and XGBoost jobs; the workers log their
# own CPU time per gene and model (targets1000_model_resources.tsv.gz), which is added to those steps
worker_cpu <- read.delim(gzfile(file.path(COMPUTE_TABLES, "targets1000_model_resources.tsv.gz"))) %>%
  dplyr::filter(Model %in% c("OLS", "Ridge", "Lasso", "ElasticNet", "RandomForest", "XGBoost")) %>%
  mutate(Step = ifelse(Model == "XGBoost", "xgboost", "linear_models")) %>%
  group_by(Context, Arm, Step) %>%
  summarise(Worker_user_s = sum(User_CPU_Seconds, na.rm = TRUE), Worker_system_s = sum(System_CPU_Seconds, na.rm = TRUE), .groups = "drop")
steps <- steps %>% left_join(worker_cpu, by = c("Context", "Arm", "Step")) %>%
  mutate(User_CPU_s = User_CPU_s + coalesce(Worker_user_s, 0), System_CPU_s = System_CPU_s + coalesce(Worker_system_s, 0)) %>%
  dplyr::select(-Worker_user_s, -Worker_system_s)
pipeline <- steps %>% group_by(Level, Context, Label, Cells, Arm) %>%
  summarise(Steps = n(), Elapsed_h = sum(Elapsed_s) / 3600, User_h = sum(User_CPU_s) / 3600, System_h = sum(System_CPU_s) / 3600,
            Max_RAM_GB = max(Max_RSS_MB, na.rm = TRUE) / 1024, .groups = "drop") %>%
  mutate(Arm = factor(Arm, levels = ARMS))
step_table <- steps %>%
  transmute(Level, Context, Cells, Arm, Step = STEP_LABELS[Step], Elapsed_h = Elapsed_s / 3600, User_h = User_CPU_s / 3600,
            System_h = System_CPU_s / 3600, Max_RAM_GB = Max_RSS_MB / 1024, CPUs, GPUs) %>%
  bind_rows(pipeline %>% transmute(Level, Context, Cells, Arm = as.character(Arm), Step = "Total", Elapsed_h, User_h, System_h,
                                   Max_RAM_GB)) %>%
  arrange(desc(Level), desc(Cells), factor(Arm, levels = ARMS), factor(Step, levels = c(STEP_LABELS, "Total")))
write.csv(step_table, file.path(COMPUTE_TABLES, "supp_table_compute_pipeline.csv"), row.names = FALSE)

# Models: time per gene, total time and peak RAM per context, arm and model
models <- read.delim(gzfile(file.path(COMPUTE_TABLES, "targets1000_model_resources.tsv.gz"))) %>%
  inner_join(contexts, by = "Context") %>%
  mutate(Model = factor(MODEL_LABELS[Model], levels = MODEL_LABELS), Arm = factor(Arm, levels = ARMS))
model_table <- models %>% group_by(Level, Context, Label, Cells, Arm, Model) %>%
  summarise(Genes = n_distinct(Gene), Median_s_per_gene = median(Wall_Seconds), Total_wall_h = sum(Wall_Seconds) / 3600,
            Total_user_h = sum(User_CPU_Seconds) / 3600, Total_system_h = sum(System_CPU_Seconds) / 3600,
            Max_RAM_GB = max(Max_RSS_MB, na.rm = TRUE) / 1024,
            Max_GPU_GB = suppressWarnings(max(Peak_CUDA_Allocated_MB, na.rm = TRUE)) / 1024,
            Median_train = median(N_Train), Median_features = median(N_Features), .groups = "drop") %>%
  mutate(Max_GPU_GB = ifelse(is.finite(Max_GPU_GB), Max_GPU_GB, NA))
write.csv(model_table %>% dplyr::select(-Label) %>% arrange(desc(Level), desc(Cells), Arm, Model),
          file.path(COMPUTE_TABLES, "supp_table_compute_models.csv"), row.names = FALSE)

# End-to-end cost of each model: the steps every model needs (data split, shared by the arms; metacells; features) plus
# its own jobs. The five models of the linear-models job (OLS, ridge, lasso, elastic net, RF) share that job's time in
# proportion to their per-gene CPU time; MLP and ResNet each carry the whole export step they read from.
split_cost <- read.delim(file.path(COMPUTE_TABLES, "targets1000_slurm_steps.tsv")) %>%
  dplyr::filter(Approach == "Peaks", Step == "data_split") %>%
  transmute(Context, Elapsed_s, User_CPU_s, System_CPU_s, Max_RSS_MB = ifelse(Longest_task_s < 60 & Max_RSS_MB < 50, NA, Max_RSS_MB))
shared <- steps %>% dplyr::filter(Step %in% c("metacell", "feature_extract")) %>%
  dplyr::select(Context, Arm, Elapsed_s, User_CPU_s, System_CPU_s, Max_RSS_MB) %>%
  bind_rows(tidyr::crossing(split_cost, Arm = ARMS)) %>%
  group_by(Context, Arm) %>%
  summarise(across(c(Elapsed_s, User_CPU_s, System_CPU_s), sum), Max_RSS_MB = max(Max_RSS_MB, na.rm = TRUE), .groups = "drop")
linear_share <- model_table %>% dplyr::filter(Model %in% MODEL_LABELS[1:5]) %>%
  group_by(Context, Arm) %>% mutate(Share = (Total_user_h + Total_system_h) / sum(Total_user_h + Total_system_h)) %>%
  ungroup() %>% transmute(Context, Arm = as.character(Arm), Model = as.character(Model), Step = "linear_models", Share)
own_steps <- bind_rows(linear_share,
                       tibble(Model = c("XGBoost", "MLP", "MLP", "ResNet", "ResNet"),
                              Step = c("xgboost", "pytorch_export", "mlp", "pytorch_export", "resnet"), Share = 1) %>%
                         tidyr::crossing(distinct(steps, Context, Arm)))
own <- own_steps %>% inner_join(steps %>% dplyr::select(Context, Arm, Step, Elapsed_s, User_CPU_s, System_CPU_s, Max_RSS_MB),
                                by = c("Context", "Arm", "Step")) %>%
  group_by(Context, Arm, Model) %>%
  summarise(Own_elapsed_s = sum(Share * Elapsed_s), Own_user_s = sum(Share * User_CPU_s), Own_system_s = sum(Share * System_CPU_s),
            Own_RAM_MB = max(Max_RSS_MB, na.rm = TRUE), .groups = "drop")
end_to_end <- own %>% inner_join(shared, by = c("Context", "Arm")) %>% inner_join(contexts, by = "Context") %>%
  transmute(Level, Context, Label, Cells, Arm = factor(Arm, levels = ARMS), Model = factor(Model, levels = MODEL_LABELS),
            Shared_elapsed_h = Elapsed_s / 3600, Model_elapsed_h = Own_elapsed_s / 3600,
            Elapsed_h = (Elapsed_s + Own_elapsed_s) / 3600, User_h = (User_CPU_s + Own_user_s) / 3600,
            System_h = (System_CPU_s + Own_system_s) / 3600, Max_RAM_GB = pmax(Max_RSS_MB, Own_RAM_MB, na.rm = TRUE) / 1024)
write.csv(end_to_end %>% dplyr::select(-Label) %>% arrange(desc(Level), desc(Cells), Arm, Model),
          file.path(COMPUTE_TABLES, "supp_table_compute_models_end_to_end.csv"), row.names = FALSE)

# Figure: elapsed, user and system time of each model end to end, tissues as bars, cell types as lines against cells
model_time_figure <- function(level) {
  d <- end_to_end %>% dplyr::filter(Level == level) %>%
    pivot_longer(c(Elapsed_h, User_h, System_h), names_to = "Time", values_to = "Hours") %>%
    mutate(Time = factor(sub("_h$", "", Time), levels = names(TIME_FILL)))
  base <- if (level == "Tissue") {
    ggplot(d %>% mutate(Label = reorder(Label, Cells)), aes(Label, Hours, fill = Model)) +
      geom_col(position = position_dodge(width = 0.85), width = 0.8) +
      scale_fill_manual(values = MODEL_COLOURS, name = NULL) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
      labs(x = NULL) + theme_pub(12) + theme(axis.text.x = element_text(size = 10, angle = 30, hjust = 1),
                                             plot.margin = margin(5, 5, 5, 25, "mm"))
  } else {
    ggplot(d, aes(Cells, Hours, colour = Model)) +
      geom_line(linewidth = 0.6) + geom_point(size = 1.2) +
      scale_colour_manual(values = MODEL_COLOURS, name = NULL) +
      scale_x_log10(labels = scales::label_comma()) + scale_y_log10() +
      labs(x = "Cells") + theme_pub(12)
  }
  base + facet_grid(Time ~ Arm, scales = "free_y") +
    labs(y = "Time (hours)",
         caption = paste("Each model end to end: data split, metacells and features, plus its own training (MLP and ResNet",
                         "include their input export). User and system: CPU time summed over cores.")) +
    theme(legend.position = "top", plot.caption = element_text(colour = INK_SECONDARY, size = 9))
}
# Figure: peak RAM of each model end to end (largest job it needs) against cells
model_memory_figure <- function(level) {
  ggplot(end_to_end %>% dplyr::filter(Level == level, is.finite(Max_RAM_GB)), aes(Cells, Max_RAM_GB, colour = Model)) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
    facet_wrap(~ Arm, nrow = 1) +
    scale_x_log10(labels = scales::label_comma()) +
    scale_y_log10(labels = function(x) paste(format(x, drop0trailing = TRUE, scientific = FALSE), "GB")) +
    scale_colour_manual(values = MODEL_COLOURS, name = NULL) +
    labs(x = "Cells", y = "Peak RAM (largest step)") +
    theme_pub(12) + theme(legend.position = "right")
}

# Figure A: elapsed, user and system time of the whole pipeline per context (ordered by cells), one panel per arm
time_figure <- function(level) {
  d <- pipeline %>% dplyr::filter(Level == level) %>%
    pivot_longer(c(Elapsed_h, User_h, System_h), names_to = "Time", values_to = "Hours") %>%
    mutate(Time = factor(sub("_h$", "", Time), levels = names(TIME_FILL)), Label = reorder(Label, Cells))
  ggplot(d, aes(Label, Hours, fill = Time)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    facet_wrap(~ Arm, ncol = 1) +
    scale_fill_manual(values = TIME_FILL, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Time (hours)",
         caption = paste("Summed over the pipeline steps from metacells to ResNet. User and system: CPU time summed over cores;",
                         "elapsed exceeds it where jobs wait on the GPU or on reading files.")) +
    theme_pub(12) + theme(legend.position = "top", axis.text.x = element_text(size = 10, angle = 40, hjust = 1),
                          plot.caption = element_text(colour = INK_SECONDARY, size = 9),
                          # Room on the left for the first angled label
                          plot.margin = margin(5, 5, 5, 30, "mm"))
}
# Figure B: peak RAM against cells, one line per model (per-gene maximum) and per pipeline step (job maximum)
memory_figure <- function(level) {
  dm <- model_table %>% dplyr::filter(Level == level) %>% transmute(Arm, Cells, Method = as.character(Model), Max_RAM_GB)
  ds <- steps %>% dplyr::filter(Level == level, Step %in% c("metacell", "feature_extract", "pytorch_export")) %>%
    transmute(Arm = factor(Arm, levels = ARMS), Cells, Method = STEP_LABELS[Step], Max_RAM_GB = Max_RSS_MB / 1024) %>%
    dplyr::filter(!is.na(Max_RAM_GB))
  panel <- function(d, colours, title) {
    ggplot(d, aes(Cells, Max_RAM_GB, colour = Method)) +
      geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
      facet_wrap(~ Arm, nrow = 1) +
      scale_x_log10(labels = scales::label_comma()) +
      scale_y_log10(labels = function(x) paste(format(x, drop0trailing = TRUE, scientific = FALSE), "GB")) +
      scale_colour_manual(values = colours, name = NULL) +
      labs(x = "Cells", y = "Peak RAM", title = title) +
      theme_pub(12) + theme(legend.position = "right", plot.title = element_text(face = "bold"))
  }
  step_colours <- c(Metacells = "#8a5cc2", `Feature extraction` = "#eb6834", `Export for MLP/ResNet` = "#2a78d6")
  panel(dm, MODEL_COLOURS, "Models (largest gene)") / panel(ds, step_colours, "Pipeline steps")
}
for (level in c("Tissue", "Cell type")) {
  if (!any(pipeline$Level == level)) next
  tag <- ifelse(level == "Tissue", "tissue", "celltype")
  n <- n_distinct(pipeline$Context[pipeline$Level == level])
  figs <- list(list(paste0("compute_pipeline_time_", tag), time_figure(level), max(180, 14 * n), 250),
               list(paste0("compute_pipeline_memory_", tag), memory_figure(level), 280, 190),
               list(paste0("compute_model_time_", tag), model_time_figure(level), 300, 230),
               list(paste0("compute_model_memory_", tag), model_memory_figure(level), 280, 110))
  for (f in figs) {
    ggsave(file.path(COMPUTE_FIGS, paste0(f[[1]], ".png")), f[[2]], width = f[[3]], height = f[[4]], units = "mm", dpi = 300, bg = "white")
    ggsave(file.path(COMPUTE_FIGS, paste0(f[[1]], ".pdf")), f[[2]], width = f[[3]], height = f[[4]], units = "mm", device = cairo_pdf, bg = "white")
  }
}

print(as.data.frame(pipeline %>% arrange(desc(Level), desc(Cells), Arm) %>% dplyr::select(-Label) %>%
                      mutate(across(where(is.numeric), ~ signif(.x, 3)))))
