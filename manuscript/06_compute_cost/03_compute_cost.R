# Compute-cost tables (Supplementary Table S5, built by 04_tableS5_compute.R) of the 1,000-target runs (peak approach,
# default parameters), at the tissue and cell-type level.
# Pipeline steps: elapsed, user CPU and system CPU time and peak RAM of each Slurm job (06_compute_cost/01_slurm_jobs.py); the
# linear-models and XGBoost steps also get their parallel workers' CPU time from the per-gene logs (not recorded by Slurm).
# Slurm samples memory every 30 s, so peak RAM of jobs shorter than 60 s that record under 50 MB is treated as not measured.
# Models: wall time and peak RAM of each model on each gene (06_compute_cost/02_gene_models.py).
# Outputs: tables/compute/supp_table_compute_pipeline.csv  per population and arm: time and peak RAM of each step and in total
#          tables/compute/supp_table_compute_models.csv    per population, arm and model: time per gene, total time, peak RAM
#          tables/compute/supp_table_compute_models_end_to_end.csv  per population, arm and model: end-to-end time and peak RAM
# Usage: Rscript 06_compute_cost/03_compute_cost.R [internal|all]   (internal = the 29 main-analysis populations, default)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(tidyr))

# Scope (first argument); compute tables folder; arms; step and model display names
scope <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else "internal"
COMPUTE_TABLES <- file.path(FIG_ROOT, "tables", "compute")
ARMS <- c("RNA only", "ATAC only", "Combined")
STEP_LABELS <- c(metacell = "Metacells", feature_extract = "Feature extraction", linear_models = "Linear models and RF",
                 xgboost = "XGBoost", pytorch_export = "Export for MLP/ResNet", mlp = "MLP", resnet = "ResNet")
MODEL_LABELS <- c(OLS = "OLS", Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic net", RandomForest = "Random forest",
                  XGBoost = "XGBoost", MLP = "MLP", ResNet = "ResNet")

# Cells of each population: manifests of the main analysis, developmental stages, cross-sample, heart and lung
manifests <- c(file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-22/redesign_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-03/timecourse_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-04/crosssample_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-06/heart_rv_manifest.tsv"),
               file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-06/lung_manifest.tsv"))
cells <- bind_rows(lapply(manifests, function(f) read.delim(f) %>% dplyr::select(Context = dataset, Cells = n_cells))) %>%
  dplyr::filter(!is.na(Cells)) %>%
  distinct(Context, .keep_all = TRUE)
# Main-analysis sample prefixes; whole-tissue contexts; level and main-analysis flag per context, kept by scope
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
  # Peak RAM of short jobs with < 50 MB set to NA (not measured)
  mutate(Max_RSS_MB = ifelse(Longest_task_s < 60 & Max_RSS_MB < 50, NA, Max_RSS_MB))
# Slurm does not record the CPU time of the parallel workers of the linear-models and XGBoost jobs; the workers log their
# own CPU time per gene and model (targets1000_model_resources.tsv.gz), which is added to those steps
worker_cpu <- read.delim(gzfile(file.path(COMPUTE_TABLES, "targets1000_model_resources.tsv.gz"))) %>%
  dplyr::filter(Model %in% c("OLS", "Ridge", "Lasso", "ElasticNet", "RandomForest", "XGBoost")) %>%
  mutate(Step = ifelse(Model == "XGBoost", "xgboost", "linear_models")) %>%
  group_by(Context, Arm, Step) %>%
  summarise(Worker_user_s = sum(User_CPU_Seconds, na.rm = TRUE), Worker_system_s = sum(System_CPU_Seconds, na.rm = TRUE), .groups = "drop")
# Worker CPU added to the Slurm CPU of those steps
steps <- steps %>% left_join(worker_cpu, by = c("Context", "Arm", "Step")) %>%
  mutate(User_CPU_s = User_CPU_s + coalesce(Worker_user_s, 0), System_CPU_s = System_CPU_s + coalesce(Worker_system_s, 0)) %>%
  dplyr::select(-Worker_user_s, -Worker_system_s)
# Pipeline totals per context and arm: steps, elapsed and CPU hours, peak RAM (GB)
pipeline <- steps %>% group_by(Level, Context, Label, Cells, Arm) %>%
  summarise(Steps = n(), Elapsed_h = sum(Elapsed_s) / 3600, User_h = sum(User_CPU_s) / 3600, System_h = sum(System_CPU_s) / 3600,
            Max_RAM_GB = max(Max_RSS_MB, na.rm = TRUE) / 1024, .groups = "drop") %>%
  mutate(Arm = factor(Arm, levels = ARMS))
# One row per step plus a Total row per context and arm; largest populations first; table saved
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
# Per context, arm and model: genes, median and total times, peak RAM and GPU memory (NA if none), median sizes; saved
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
# Data-split cost per context (one job for all arms)
split_cost <- read.delim(file.path(COMPUTE_TABLES, "targets1000_slurm_steps.tsv")) %>%
  dplyr::filter(Approach == "Peaks", Step == "data_split") %>%
  transmute(Context, Elapsed_s, User_CPU_s, System_CPU_s, Max_RSS_MB = ifelse(Longest_task_s < 60 & Max_RSS_MB < 50, NA, Max_RSS_MB))
# Shared cost per context and arm: metacells, features and the data split, summed (RAM: max)
shared <- steps %>% dplyr::filter(Step %in% c("metacell", "feature_extract")) %>%
  dplyr::select(Context, Arm, Elapsed_s, User_CPU_s, System_CPU_s, Max_RSS_MB) %>%
  bind_rows(tidyr::crossing(split_cost, Arm = ARMS)) %>%
  group_by(Context, Arm) %>%
  summarise(across(c(Elapsed_s, User_CPU_s, System_CPU_s), sum), Max_RSS_MB = max(Max_RSS_MB, na.rm = TRUE), .groups = "drop")
# Each linear/RF model's share of the linear-models job (by CPU time)
linear_share <- model_table %>% dplyr::filter(Model %in% MODEL_LABELS[1:5]) %>%
  group_by(Context, Arm) %>% mutate(Share = (Total_user_h + Total_system_h) / sum(Total_user_h + Total_system_h)) %>%
  ungroup() %>% transmute(Context, Arm = as.character(Arm), Model = as.character(Model), Step = "linear_models", Share)
# Own steps of every model with their share (XGBoost, MLP and ResNet: whole jobs) for every context and arm
own_steps <- bind_rows(linear_share,
                       tibble(Model = c("XGBoost", "MLP", "MLP", "ResNet", "ResNet"),
                              Step = c("xgboost", "pytorch_export", "mlp", "pytorch_export", "resnet"), Share = 1) %>%
                         tidyr::crossing(distinct(steps, Context, Arm)))
# Share-weighted cost of the own steps per context, arm and model
own <- own_steps %>% inner_join(steps %>% dplyr::select(Context, Arm, Step, Elapsed_s, User_CPU_s, System_CPU_s, Max_RSS_MB),
                                by = c("Context", "Arm", "Step")) %>%
  group_by(Context, Arm, Model) %>%
  summarise(Own_elapsed_s = sum(Share * Elapsed_s), Own_user_s = sum(Share * User_CPU_s), Own_system_s = sum(Share * System_CPU_s),
            Own_RAM_MB = max(Max_RSS_MB, na.rm = TRUE), .groups = "drop")
# End-to-end = shared + own (hours; RAM: max of both); table saved
end_to_end <- own %>% inner_join(shared, by = c("Context", "Arm")) %>% inner_join(contexts, by = "Context") %>%
  transmute(Level, Context, Label, Cells, Arm = factor(Arm, levels = ARMS), Model = factor(Model, levels = MODEL_LABELS),
            Shared_elapsed_h = Elapsed_s / 3600, Model_elapsed_h = Own_elapsed_s / 3600,
            Elapsed_h = (Elapsed_s + Own_elapsed_s) / 3600, User_h = (User_CPU_s + Own_user_s) / 3600,
            System_h = (System_CPU_s + Own_system_s) / 3600, Max_RAM_GB = pmax(Max_RSS_MB, Own_RAM_MB, na.rm = TRUE) / 1024)
write.csv(end_to_end %>% dplyr::select(-Label) %>% arrange(desc(Level), desc(Cells), Arm, Model),
          file.path(COMPUTE_TABLES, "supp_table_compute_models_end_to_end.csv"), row.names = FALSE)

# Pipeline totals in the log
print(as.data.frame(pipeline %>% arrange(desc(Level), desc(Cells), Arm) %>% dplyr::select(-Label) %>%
                      mutate(across(where(is.numeric), ~ signif(.x, 3)))))
