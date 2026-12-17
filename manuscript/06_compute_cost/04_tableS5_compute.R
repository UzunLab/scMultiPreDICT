# Supplementary table: compute cost of the main analysis (default parameters, peak approach), from the tables of
# 06_compute_cost/02_gene_models.py (one record per model and gene) and 06_compute_cost/03_compute_cost.R (Slurm time per pipeline step).
# Models: per level, feature set and model, median time, CPU time and peak RAM of one gene model over all genes.
# Pipeline: per population and feature set, elapsed time of each pipeline step and in total, and total CPU time.
# Inputs: tables/compute/targets1000_model_resources.tsv.gz, tables/compute/supp_table_compute_pipeline.csv
# Outputs: <out>/Supplementary_Table_S5_models.csv, <out>/Supplementary_Table_S5_pipeline.csv
#          (out = tables/supplementary/final, or the folder given as the first argument for a dry run)
# Usage: Rscript 06_compute_cost/04_tableS5_compute.R [out_dir]

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Compute tables folder; output folder (first argument or the final tables folder)
COMPUTE <- file.path(FIG_ROOT, "tables", "compute")
OUT_DIR <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else file.path(FIG_ROOT, "tables", "supplementary", "final")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Feature-set, model and level labels and order (models as in Supplementary Table S2)
ARMS <- c("RNA only" = "RNA-only", "ATAC only" = "ATAC-only", Combined = "RNA + ATAC")
MODELS <- c(OLS = "OLS", Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic Net", RandomForest = "Random Forest",
            XGBoost = "XGBoost", MLP = "MLP", ResNet = "ResNet")
LEVELS <- c(Tissue = "Whole tissue", `Cell type` = "Cell type")
# Main-analysis populations in INTERNAL_CONTEXTS order
ctx <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level = LEVELS[as.character(Level)],
                                            Population = Label, Order = .I)]

# Per-gene model records of the main-analysis populations
m <- fread(cmd = paste("zcat", shQuote(file.path(COMPUTE, "targets1000_model_resources.tsv.gz"))))
m <- merge(m, ctx[, .(Context, Level)], by = "Context")
stopifnot(uniqueN(m$Context) == nrow(ctx))
# Per level, arm and model: counts, median sizes, time quartiles, median CPU time, RAM and GPU memory, timing scope
models <- m[, .(Populations = uniqueN(Context), `Gene models` = .N,
                `Median predictors` = as.integer(median(N_Features)), `Median training metacells` = as.integer(median(N_Train)),
                `Median time per gene (s)` = signif(median(Wall_Seconds), 3),
                `Time per gene, Q1 (s)` = signif(quantile(Wall_Seconds, 0.25), 3),
                `Time per gene, Q3 (s)` = signif(quantile(Wall_Seconds, 0.75), 3),
                `Median CPU time per gene (s)` = signif(median(User_CPU_Seconds + System_CPU_Seconds), 3),
                `Median peak RAM per gene (GB)` = signif(median(Max_RSS_MB) / 1024, 3),
                `Median peak GPU memory per gene (MB)` = signif(median(Peak_CUDA_Allocated_MB), 3),
                `Timed` = fifelse(Timing_Scope[1] == "train", "Training", "Training, prediction and saving")),
            by = .(Level, Arm, Model)]
# Display names and order
models[, `:=`(Level = factor(Level, levels = LEVELS), `Feature set` = factor(ARMS[Arm], levels = ARMS),
              Model = factor(MODELS[Model], levels = MODELS))]
# GPU memory only for the PyTorch models
models[!Model %in% c("MLP", "ResNet"), `Median peak GPU memory per gene (MB)` := NA]
setorder(models, Level, `Feature set`, Model)
models[, Arm := NULL]
setcolorder(models, c("Level", "Feature set", "Model"))

# Pipeline steps per population and feature set (elapsed hours), total elapsed and CPU hours
p <- fread(file.path(COMPUTE, "supp_table_compute_pipeline.csv"))
p <- merge(p[, -c("Level")], ctx, by = "Context")
# Step names -> column names, in order
STEPS <- c(Metacells = "Metacells (h)", `Feature extraction` = "Feature extraction (h)",
           `Linear models and RF` = "Linear models and Random Forest (h)", XGBoost = "XGBoost (h)",
           `Export for MLP/ResNet` = "Export for MLP and ResNet (h)", MLP = "MLP (h)", ResNet = "ResNet (h)",
           Total = "Total (h)")
p[, Step := factor(STEPS[Step], levels = STEPS)]
# Elapsed hours, one column per step; total CPU hours
wide <- dcast(p, Context + Arm ~ Step, value.var = "Elapsed_h")
cpu <- p[Step == "Total (h)", .(Context, Arm, `Total CPU time (h)` = User_h + System_h)]
# Every population and feature set, also those without a Slurm record (left empty)
grid <- CJ(Context = ctx$Context, Arm = names(ARMS))[ctx, on = "Context"]
cells <- unique(p[, .(Context, Cells)])
pipeline <- merge(merge(merge(grid, cells, by = "Context", all.x = TRUE), wide, by = c("Context", "Arm"), all.x = TRUE),
                  cpu, by = c("Context", "Arm"), all.x = TRUE)
# Totals of populations with a missing step left empty
incomplete <- rowSums(is.na(pipeline[, unname(STEPS[-length(STEPS)]), with = FALSE])) > 0
pipeline[incomplete, c("Total (h)", "Total CPU time (h)") := NA_real_]
# Display feature set; rows by feature set and population order; values rounded to 2 decimals; columns selected
pipeline[, `Feature set` := factor(ARMS[Arm], levels = ARMS)]
setorder(pipeline, `Feature set`, Order)
num <- c(unname(STEPS), "Total CPU time (h)")
pipeline[, (num) := lapply(.SD, function(x) round(x, 2)), .SDcols = num]
pipeline <- pipeline[, c("Feature set", "Tissue", "Level", "Population", "Cells", num), with = FALSE]

# Both tables saved (missing values empty) and printed
fwrite(models, file.path(OUT_DIR, "Supplementary_Table_S5_models.csv"))
fwrite(pipeline, file.path(OUT_DIR, "Supplementary_Table_S5_pipeline.csv"), na = "")
print(models, nrows = 100)
print(pipeline, nrows = 100)
# Populations and steps without a Slurm record
print(melt(pipeline, id.vars = c("Feature set", "Population", "Tissue"), measure.vars = num)[is.na(value)])
message("Written to ", OUT_DIR)
