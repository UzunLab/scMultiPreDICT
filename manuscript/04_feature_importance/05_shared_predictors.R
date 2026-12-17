# Tables for Figures 6 and 8 and Supplementary Figure S20: do many targets share the same top RNA predictors? RNA-only random
# forest SHAP. Targets: every target of the main-analysis populations whose SHAP is complete (shap_internal_targets in
# figure_utils.R) and, for the cancer samples, all modelled poor-prognosis genes. Each target's TOP_K predictors by mean
# |SHAP|. Per population and predictor:
#   Frequency   % of targets that have the predictor among their TOP_K
#   Mean_share  mean share of the target's total mean |SHAP| carried by the predictor, over the targets that have it
#   Total       sum of those shares over all targets / number of targets (frequency x mean share): its overall weight
#   Is_TF       the predictor is a TF (Lambert et al. 2018; mouse through MGI one-to-one orthologs)
# Random baseline: each target's TOP_K drawn at random from the population's predictor pool (median RNA predictors per
# target), N_PERM times; the 97.5% quantile of the most frequent random predictor's frequency.
# Populations with fewer than MIN_TARGETS targets are left out.
# Inputs: tables/shap/shap_top_features.csv.gz, shap_gene_summary.csv.gz (04_feature_importance/02_shap_collect.R)
# Outputs: tables/shap/shared_predictors_frequency.csv (read by 11_figS_shared_predictors.R, 17_fig6_panels.R and the
#          05_cancer scripts), shared_predictors_null.csv
# Usage: Rscript 04_feature_importance/05_shared_predictors.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Top predictors per target, random draws, fewest targets per population
TOP_K <- 20
N_PERM <- 200
MIN_TARGETS <- 30
# SHAP tables folder (input and output)
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
TAB_OUT <- SHAP_DIR
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)
# TF resources folder (01_download_tf_resources.sh); prefixes of the mouse populations
TF_DIR <- file.path(DATA_ROOT, "TF_RESOURCES")
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")

# Human TFs and their mouse one-to-one orthologs
human_tf <- unique(readLines(file.path(TF_DIR, "humantfs_TF_names_v_1.01.txt")))
hom <- fread(file.path(TF_DIR, "HOM_MouseHumanSequence.rpt"), select = c("DB Class Key", "Common Organism Name", "Symbol"))
setnames(hom, c("Key", "Organism", "Symbol"))
# Homology groups with exactly one human and one mouse gene
one2one <- hom[, if (sum(Organism == "human") == 1 && sum(grepl("mouse", Organism)) == 1)
  .(Human = Symbol[Organism == "human"], Mouse = Symbol[grepl("mouse", Organism)]), by = Key]
mouse_tf <- unique(one2one[Human %in% human_tf, Mouse])
# TF flag with the mouse or human list, by population
is_tf <- function(f, ctx) f %in% (if (any(startsWith(ctx, MOUSE))) mouse_tf else human_tf)

# Top predictors: main-analysis populations restricted to shap_internal_targets, cancer samples all targets
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Arm == "RNA only" & Rank <= TOP_K]
top <- rbind(top[Study == "Cancer"], merge(top[Study == "Internal"], shap_internal_targets(top[Study == "Internal"]), by = c("Context", "Gene")))
# Predictor pool per population: median number of RNA predictors per target
pool <- fread(file.path(SHAP_DIR, "shap_gene_summary.csv.gz"))[Arm == "RNA only", .(Pool = median(N_RNA)), by = .(Study, Context)]

set.seed(2025)
per_ctx <- lapply(split(top, by = c("Study", "Context")), function(d) {
  # Targets of the population (skip if too few)
  n <- uniqueN(d$Gene)
  if (n < MIN_TARGETS) return(NULL)
  ctx <- d$Context[1]
  # Per predictor: targets, mean share, median rank, frequency, total weight, TF flag; sorted by total weight
  freq <- d[, .(Targets = uniqueN(Gene), Mean_share = mean(Share), Median_rank = as.numeric(median(Rank)), Sum_share = sum(Share)), by = Feature][
    , `:=`(Study = d$Study[1], Context = ctx, N_targets = n, Frequency = 100 * Targets / n, Total = Sum_share / n,
           Is_TF = is_tf(Feature, ctx))][order(-Total)]
  # Random baseline: each target draws its number of top predictors from the pool; frequency of the most frequent draw
  p <- pool[Study == d$Study[1] & Context == ctx, Pool]; k <- d[, .N, by = Gene]$N
  null_max <- replicate(N_PERM, 100 * max(tabulate(unlist(lapply(k, function(m) sample.int(p, m))), nbins = p)) / n)
  list(freq = freq, null = data.table(Study = d$Study[1], Context = ctx, N_targets = n, Null_max_q975 = quantile(null_max, 0.975)))
})
# Skipped populations dropped; frequency and baseline tables stacked and saved
per_ctx <- per_ctx[!vapply(per_ctx, is.null, logical(1))]
freq <- rbindlist(lapply(per_ctx, `[[`, "freq")); null <- rbindlist(lapply(per_ctx, `[[`, "null"))
fwrite(freq, file.path(TAB_OUT, "shared_predictors_frequency.csv"))
fwrite(null, file.path(TAB_OUT, "shared_predictors_null.csv"))
message("Contexts with >= ", MIN_TARGETS, " targets: ", paste(unique(freq$Context), collapse = ", "))
message("Done")
