#!/usr/bin/env Rscript
# Step COMPARE (reproduction runs): per-gene metrics of one population vs a reference table with the columns of the
# Zenodo per_gene_metrics_main_analysis.csv.gz; writes every joined row and a summary of the differences
# Arguments: --population --metrics metrics.csv --reference reference.csv.gz [--tolerance 1e-6] [--only_run_genes true]
#            --out prefix
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
suppressPackageStartupMessages(library(data.table))
args <- parse_args()
population <- arg(args, "population")
tol <- as.numeric(arg(args, "tolerance", "1e-6"))
key <- c("target_gene", "feature_set", "atac_representation", "model", "split")

pkg <- fread(arg(args, "metrics"))[, c(key, "spearman", "r2", "rmse"), with = FALSE]
ref <- fread(arg(args, "reference"))[population_id == population]
# Reference labels written as in the package output
ref[atac_representation == "500-bp bins", atac_representation := "Bins"]
ref[atac_representation == "", atac_representation := NA_character_]
pkg[atac_representation == "", atac_representation := NA_character_]
# Only the feature sets, representations and models that were run (and only its genes, for trial runs)
ref <- ref[unique(pkg[, .(feature_set, atac_representation, model)]), on = .(feature_set, atac_representation, model), nomatch = 0]
if (identical(arg(args, "only_run_genes"), "true")) ref <- ref[target_gene %in% pkg$target_gene]
m <- merge(pkg, ref[, c(key, "spearman", "r2", "rmse"), with = FALSE], by = key, all = TRUE, suffixes = c("_run", "_reference"))
m[, d_spearman := abs(spearman_run - spearman_reference)]
fwrite(m, paste0(arg(args, "out"), "_comparison.csv.gz"))

s <- m[, .(rows = .N, missing_in_run = sum(is.na(spearman_run) & !is.na(spearman_reference)),
           missing_in_reference = sum(is.na(spearman_reference) & !is.na(spearman_run)),
           max_d_spearman = suppressWarnings(max(d_spearman, na.rm = TRUE)),
           median_d_spearman = median(d_spearman, na.rm = TRUE),
           n_above_tolerance = sum(d_spearman > tol, na.rm = TRUE)),
       by = .(feature_set, atac_representation, model)]
s[, population := population]
s[, reproduced := missing_in_run == 0 & missing_in_reference == 0 & n_above_tolerance == 0]
setcolorder(s, "population")
fwrite(s, paste0(arg(args, "out"), "_summary.csv"))
print(s)
message(sprintf("%s: %s", population, if (all(s$reproduced)) "reproduced" else "DIFFERENCES FOUND"))
