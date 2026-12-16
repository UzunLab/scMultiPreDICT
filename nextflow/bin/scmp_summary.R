#!/usr/bin/env Rscript
# Step SUMMARY: all populations' metrics in one table, and the median test Spearman per population, ATAC
# representation, feature set and model
# Arguments: --metrics "a.csv b.csv ..." --out folder
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
suppressPackageStartupMessages(library(data.table))
args <- parse_args()
out <- arg(args, "out")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

all <- rbindlist(lapply(strsplit(arg(args, "metrics"), " +")[[1]], fread), fill = TRUE)
fwrite(all, file.path(out, "all_metrics.csv.gz"))
med <- all[split == "test", .(n_genes = uniqueN(target_gene), median_spearman = median(spearman, na.rm = TRUE)),
           by = .(population, atac_representation, feature_set, model)]
fwrite(med, file.path(out, "median_test_spearman.csv"))
print(med)
