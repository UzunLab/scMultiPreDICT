#!/usr/bin/env Rscript
# Step FIT: fits and scores the models of one chunk of target genes (run_scmultipredict with saved metacells)
# Arguments: --object population.rds --metacells metacells.rds --targets chunk.txt --feature_sets "rna,atac,rna_atac"
#            --cores [--keep_predictions true] [--config] [--lib] --out folder
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
cfg <- load_config(args)

obj <- readRDS(arg(args, "object"))
mc <- readRDS(arg(args, "metacells"))
targets <- readLines(arg(args, "targets"))
targets <- targets[nzchar(targets)]
feature_sets <- trimws(strsplit(arg(args, "feature_sets", "rna,atac,rna_atac"), ",")[[1]])
res <- run_scmultipredict(obj, targets, feature_sets = feature_sets, config = cfg, n_cores = as.integer(arg(args, "cores", "1")),
                          keep_predictions = identical(arg(args, "keep_predictions"), "true"), metacells = mc)
write_results(res, arg(args, "out"))
