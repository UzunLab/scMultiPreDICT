#!/usr/bin/env Rscript
# Step SIMULATE (test profile): a small simulated population (simulate_multiome) saved as a ready population object
# Arguments: --n_genes --n_cells [--lib] --out population.rds
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
obj <- simulate_multiome(n_genes = as.integer(arg(args, "n_genes", "200")), n_cells = as.integer(arg(args, "n_cells", "300")))
saveRDS(obj, arg(args, "out"))
