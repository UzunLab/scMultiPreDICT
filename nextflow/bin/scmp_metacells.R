#!/usr/bin/env Rscript
# Step METACELLS: metacells of one population with peaks, or with genome-wide bins (count_bins + build_metacells)
# Arguments: --object population.rds --representation peaks|bins --genome [--config] [--lib] --out metacells.rds
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
cfg <- load_config(args)

obj <- readRDS(arg(args, "object"))
representation <- arg(args, "representation", "peaks")
bins <- if (representation == "bins") count_bins(obj, genome_seqinfo(arg(args, "genome")), bin_size = cfg$features$bin_size_bp) else NULL
saveRDS(build_metacells(obj, cfg, bins), arg(args, "out"))
