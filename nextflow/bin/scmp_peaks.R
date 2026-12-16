#!/usr/bin/env Rscript
# Step CALL_PEAKS: MACS2 peaks of a sample on all fragments, plus one call per labelled cell type with enough cells
# Arguments: --object qc.rds --genome [--labels labels.tsv] --min_cells --macs2 [--lib] --out
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)

obj <- readRDS(arg(args, "object"))
groups <- read_labels(arg(args, "labels"), colnames(obj))
# Unlabelled cells get no group call
if (!is.null(groups)) groups[groups %in% "unlabelled"] <- NA
outdir <- file.path(getwd(), "macs2")
dir.create(outdir, showWarnings = FALSE)
peaks <- call_peaks(obj, groups = groups, min_cells = as.integer(arg(args, "min_cells", "100")), genome = arg(args, "genome"),
                    macs2_path = arg(args, "macs2"), outdir = outdir)
saveRDS(peaks, arg(args, "out"))
