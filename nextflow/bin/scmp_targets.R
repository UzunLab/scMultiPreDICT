#!/usr/bin/env Rscript
# Step SELECT_TARGETS: target genes of one population (select_targets), or the union of several target lists
# (union_targets, for a whole tissue)
# Arguments: --object population.rds [--config] [--lib] --out targets.txt
#        or: --union "a.txt b.txt ..." --out targets.txt
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
out <- arg(args, "out")

if (!is.null(arg(args, "union"))) {
  files <- strsplit(arg(args, "union"), " +")[[1]]
  targets <- union_targets(lapply(files, readLines))
  message(sprintf("Union of %d lists: %d targets", length(files), length(targets)))
} else {
  sel <- select_targets(readRDS(arg(args, "object")), load_config(args))
  targets <- sel$targets
  utils::write.csv(sel$details, sub("\\.txt$", "_details.csv", out), row.names = FALSE)
  message(sprintf("%d targets", length(targets)))
}
writeLines(targets, out)
