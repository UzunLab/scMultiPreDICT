#!/usr/bin/env Rscript
# Step PREPARE (processed-object entry): checks a ready population object and splits its cells if it has no
# data_split column
# Arguments: --object population.rds --population [--fragments fragments.tsv.gz] [--config] [--lib] --out
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
cfg <- load_config(args)

obj <- readRDS(arg(args, "object"))
if (!all(c("RNA", "ATAC") %in% names(obj@assays))) stop("the object needs RNA and ATAC assays")
# Fragment file attached when given (needed for bins; objects shared without their fragment file)
fragments <- arg(args, "fragments")
if (!is.null(fragments)) {
  Signac::Fragments(obj[["ATAC"]]) <- NULL
  Signac::Fragments(obj[["ATAC"]]) <- Signac::CreateFragmentObject(fragments, cells = colnames(obj), validate.fragments = TRUE)
  message("Fragment file attached: ", fragments)
}
if ("data_split" %in% colnames(obj[[]])) {
  message("Using the object's data_split: ", paste(names(table(obj$data_split)), table(obj$data_split), sep = " = ", collapse = ", "))
} else {
  obj$data_split <- split_cells(colnames(obj), cfg)$data_split
  message("Cells split with seed ", cfg$split$seed)
}
saveRDS(obj, arg(args, "out"))
