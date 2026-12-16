#!/usr/bin/env Rscript
# Step MERGE: joins the chunk results of one population into one table per output (metrics, failed genes,
# predictions, ATAC features), with the population name added as the first column
# Arguments: --population --chunks "dir1 dir2 ..." --out folder
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
population <- arg(args, "population")
chunks <- strsplit(arg(args, "chunks"), " +")[[1]]
out <- arg(args, "out")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Rows of one file name across all chunks, population first
gather <- function(file) {
  paths <- file.path(chunks, file)
  paths <- paths[file.exists(paths)]
  if (length(paths) == 0) return(NULL)
  d <- data.table::rbindlist(lapply(paths, data.table::fread), fill = TRUE)
  cbind(population = population, d)
}
for (f in c("metrics.csv", "failed.csv", "atac_features_atac.csv", "atac_features_rna_atac.csv")) {
  d <- gather(f)
  if (!is.null(d)) data.table::fwrite(d, file.path(out, f))
}
predictions <- gather("predictions.csv.gz")
if (!is.null(predictions)) data.table::fwrite(predictions, file.path(out, "predictions.csv.gz"))
# Settings and RNA predictors are the same in every chunk
for (f in c("config.yaml", list.files(chunks[1], pattern = "^rna_predictors_"))) file.copy(file.path(chunks[1], f), file.path(out, f))
message(sprintf("%s: %d chunks merged", population, length(chunks)))
