#!/usr/bin/env Rscript
# Step POPULATIONS: builds the whole tissue and each listed cell type of a sample (build_population) and assigns
# train/validation/test cells: the tissue is split at random, each cell type keeps its cells' tissue labels
# Arguments: --sample --object qc.rds --peaks peaks.rds [--labels labels.tsv --cell_types "A;B=name"] [--config]
#            --min_gene_fraction [--lib]
# Output: <population>.rds per population and populations.tsv (population, level)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
cfg <- load_config(args)
sample <- arg(args, "sample")
min_fraction <- as.numeric(arg(args, "min_gene_fraction", "0.10"))

obj <- readRDS(arg(args, "object"))
peaks <- readRDS(arg(args, "peaks"))
# Cell types as "label" or "label=name" (name used in the population's name)
entries <- split_list(arg(args, "cell_types"))
cell_types <- sub("=.*$", "", entries)
type_names <- ifelse(grepl("=", entries), sub("^[^=]*=", "", entries), gsub("[^A-Za-z0-9]+", "_", cell_types))
labels <- read_labels(arg(args, "labels"), colnames(obj))
if (length(cell_types) > 0 && is.null(labels)) stop("cell_types given without a labels file")
missing <- setdiff(cell_types, labels)
if (length(missing) > 0) stop("cell types not in the labels file: ", paste(missing, collapse = ", "))

# Whole tissue: genes detected in enough cells of at least one listed cell type (or of all cells if none listed)
groups <- if (length(cell_types) > 0) ifelse(labels %in% cell_types, labels, NA) else NULL
tissue_name <- paste0(sample, "_All")
tissue <- build_population(obj, peaks, gene_groups = groups, min_gene_fraction = min_fraction)
split <- split_cells(colnames(tissue), cfg)
tissue$data_split <- split$data_split
saveRDS(tissue, paste0(tissue_name, ".rds"))
index <- data.frame(population = tissue_name, level = "tissue")
rm(tissue); invisible(gc())

# Cell types: genes detected in enough of their own cells; split labels inherited from the tissue
for (i in seq_along(cell_types)) {
  ct <- cell_types[i]
  name <- paste0(sample, "_", type_names[i])
  cells <- colnames(obj)[labels %in% ct]
  pop <- build_population(obj, peaks, cells = cells, min_gene_fraction = min_fraction)
  pop$data_split <- split_cells(colnames(pop), cfg, inherit_from = split)$data_split
  saveRDS(pop, paste0(name, ".rds"))
  index <- rbind(index, data.frame(population = name, level = "cell_type"))
  message(sprintf("%s: %d cells, %d genes", name, ncol(pop), nrow(pop[["RNA"]])))
}
utils::write.table(index, "populations.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
