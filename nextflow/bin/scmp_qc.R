#!/usr/bin/env Rscript
# Step QC: reads a 10x Multiome sample (read_multiome) and keeps the cells inside the QC thresholds (run_qc)
# Arguments: --sample --genome --matrix_dir --fragments [--qc thresholds.yaml] [--lib] --out
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "scmp_common.R"))
args <- parse_args()
load_scmp(args)
genome <- arg(args, "genome")

obj <- read_multiome(arg(args, "matrix_dir"), arg(args, "fragments"), genome_annotation(genome), genome_seqinfo(genome))
message(sprintf("%s: %d cells, %d genes, %d peaks read", arg(args, "sample"), ncol(obj), nrow(obj[["RNA"]]), nrow(obj[["ATAC"]])))

# Thresholds from the YAML file (names as the run_qc() arguments); mitochondrial pattern from the genome
thresholds <- if (is.null(arg(args, "qc"))) list() else yaml::read_yaml(arg(args, "qc"))
if (is.null(thresholds$mt_pattern)) thresholds$mt_pattern <- if (genome == "mm10") "^mt-" else "^MT-"
obj <- do.call(run_qc, c(list(object = obj), thresholds))

saveRDS(obj, arg(args, "out"))
# Cells kept and their QC metrics
utils::write.csv(data.frame(cell = colnames(obj), obj[[]], check.names = FALSE), sub("\\.rds$", "_metrics.csv", arg(args, "out")),
                 row.names = FALSE)
