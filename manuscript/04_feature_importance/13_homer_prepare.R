# Peak sets for HOMER known-motif enrichment of the top ATAC predictors (ATAC-only random forest SHAP, all targets per
# main-analysis population; Figure 7 and Supplementary Figures S26, S27).
#   foreground   union over the population's targets of each target's TOP_PEAKS peaks by mean |SHAP|
#   background   every other peak in the same targets' predictor sets (the peaks of their gene windows)
# Peaks on chromosomes other than chr1-22/19, X and Y are left out.
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R); one shap_values_raw.rds per target (its peaks)
# Outputs (below FIG_ROOT/tables/shap/homer_top_peaks/<population>/): foreground.bed, background.bed;
#         populations.tsv (population, genome, peak counts)
# Usage: Rscript 04_feature_importance/13_homer_prepare.R [population ...]   (default: every internal population)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Top peaks per target; results and output folders; mouse prefixes; chromosomes kept
TOP_PEAKS <- 5
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
OUT <- file.path(FIG_ROOT, "tables", "shap", "homer_top_peaks")
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
STANDARD <- paste0("chr", c(1:22, "X", "Y"))

# ATAC-only top features; populations with results, limited to those given as arguments
top <- fread(file.path(FIG_ROOT, "tables", "shap", "shap_top_features.csv.gz"))[Study == "Internal" & Arm == "ATAC only"]
contexts <- intersect(INTERNAL_CONTEXTS$Dataset, unique(top$Context))
args <- commandArgs(TRUE)
if (length(args)) contexts <- intersect(contexts, args)

# Peak names (chr-start-end) to a BED table with the name kept
to_bed <- function(p) {
  x <- tstrsplit(p, "-", fixed = TRUE)
  b <- data.table(chr = x[[1]], start = as.integer(x[[2]]), end = as.integer(x[[3]]), name = p, score = 0, strand = "+")
  b[chr %in% STANDARD][order(chr, start)]
}

summary <- list()
for (ctx in contexts) {
  # Population folder (stop if a foreground exists)
  d <- file.path(OUT, ctx)
  if (file.exists(file.path(d, "foreground.bed"))) stop(file.path(d, "foreground.bed"), " exists; move it before rerunning")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  # Foreground: the TOP_PEAKS peaks of every target
  t <- top[Context == ctx]
  fg <- unique(t[Rank <= TOP_PEAKS, Feature])
  # Candidate peaks of every target: its SHAP feature names
  files <- file.path(T1000, "scATAC_only/results/shap_analysis", ctx, "lsi/k20/w250kb/RandomForest/HVG", unique(t$Gene), "shap_values_raw.rds")
  files <- files[file.exists(files)]
  cand <- unique(unlist(lapply(files, function(f) readRDS(f)$feature_names)))
  # Background: all other candidate peaks; both written as BED (no header)
  bg <- setdiff(cand, fg)
  fg_b <- to_bed(fg); bg_b <- to_bed(bg)
  fwrite(fg_b, file.path(d, "foreground.bed"), sep = "\t", col.names = FALSE)
  fwrite(bg_b, file.path(d, "background.bed"), sep = "\t", col.names = FALSE)
  # Population row: genome, targets, peak counts and median widths
  summary[[ctx]] <- data.table(Context = ctx, Genome = if (any(startsWith(ctx, MOUSE))) "mm10" else "hg38",
                               Targets = uniqueN(t$Gene), Target_files = length(files), Foreground = nrow(fg_b), Background = nrow(bg_b),
                               Fg_median_width = median(fg_b$end - fg_b$start), Bg_median_width = median(bg_b$end - bg_b$start))
  print(summary[[ctx]])
}
# populations.tsv: new rows replace existing rows of the same population
s <- rbindlist(summary)
f <- file.path(OUT, "populations.tsv")
fwrite(if (file.exists(f)) unique(rbind(fread(f), s), by = "Context", fromLast = TRUE) else s, f, sep = "\t")
message("Done")
