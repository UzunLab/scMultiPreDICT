# Collects the random forest TreeSHAP results (mean |SHAP| over the explained test cells, per feature) of every gene, arm
# and context into three tables for the Figure 6, 7 and 8 analyses. Default parameters of each arm; internal benchmark (HVG
# targets: every target with a SHAP result) and cancer samples (all modelled poor-prognosis genes).
# Features: ATAC peaks are named chr-start-end, every other feature is an RNA predictor gene.
# Selected features of a gene (as the preprint's selection rate, with mean |SHAP| in place of random forest Gini
# importance): its TOP_N features by mean |SHAP|. Selection rate of a feature type (computed downstream) = selected
# features of that type / average number of that type available per gene in the context x 100.
# Robustness: the smallest set of features carrying SELECT_SHARE of the gene's total mean |SHAP| (Sel80_* columns).
# Outputs (tables/shap/):
#   shap_gene_summary.csv.gz  per study, context, arm and gene: available and selected (top TOP_N) RNA and ATAC features,
#                             selection rates, the SELECT_SHARE counts, and the ATAC share of total mean |SHAP|
#   shap_top_features.csv.gz  per gene and arm: its TOP_N features with rank, type and share of total mean |SHAP|
#   shap_atac_peaks.csv.gz    per gene and arm: every ATAC peak with its mean |SHAP|, rank among peaks and selected flag
# Usage: Rscript 04_feature_importance/02_shap_collect.R [n_cores]

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(parallel) })

N_CORES <- as.integer(c(commandArgs(TRUE), 4)[1])
SELECT_SHARE <- 0.8
TOP_N <- 30
OUT_DIR <- Sys.getenv("SHAP_TABLE_OUT", unset = file.path(FIG_ROOT, "tables", "shap"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
CANCER_ROOTS <- file.path(RESULTS_ROOT, c(".", "CANCER_REST_TARGETS_2026-11-07"))
ARMS <- c(scRNA_only = "RNA only", scATAC_only = "ATAC only", scRNA_scATAC = "RNA + ATAC")
# Default-parameter folder of each arm: internal (HVG predictors) and cancer (all expressed genes as predictors)
PARAMS <- list(Internal = c(scRNA_only = "pca/k20/hvg1000", scATAC_only = "lsi/k20/w250kb", scRNA_scATAC = "pca_lsi/k20/w250kb_hvg1000"),
               Cancer = c(scRNA_only = "pca/k20/all_expr_det10pct", scATAC_only = "lsi/k20/w250kb",
                          scRNA_scATAC = "pca_lsi/k20/w250kb_all_expr_det10pct"))
CANCER_SAMPLES <- c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8", "Squamous_Carcinoma_HC1", "Squamous_Carcinoma_HC2",
                    "LUAD_T255", "LUAD_T264")

# One row per SHAP result file: study, context, arm, gene, file
jobs <- rbindlist(c(
  lapply(INTERNAL_CONTEXTS$Dataset, function(ctx) rbindlist(lapply(names(ARMS), function(a) {
    f <- Sys.glob(file.path(T1000, a, "results/shap_analysis", ctx, PARAMS$Internal[[a]], "RandomForest/HVG/*/shap_values_raw.rds"))
    if (length(f)) data.table(Study = "Internal", Context = ctx, Arm = ARMS[[a]], Gene = basename(dirname(f)), File = f)
  }))),
  lapply(CANCER_SAMPLES, function(s) rbindlist(lapply(names(ARMS), function(a) {
    f <- Sys.glob(file.path(CANCER_ROOTS, a, "results/shap_analysis", s, PARAMS$Cancer[[a]], "RandomForest/Cancer_targets/*/shap_values_raw.rds"))
    if (length(f)) data.table(Study = "Cancer", Context = s, Arm = ARMS[[a]], Gene = basename(dirname(f)), File = f)
  })))))
jobs <- unique(jobs, by = c("Study", "Context", "Arm", "Gene"))
message(nrow(jobs), " SHAP results"); print(dcast(jobs[, .N, by = .(Study, Arm)], Study ~ Arm, value.var = "N"))

# Summaries of one gene's SHAP result
collect_one <- function(i) {
  j <- jobs[i]
  x <- tryCatch(readRDS(j$File), error = function(e) NULL)
  if (is.null(x) || is.null(x$mean_abs_shap)) return(NULL)
  imp <- x$mean_abs_shap; names(imp) <- x$feature_names
  d <- data.table(Feature = names(imp), SHAP = as.numeric(imp))[order(-SHAP)]
  d[, `:=`(Type = ifelse(grepl("^chr.+-[0-9]+-[0-9]+$", Feature), "ATAC", "RNA"), Rank = .I,
           Share = if (sum(SHAP) > 0) SHAP / sum(SHAP) else 0)]
  # Selected: the top TOP_N features; robustness: smallest top set reaching SELECT_SHARE of the total (at least one)
  d[, `:=`(Selected = Rank <= TOP_N, Sel80 = Rank <= max(1L, which(cumsum(Share) >= SELECT_SHARE)[1]))]
  key <- j[, .(Study, Context, Arm, Gene)]
  summary <- cbind(key, d[, .(N_RNA = sum(Type == "RNA"), N_ATAC = sum(Type == "ATAC"),
                              Sel_RNA = sum(Selected & Type == "RNA"), Sel_ATAC = sum(Selected & Type == "ATAC"),
                              Sel80_RNA = sum(Sel80 & Type == "RNA"), Sel80_ATAC = sum(Sel80 & Type == "ATAC"),
                              ATAC_share = sum(Share[Type == "ATAC"]), Total_SHAP = sum(SHAP))])
  list(summary = summary, top = cbind(key, d[Rank <= TOP_N, .(Rank, Feature, Type, SHAP, Share)]),
       peaks = cbind(key, d[Type == "ATAC", .(Feature, SHAP, Share, Peak_rank = seq_len(.N), Selected)]))
}
res <- mclapply(seq_len(nrow(jobs)), collect_one, mc.cores = N_CORES)
res <- res[!vapply(res, is.null, logical(1))]
summary <- rbindlist(lapply(res, `[[`, "summary"))
# Selection rate: selected / average available of that type per gene in the context and arm x 100 (preprint definition)
summary[, `:=`(Rate_RNA = 100 * Sel_RNA / mean(N_RNA), Rate_ATAC = 100 * Sel_ATAC / mean(N_ATAC)), by = .(Study, Context, Arm)]
summary[!is.finite(Rate_ATAC), Rate_ATAC := NA_real_]
# Internal genes: SHAP group of script 04_feature_importance/03_shap_gene_selection.R (top ATAC-only genes or random contrast genes)
groups <- fread(file.path(FIG_ROOT, "tables", "targets1000_preliminary", "targets1000_O_shap_gene_selection.csv"))
setnames(groups, tolower(names(groups)))
if (all(c("dataset", "gene", "group") %in% names(groups)))
  summary <- merge(summary, groups[, .(Context = dataset, Gene = gene, Group = group)], by = c("Context", "Gene"), all.x = TRUE)
fwrite(summary, file.path(OUT_DIR, "shap_gene_summary.csv.gz"))
fwrite(rbindlist(lapply(res, `[[`, "top")), file.path(OUT_DIR, "shap_top_features.csv.gz"))
fwrite(rbindlist(lapply(res, `[[`, "peaks")), file.path(OUT_DIR, "shap_atac_peaks.csv.gz"))
message("Collected ", nrow(summary), " genes (", nrow(jobs) - length(res), " unreadable)")
