# Tables for Supplementary Figure S21 (GO panel, drawn by 10_figS_go_grid.R) and for 09_msigdb_frequent_predictors.R:
# GO enrichment of the predictors that recur among the targets' top RNA predictors (RNA-only random forest SHAP).
# Per population: frequency of each predictor = targets that have it among their TOP_K predictors; the N_TOP most
# frequent predictors (ties at the cut-off kept) are tested for GO Biological Process over-representation
# (clusterProfiler enrichGO, Benjamini-Hochberg) against the population's own predictor pool as background.
# Two versions: all predictors, and without ribosomal protein (RPL/RPS/RPLP) and mitochondrial (MT-) genes, which recur
# because of shared translation and cell-quality signals.
# Terms: FDR < FDR_MAX, gene-set size MIN_GS-MAX_GS; redundant terms merged with simplify() (semantic similarity 0.7).
# Studies: internal (every target of the main-analysis populations whose SHAP is complete, shap_internal_targets in
# figure_utils.R) or cancer (all modelled targets; tables only).
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R), one shap_values_raw.rds per
#         population (its predictor pool)
# Outputs: tables/shap/go_frequent_predictors/<study>_frequent_predictors.csv (every population's selected predictors),
#          <study>_go_terms.csv (every tested term), <study>_go_terms_simplified.csv; the script stops if one exists
# Usage: Rscript 04_feature_importance/08_go_frequent_predictors.R <cancer|internal>

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(clusterProfiler); library(org.Hs.eg.db); library(org.Mm.eg.db) })

# Study (first argument: cancer or internal)
STUDY <- match.arg(commandArgs(TRUE)[1], c("cancer", "internal"))
# Top predictors per target, most frequent predictors tested, FDR threshold, gene-set size range
TOP_K <- 20
N_TOP <- 100
FDR_MAX <- 0.05
MIN_GS <- 10
MAX_GS <- 500
# SHAP tables (input) and output folders; stop if an output exists
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
OUT <- file.path(FIG_ROOT, "tables", "shap", "go_frequent_predictors")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in file.path(OUT, paste0(STUDY, c("_frequent_predictors.csv", "_go_terms.csv", "_go_terms_simplified.csv")))) {
  if (file.exists(f)) stop(f, " exists; move it before rerunning")
}
# Main-analysis and cancer results folders; cancer sample display names
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
CANCER_ROOTS <- file.path(RESULTS_ROOT, c(".", "CANCER_REST_TARGETS_2026-11-07"))
CANCER_LABELS <- c(Squamous_Carcinoma_CA5 = "SCC tumour CA5", Squamous_Carcinoma_CA8 = "SCC tumour CA8",
                   Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                   LUAD_T255 = "LUAD tumour T255", LUAD_T264 = "LUAD tumour T264")
# Mouse population test; ribosomal protein or mitochondrial gene test
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
is_mouse <- function(ctx) any(startsWith(ctx, MOUSE))
is_rp_mt <- function(g) grepl("^(RPL|RPS|RPLP)[0-9]|^MT-", toupper(g))

# Predictor pool of a context: the features of one of its SHAP results
pool_of <- function(ctx) {
  f <- if (STUDY == "cancer") Sys.glob(file.path(CANCER_ROOTS, "scRNA_only/results/shap_analysis", ctx,
                                                 "pca/k20/all_expr_det10pct/RandomForest/Cancer_targets/*/shap_values_raw.rds"))[1]
       else Sys.glob(file.path(T1000, "scRNA_only/results/shap_analysis", ctx, "pca/k20/hvg1000/RandomForest/HVG/*/shap_values_raw.rds"))[1]
  readRDS(f)$feature_names
}

# Top TOP_K RNA-only predictors of every target of the study
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == ifelse(STUDY == "cancer", "Cancer", "Internal") &
                                                                Arm == "RNA only" & Rank <= TOP_K]
# Internal targets: shap_internal_targets (figure_utils.R), as in 05_shared_predictors.R and 07_collectri_roc.R
if (STUDY == "internal") top <- merge(top, shap_internal_targets(top), by = c("Context", "Gene"))
# Populations with results, in the study's order
contexts <- if (STUDY == "cancer") intersect(names(CANCER_LABELS), unique(top$Context)) else intersect(INTERNAL_CONTEXTS$Dataset, unique(top$Context))

# Frequency of every predictor, the N_TOP most frequent (ties kept), and GO over-representation against the pool
sel_all <- list(); go_all <- list(); go_simple <- list()
for (ctx in contexts) {
  # Population's top predictors, number of targets, predictor pool, species annotation
  d <- top[Context == ctx]
  n_targets <- uniqueN(d$Gene)
  pool <- unique(pool_of(ctx))
  org <- if (is_mouse(ctx)) org.Mm.eg.db else org.Hs.eg.db
  for (version in c("All predictors", "Without RP and MT genes")) {
    # Pool of this version; targets per predictor, most frequent first
    keep_pool <- if (version == "All predictors") pool else pool[!is_rp_mt(pool)]
    f <- d[Feature %in% keep_pool, .(Targets = uniqueN(Gene)), by = .(Predictor = Feature)][order(-Targets)]
    # Count of the N_TOP-th predictor; every predictor at or above it selected
    cut <- f$Targets[min(N_TOP, nrow(f))]
    s <- f[Targets >= cut][, `:=`(Context = ctx, Version = version, N_targets = n_targets, Frequency = 100 * Targets / n_targets)]
    sel_all[[paste(ctx, version)]] <- s
    # GO BP over-representation against the pool; every term kept (cut-offs 1)
    ego <- enrichGO(s$Predictor, OrgDb = org, keyType = "SYMBOL", ont = "BP", universe = keep_pool,
                    pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = MIN_GS, maxGSSize = MAX_GS)
    if (is.null(ego) || !nrow(ego@result)) next
    # All tested terms with population, version, selected and pool sizes
    r <- as.data.table(ego@result)[, `:=`(Context = ctx, Version = version, Selected = nrow(s), Pool = length(keep_pool))]
    go_all[[paste(ctx, version)]] <- r
    # Significant terms merged by semantic similarity (0.7), lowest FDR kept
    if (any(r$p.adjust < FDR_MAX)) {
      ego@result <- ego@result[ego@result$p.adjust < FDR_MAX, ]
      go_simple[[paste(ctx, version)]] <- as.data.table(simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)@result)[
        , `:=`(Context = ctx, Version = version)]
    }
    message(sprintf("%s | %s: %d predictors (in >= %d of %d targets), %d terms FDR < %.2f", ctx, version, nrow(s), cut,
                    n_targets, sum(r$p.adjust < FDR_MAX), FDR_MAX))
  }
}
# Three tables stacked and saved; top 5 simplified terms per population in the log
sel <- rbindlist(sel_all); go <- rbindlist(go_all); gs <- rbindlist(go_simple)
fwrite(sel, file.path(OUT, paste0(STUDY, "_frequent_predictors.csv")))
fwrite(go, file.path(OUT, paste0(STUDY, "_go_terms.csv")))
fwrite(gs, file.path(OUT, paste0(STUDY, "_go_terms_simplified.csv")))
print(gs[order(Context, Version, p.adjust), head(.SD, 5), by = .(Context, Version)][, .(Context, Version, Description, p.adjust = signif(p.adjust, 2))])
message("Done")
