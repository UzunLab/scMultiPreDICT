# GO enrichment of the predictors that recur among the targets' top RNA predictors (RNA-only random forest SHAP).
# Per context: frequency of each predictor = targets that have it among their TOP_K predictors; the N_TOP most frequent
# predictors (ties at the cut-off kept) are tested for GO Biological Process over-representation (clusterProfiler
# enrichGO, Benjamini-Hochberg) against the context's own predictor pool as background.
# Two versions: all predictors, and without ribosomal protein (RPL/RPS/RPLP) and mitochondrial (MT-) genes, which recur
# because of shared translation and cell-quality signals.
# Terms: FDR < FDR_MAX, gene-set size MIN_GS-MAX_GS; redundant terms merged with simplify() (semantic similarity 0.7).
# Studies: cancer (all modelled targets) or internal (targets set by SHAP_TARGETS in figure_utils.R: the 500 random
# targets of the second SHAP round (retired), or all targets of complete populations (default)).
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R), shap_genes_v2/shap_gene_sets_v2.csv (04_feature_importance/04_shap_gene_sets.R),
#         one shap_values_raw.rds per context (its predictor pool)
# Outputs: tables/shap/go_frequent_predictors/<study>_frequent_predictors.csv (every context's selected predictors),
#          <study>_go_terms.csv (every tested term), <study>_go_terms_simplified.csv;
#          figures/supplementary/figS_go_frequent_predictors_<study>[_noRP].pdf/png
# Usage: Rscript 04_feature_importance/08_go_frequent_predictors.R <cancer|internal>

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(clusterProfiler); library(org.Hs.eg.db); library(org.Mm.eg.db) })

STUDY <- match.arg(commandArgs(TRUE)[1], c("cancer", "internal"))
TOP_K <- 20
N_TOP <- 100
FDR_MAX <- 0.05
MIN_GS <- 10
MAX_GS <- 500
N_SHOW <- 8
BASE <- 7
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
# Outputs below SHAP_OUT_ROOT (FIG_ROOT, or random500/ when SHAP_TARGETS=random500)
OUT <- file.path(SHAP_OUT_ROOT, "tables", "shap", "go_frequent_predictors")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in file.path(OUT, paste0(STUDY, c("_frequent_predictors.csv", "_go_terms.csv", "_go_terms_simplified.csv")))) {
  if (file.exists(f)) stop(f, " exists; move it before rerunning")
}
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
CANCER_ROOTS <- file.path(RESULTS_ROOT, c(".", "CANCER_REST_TARGETS_2026-11-07"))
CANCER_LABELS <- c(Squamous_Carcinoma_CA5 = "SCC tumour CA5", Squamous_Carcinoma_CA8 = "SCC tumour CA8",
                   Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                   LUAD_T255 = "LUAD tumour T255", LUAD_T264 = "LUAD tumour T264")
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

top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == ifelse(STUDY == "cancer", "Cancer", "Internal") &
                                                                Arm == "RNA only" & Rank <= TOP_K]
# Internal targets: the targets of SHAP_TARGETS (shap_internal_targets in figure_utils.R), as in 04_feature_importance/05_shared_predictors.R and 04_feature_importance/07_collectri_roc.R
if (STUDY == "internal") top <- merge(top, shap_internal_targets(top), by = c("Context", "Gene"))
contexts <- if (STUDY == "cancer") intersect(names(CANCER_LABELS), unique(top$Context)) else intersect(INTERNAL_CONTEXTS$Dataset, unique(top$Context))

# Frequency of every predictor, the N_TOP most frequent (ties kept), and GO over-representation against the pool
sel_all <- list(); go_all <- list(); go_simple <- list()
for (ctx in contexts) {
  d <- top[Context == ctx]
  n_targets <- uniqueN(d$Gene)
  pool <- unique(pool_of(ctx))
  org <- if (is_mouse(ctx)) org.Mm.eg.db else org.Hs.eg.db
  for (version in c("All predictors", "Without RP and MT genes")) {
    keep_pool <- if (version == "All predictors") pool else pool[!is_rp_mt(pool)]
    f <- d[Feature %in% keep_pool, .(Targets = uniqueN(Gene)), by = .(Predictor = Feature)][order(-Targets)]
    cut <- f$Targets[min(N_TOP, nrow(f))]
    s <- f[Targets >= cut][, `:=`(Context = ctx, Version = version, N_targets = n_targets, Frequency = 100 * Targets / n_targets)]
    sel_all[[paste(ctx, version)]] <- s
    ego <- enrichGO(s$Predictor, OrgDb = org, keyType = "SYMBOL", ont = "BP", universe = keep_pool,
                    pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = MIN_GS, maxGSSize = MAX_GS)
    if (is.null(ego) || !nrow(ego@result)) next
    r <- as.data.table(ego@result)[, `:=`(Context = ctx, Version = version, Selected = nrow(s), Pool = length(keep_pool))]
    go_all[[paste(ctx, version)]] <- r
    if (any(r$p.adjust < FDR_MAX)) {
      ego@result <- ego@result[ego@result$p.adjust < FDR_MAX, ]
      go_simple[[paste(ctx, version)]] <- as.data.table(simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)@result)[
        , `:=`(Context = ctx, Version = version)]
    }
    message(sprintf("%s | %s: %d predictors (in >= %d of %d targets), %d terms FDR < %.2f", ctx, version, nrow(s), cut,
                    n_targets, sum(r$p.adjust < FDR_MAX), FDR_MAX))
  }
}
sel <- rbindlist(sel_all); go <- rbindlist(go_all); gs <- rbindlist(go_simple)
fwrite(sel, file.path(OUT, paste0(STUDY, "_frequent_predictors.csv")))
fwrite(go, file.path(OUT, paste0(STUDY, "_go_terms.csv")))
fwrite(gs, file.path(OUT, paste0(STUDY, "_go_terms_simplified.csv")))

# Figure per version (cancer only; the internal figure is the grid of 04_feature_importance/10_figS_go_grid.R): the N_SHOW
# strongest simplified terms per context, fold enrichment (x) and FDR (point size)
label_of <- function(ctx) if (STUDY == "cancer") CANCER_LABELS[ctx] else
  as.character(INTERNAL_CONTEXTS$Label[match(ctx, INTERNAL_CONTEXTS$Dataset)])
for (version in if (STUDY == "cancer") unique(gs$Version) else character(0)) {
  p <- gs[Version == version][order(p.adjust), head(.SD, N_SHOW), by = Context]
  if (!nrow(p)) next
  p[, `:=`(Fold = vapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]), 0) /
                  vapply(strsplit(BgRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]), 0),
           Sample = factor(vapply(Context, label_of, ""), levels = unique(vapply(contexts, label_of, ""))))]
  p[, Key := factor(paste(Sample, Description, sep = "|"), levels = rev(unique(paste(Sample, Description, sep = "|")[order(Sample, p.adjust)])))]
  suffix <- if (version == "All predictors") "" else "_noRP"
  save_panel_to(ggplot(p, aes(Fold, Key, size = -log10(p.adjust))) + geom_point(colour = "#542788") +
                  scale_y_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) +
                  scale_size_continuous(range = c(1, 3.5), name = "-log10 FDR") +
                  facet_wrap(~ Sample, scales = "free_y", ncol = 2) +
                  labs(x = "Fold enrichment", y = NULL,
                       title = sprintf("GO biological processes of recurring top predictors (%s)", tolower(version)),
                       caption = sprintf("%d most frequent predictors among the targets' top %d (RNA only); background: the sample's predictor pool",
                                         N_TOP, TOP_K)) +
                  theme_template(BASE) + theme(plot.title = element_text(face = "bold", size = BASE + 1)),
                supp_dir(if (STUDY == "cancer") 8 else 6, SHAP_OUT_ROOT), paste0("figS_go_frequent_predictors_", STUDY, suffix),
                180, 40 + 14 * ceiling(length(unique(p$Context)) / 2) * N_SHOW / 4)
}
print(gs[order(Context, Version, p.adjust), head(.SD, 5), by = .(Context, Version)][, .(Context, Version, Description, p.adjust = signif(p.adjust, 2))])
message("Done")
