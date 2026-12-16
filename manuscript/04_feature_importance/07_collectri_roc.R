# Do the SHAP rankings recover known regulators? ROC and precision-recall of the RNA-only random forest SHAP ranking
# against CollecTRI regulator -> target pairs.
#   Score     per target, every predictor ranked by mean |SHAP| (rank 1 = largest); score = 1 - (rank - 1) / (N - 1), so
#             the top predictor scores 1 and the last 0 whatever the pool size N
#   Candidates  predictors that are CollecTRI regulators of any gene (other predictors are left out)
#   Positive  the predictor is a CollecTRI regulator of that target; mouse samples through one-to-one orthologs (as 04_feature_importance/06_tf_enrichment.R)
#   Curves    all candidate target-predictor pairs of a context pooled; AUROC (Mann-Whitney, ties averaged) and AUPRC
#             (average precision), with the AUPRC of a random ranking (share of positives) as baseline; the AUROC and AUPRC
#             panel shows both relative to a random ranking (AUROC / 0.5, AUPRC / share of positives)
# Targets: internal contexts set by SHAP_TARGETS (figure_utils.R; as 04_feature_importance/05_shared_predictors.R, 04_feature_importance/06_tf_enrichment.R): the 500 random targets of the second
# SHAP round (retired), or all targets of the populations whose SHAP is complete (default);
# cancer samples, all targets.
# Inputs: shap_values_raw.rds of every target (as 04_feature_importance/02_shap_collect.R), TF_RESOURCES (04_feature_importance/01_download_tf_resources.sh),
#         tables/targets1000_preliminary/shap_genes_v2/shap_gene_sets_v2.csv (04_feature_importance/04_shap_gene_sets.R)
# Outputs: tables/shap/collectri_roc/collectri_roc_auc_per_context.csv, collectri_roc_curves.csv.gz,
#          collectri_roc_pairs.csv.gz (every scored pair);
#          figures/supplementary/figS_collectri_roc_internal, figS_collectri_roc_cancer, figS_collectri_roc_auc .pdf/png;
#          figures/main/Figure_6/fig6_regulator_recovery .pdf/png (same plot as figS_collectri_roc_auc)
# Usage: Rscript 04_feature_importance/07_collectri_roc.R [n_cores] [context]
#        (a context runs that context only and writes to $ROC_OUT, which is then required)
#        SHAP_TARGETS=all for all targets; ROC_OUT=<dir> writes there instead of SHAP_OUT_ROOT

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(parallel); library(patchwork) })

ARGS <- commandArgs(TRUE)
N_CORES <- as.integer(c(ARGS, 4)[1])
ONLY <- if (length(ARGS) >= 2) ARGS[2] else NA_character_
# Output root: ROC_OUT when set (test runs), else SHAP_OUT_ROOT; a single-context run needs ROC_OUT
OUT_BASE <- Sys.getenv("ROC_OUT", unset = if (is.na(ONLY)) SHAP_OUT_ROOT else NA)
if (is.na(OUT_BASE)) stop("a single-context run needs ROC_OUT")
TAB_OUT <- file.path(OUT_BASE, "tables", "shap", "collectri_roc")
FIG_OUT <- supp_dir(6, OUT_BASE)
FIG_OUT_CANCER <- supp_dir(8, OUT_BASE)
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)
BASE <- 7
TF_DIR <- file.path(DATA_ROOT, "TF_RESOURCES")
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
CANCER_ROOTS <- file.path(RESULTS_ROOT, c(".", "CANCER_REST_TARGETS_2026-11-07"))
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
CANCER_LABELS <- c(Squamous_Carcinoma_CA5 = "SCC tumour CA5", Squamous_Carcinoma_CA8 = "SCC tumour CA8",
                   Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                   LUAD_T255 = "LUAD tumour T255", LUAD_T264 = "LUAD tumour T264")
CANCER_COLOURS <- setNames(c("#542788", "#8073ac", "#b35806", "#f1a340", "#2166ac", "#92c5de"), CANCER_LABELS)

# CollecTRI pairs, human and mouse (one-to-one orthologs, as 04_feature_importance/06_tf_enrichment.R)
collectri <- unique(fread(file.path(TF_DIR, "CollecTRI_regulons.csv"), select = c("source", "target")))
hom <- fread(file.path(TF_DIR, "HOM_MouseHumanSequence.rpt"), select = c("DB Class Key", "Common Organism Name", "Symbol"))
setnames(hom, c("Key", "Organism", "Symbol"))
one2one <- hom[, if (sum(Organism == "human") == 1 && sum(grepl("mouse", Organism)) == 1)
  .(Human = Symbol[Organism == "human"], Mouse = Symbol[grepl("mouse", Organism)]), by = Key]
to_mouse <- setNames(one2one$Mouse, one2one$Human)
collectri_mouse <- unique(collectri[, .(source = to_mouse[source], target = to_mouse[target])][!is.na(source) & !is.na(target)])
PAIRS <- list(human = collectri, mouse = collectri_mouse)
species_of <- function(ctx) if (any(startsWith(ctx, MOUSE))) "mouse" else "human"

# SHAP result files: RNA-only random forest; internal: the 500 random targets; cancer: all targets
files <- rbindlist(c(
  lapply(INTERNAL_CONTEXTS$Dataset, function(ctx) {
    f <- Sys.glob(file.path(T1000, "scRNA_only/results/shap_analysis", ctx, "pca/k20/hvg1000/RandomForest/HVG/*/shap_values_raw.rds"))
    if (length(f)) data.table(Study = "Internal", Context = ctx, Gene = basename(dirname(f)), File = f)
  }),
  lapply(names(CANCER_LABELS), function(s) {
    f <- Sys.glob(file.path(CANCER_ROOTS, "scRNA_only/results/shap_analysis", s, "pca/k20/all_expr_det10pct/RandomForest/Cancer_targets/*/shap_values_raw.rds"))
    if (length(f)) data.table(Study = "Cancer", Context = s, Gene = basename(dirname(f)), File = f)
  })))
files <- unique(files, by = c("Study", "Context", "Gene"))
files <- rbind(files[Study == "Cancer"], merge(files[Study == "Internal"], shap_internal_targets(files[Study == "Internal"]), by = c("Context", "Gene")))
if (!is.na(ONLY)) files <- files[Context == ONLY]
message(nrow(files), " targets in ", uniqueN(files$Context), " contexts")

# Scored candidate pairs of one target
score_one <- function(i) {
  j <- files[i]
  x <- tryCatch(readRDS(j$File), error = function(e) NULL)
  if (is.null(x) || is.null(x$mean_abs_shap)) return(NULL)
  d <- data.table(Predictor = x$feature_names, SHAP = as.numeric(x$mean_abs_shap))[Predictor != j$Gene]
  d[, Rank := frank(-SHAP, ties.method = "average")]
  d[, Score := 1 - (Rank - 1) / (.N - 1)]
  pr <- PAIRS[[species_of(j$Context)]]
  d <- d[Predictor %in% pr$source]
  d[, Known := Predictor %in% pr[target == j$Gene, source]]
  cbind(j[, .(Study, Context, Target = Gene)], d[, .(Predictor, Rank, Score, Known)])
}
pairs <- rbindlist(mclapply(seq_len(nrow(files)), score_one, mc.cores = N_CORES))

# ROC and precision-recall over pooled pairs; one curve point per distinct score
curve_of <- function(score, known) {
  o <- order(-score); s <- score[o]; y <- known[o]
  last <- c(s[-1] != s[-length(s)], TRUE)
  tp <- cumsum(y)[last]; fp <- cumsum(!y)[last]
  P <- sum(y); N <- sum(!y)
  data.table(FPR = c(0, fp / N), TPR = c(0, tp / P), Precision = c(1, tp / (tp + fp)))
}
auc_of <- function(score, known) {
  P <- sum(known); N <- sum(!known)
  c(AUROC = (sum(frank(score, ties.method = "average")[known]) - P * (P + 1) / 2) / (P * N),
    AUPRC = { cv <- curve_of(score, known); sum(diff(cv$TPR) * cv$Precision[-1]) },
    Baseline = P / (P + N))
}
ctx_info <- rbind(as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue),
                                                       Level = ifelse(Level == "Tissue", "Whole tissues", "Cell types"), Label)],
                  data.table(Context = names(CANCER_LABELS), Tissue = "Cancer", Level = "Cancer samples", Label = CANCER_LABELS))
auc <- pairs[, c(.(Targets = uniqueN(Target), Targets_with_known = uniqueN(Target[Known]), Candidate_pairs = .N,
                   Positives = sum(Known)), as.list(auc_of(Score, Known))), by = .(Study, Context)]
auc <- merge(ctx_info, auc, by = "Context")[, AUPRC_over_baseline := AUPRC / Baseline][order(Study, Level, Tissue, Context)]
curves <- pairs[, curve_of(Score, Known), by = .(Study, Context)]
curves <- merge(ctx_info, curves, by = "Context")
fwrite(auc, file.path(TAB_OUT, "collectri_roc_auc_per_context.csv"))
fwrite(curves, file.path(TAB_OUT, "collectri_roc_curves.csv.gz"))
fwrite(pairs, file.path(TAB_OUT, "collectri_roc_pairs.csv.gz"))
print(auc[, .(Context, Targets, Targets_with_known, Candidate_pairs, Positives, AUROC = round(AUROC, 3),
              AUPRC = round(AUPRC, 4), Baseline = round(Baseline, 4), Ratio = round(AUPRC_over_baseline, 2))])

# Figures: ROC (top) and precision-recall (bottom); whole tissues and cell types in separate columns; dashed: random
roc_pr_plot <- function(cv, ab, colour_by, colours, title) {
  cv <- copy(cv)[, Group := factor(get(colour_by), levels = names(colours))]
  ab <- copy(ab)[, Group := factor(get(colour_by), levels = names(colours))]
  th <- theme_template(BASE) + theme(legend.position = "top", plot.title = element_text(face = "bold", size = BASE + 1))
  roc <- ggplot(cv, aes(FPR, TPR, group = Context, colour = Group)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") + geom_line(linewidth = 0.4) +
    scale_colour_manual(values = colours, name = NULL, drop = TRUE) + facet_wrap(~ Level, nrow = 1) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "False positive rate", y = "True positive rate", title = title) + th
  # Precision relative to a random ranking (share of known pairs); the recall-0 start point is left out
  pv <- merge(cv[TPR > 0], ab[, .(Context, Baseline)], by = "Context")
  pr <- ggplot(pv, aes(TPR, Precision / Baseline, group = Context, colour = Group)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
    geom_line(linewidth = 0.4) + scale_colour_manual(values = colours, name = NULL, drop = TRUE) +
    facet_wrap(~ Level, nrow = 1) + scale_y_log10() +
    labs(x = "Recall", y = "Precision / random (log scale)",
         caption = "Dashed: random ranking (ROC: diagonal; precision: share of known pairs)") +
    th + theme(legend.position = "none")
  roc / pr
}
if (nrow(curves[Study == "Internal"])) {
  cv <- curves[Study == "Internal"][, Level := factor(Level, levels = c("Whole tissues", "Cell types"))]
  save_panel_to(roc_pr_plot(cv, auc[Study == "Internal"], "Tissue", INTERNAL_TISSUE_COLOURS,
                            "SHAP ranking vs CollecTRI regulators (RNA only, random forest)"),
                FIG_OUT, "figS_collectri_roc_internal", 150, 150)
}
if (nrow(curves[Study == "Cancer"])) {
  save_panel_to(roc_pr_plot(curves[Study == "Cancer"], auc[Study == "Cancer"], "Label", CANCER_COLOURS,
                            "SHAP ranking vs CollecTRI regulators, cancer samples (RNA only, random forest)"),
                FIG_OUT_CANCER, "figS_collectri_roc_cancer", 110, 150)
}
# AUROC and AUPRC relative to a random ranking per internal population (cancer samples are in figS_collectri_roc_cancer)
ab <- melt(auc[Study == "Internal", .(Context, Label, Tissue, Level, `AUROC / random` = AUROC / 0.5, `AUPRC / random` = AUPRC_over_baseline)],
           id.vars = c("Context", "Label", "Tissue", "Level"), variable.name = "Measure", value.name = "Value")
ab[, `:=`(Level = factor(sub(" ", "\n", Level), levels = c("Whole\ntissues", "Cell\ntypes")),
          Group = factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS)))]
# Row label: cell types carry their tissue, so same-named cell types of different tissues stay separate rows
ab[, Row := ifelse(Level == "Cell\ntypes", sprintf("%s (%s)", Label, Tissue), as.character(Tissue))]
stopifnot(!anyDuplicated(unique(ab[, .(Context, Row)])$Row))
ref <- data.table(Measure = factor(c("AUROC / random", "AUPRC / random"), levels = levels(ab$Measure)), Ref = c(1, 1))
p_auc <- ggplot(ab, aes(Value, reorder(Row, Value), colour = Group)) +
  geom_vline(data = ref, aes(xintercept = Ref), linetype = "dashed", colour = "grey60") +
  geom_point(size = 1.6) +
  scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, name = NULL, drop = TRUE) +
  facet_grid(Level ~ Measure, scales = "free", space = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_template(BASE) + theme(legend.position = "top", strip.text.y = element_text(angle = 0, face = "bold"))
# Supplement (main Figure 6 panel c: 04_feature_importance/17_fig6_panels.R)
save_panel_to(p_auc, FIG_OUT, "figS_collectri_roc_auc", 150, 120)
message("Done")
