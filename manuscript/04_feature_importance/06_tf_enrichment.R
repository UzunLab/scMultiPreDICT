# Are the top RNA predictors transcription factors, and known regulators of their target? RNA-only random forest SHAP,
# main-analysis populations and cancer samples; top TOP_K predictors per target.
#   TF enrichment       share of TFs among the top predictors (target-predictor pairs) against the share of TFs in the
#                       population's predictor pool; odds ratio per population, its 95% interval and two-sided P from
#                       resampling targets (B_TF resamples; a predictor shared by many targets is not counted as
#                       independent; P = 2 x (1 + resamples on the far side of 1) / (B_TF + 1)), and the
#                       Benjamini-Hochberg FDR across the populations of a study
#   Known regulators    per target, top predictors that are CollecTRI regulators of the target, against the number
#                       expected if TOP_K predictors were drawn at random from the pool (TOP_K x regulators in pool /
#                       pool size); summed per population: observed / expected, and a Poisson test of observed vs
#                       expected (descriptive); per tissue and level, a 95% interval of observed / expected from B_TF
#                       resamples of regulators (each regulator's observed and expected counts over all its targets kept
#                       together)
# TFs: Lambert et al. 2018 human TFs; mouse TFs and mouse CollecTRI pairs through MGI one-to-one mouse-human orthologs.
# Targets: every target of the main-analysis populations whose SHAP is complete (shap_internal_targets in
# figure_utils.R); cancer samples: all modelled targets. Populations with fewer than MIN_TARGETS targets are left out.
# Known regulators are also counted without immediate-early / stress-response genes (IEG), whose co-induction during
# dissociation dominates the count in PBMC and embryo.
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R), one shap_values_raw.rds per
#         population (its predictor pool), TF_RESOURCES (04_feature_importance/01_download_tf_resources.sh)
# Outputs: tables/shap/tf_enrichment_per_context.csv, tf_known_regulators_pooled.csv (observed vs expected summed over
#          the populations of each study), tf_known_regulators_by_tissue.csv, tf_known_regulator_pairs.csv (drawn in
#          Figure 6 by 17_fig6_panels.R), tf_known_regulator_pairs_tumours.csv;
#          figures/main/Figure_8/fig8_known_regulator_pairs_tumours;
#          figures/supplementary/Figure_6/figS_tf_enrichment (Supplementary Figure S22)
# Usage: Rscript 04_feature_importance/06_tf_enrichment.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Top predictors per target, fewest targets per population, resamples, seed, base font size (pt)
TOP_K <- 10
MIN_TARGETS <- 30
B_TF <- 2000
SEED <- 2025
BASE <- 7
# TF resources, SHAP tables (input) and output folders; prefixes of the mouse populations
TF_DIR <- file.path(DATA_ROOT, "TF_RESOURCES")
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
TAB_OUT <- file.path(FIG_ROOT, "tables", "shap")
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
# Display names of the cancer samples
CANCER_LABELS <- c(Squamous_Carcinoma_CA5 = "SCC tumor CA5", Squamous_Carcinoma_CA8 = "SCC tumor CA8",
                   Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                   LUAD_T255 = "LUAD tumor T255", LUAD_T264 = "LUAD tumor T264")

# Human TFs, CollecTRI pairs, and mouse versions through one-to-one orthologs
human_tf <- unique(readLines(file.path(TF_DIR, "humantfs_TF_names_v_1.01.txt")))
collectri <- fread(file.path(TF_DIR, "CollecTRI_regulons.csv"), select = c("source", "target"))
hom <- fread(file.path(TF_DIR, "HOM_MouseHumanSequence.rpt"), select = c("DB Class Key", "Common Organism Name", "Symbol"))
setnames(hom, c("Key", "Organism", "Symbol"))
# Homology groups with exactly one human and one mouse gene; human -> mouse symbol lookup
one2one <- hom[, if (sum(Organism == "human") == 1 && sum(grepl("mouse", Organism)) == 1)
  .(Human = Symbol[Organism == "human"], Mouse = Symbol[grepl("mouse", Organism)]), by = Key]
to_mouse <- setNames(one2one$Mouse, one2one$Human)
# Mouse TFs and mouse CollecTRI pairs (both genes with an ortholog)
mouse_tf <- unique(na.omit(to_mouse[human_tf]))
collectri_mouse <- collectri[, .(source = to_mouse[source], target = to_mouse[target])][!is.na(source) & !is.na(target)]
# TRUE for a mouse population
is_mouse <- function(ctx) any(startsWith(ctx, MOUSE))
# Immediate-early / stress-response genes: co-induced during sample dissociation, so their mutual regulation can
# dominate the known-regulator count; a second count leaves them out (as regulators and as targets)
IEG <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "DUSP1", "NR4A1", "NR4A2", "NR4A3", "ATF3", "IER2",
         "IER3", "KLF2", "KLF4", "KLF6", "ZFP36", "NFKBIA", "HSPA1A", "HSPA1B", "CYR61", "CCN1", "MYC", "BTG2")
is_ieg <- function(g) toupper(g) %in% IEG

# Top TOP_K RNA-only predictors of every target
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Arm == "RNA only" & Rank <= TOP_K]
# Main-analysis populations: shap_internal_targets (as in 04_feature_importance/05_shared_predictors.R); cancer samples: all targets
top <- rbind(top[Study == "Cancer"], merge(top[Study == "Internal"], shap_internal_targets(top[Study == "Internal"]), by = c("Context", "Gene")))
# Predictor pool of a context: the RNA features of one of its SHAP results
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
pool_of <- function(study, ctx) {
  # First SHAP file of the population (main analysis or either cancer run); its feature names
  f <- if (study == "Internal") Sys.glob(file.path(T1000, "scRNA_only/results/shap_analysis", ctx, "pca/k20/hvg1000/RandomForest/HVG/*/shap_values_raw.rds"))[1]
       else Sys.glob(file.path(RESULTS_ROOT, c(".", "CANCER_REST_TARGETS_2026-11-07"), "scRNA_only/results/shap_analysis", ctx,
                               "pca/k20/all_expr_det10pct/RandomForest/Cancer_targets/*/shap_values_raw.rds"))[1]
  readRDS(f)$feature_names
}

set.seed(SEED)
# Per-population regulator pairs, filled inside the loop below
reg_pairs <- list()
res <- rbindlist(lapply(split(top, by = c("Study", "Context")), function(d) {
  # Skip populations with too few targets; species-matched TF list and CollecTRI pairs
  if (uniqueN(d$Gene) < MIN_TARGETS) return(NULL)
  ctx <- d$Context[1]; mouse <- is_mouse(ctx)
  tfs <- if (mouse) mouse_tf else human_tf
  pairs <- if (mouse) collectri_mouse else collectri
  # Predictor pool: the population's RNA features plus any top predictor
  pool <- unique(c(pool_of(d$Study[1], ctx), d$Feature))
  # TF enrichment among top predictors (pairs) vs the pool: odds ratio of the two TF shares
  top_tf <- sum(d$Feature %in% tfs); top_n <- nrow(d)
  pool_tf <- sum(pool %in% tfs); pool_n <- length(pool)
  odds <- function(s) s / (1 - s)
  or_of <- function(tf, n) odds(sum(tf) / sum(n)) / odds(pool_tf / pool_n)
  # Interval and P from resampling targets (each target keeps its own top predictors)
  per_t <- d[, .(TF = sum(Feature %in% tfs), N = .N), by = Gene]
  # Odds ratio per resample; estimate, percentile interval and two-sided P against 1
  b <- replicate(B_TF, { i <- sample(nrow(per_t), replace = TRUE); or_of(per_t$TF[i], per_t$N[i]) })
  ft <- list(estimate = or_of(per_t$TF, per_t$N), conf.int = quantile(b, c(0.025, 0.975), names = FALSE),
             p.value = min(1, 2 * (1 + min(sum(b <= 1), sum(b >= 1))) / (B_TF + 1)))
  # Known regulators: observed and expected per target (target excluded from its own pool)
  kr <- d[, {
    # Regulators of the target; pool without the target; regulators without IEGs (none if the target is an IEG)
    regs <- pairs[target == Gene[1], unique(source)]
    p <- setdiff(pool, Gene[1])
    regs_n <- if (is_ieg(Gene[1])) character(0) else regs[!is_ieg(regs)]
    .(Observed = sum(Feature %in% regs), Expected = .N * sum(p %in% regs) / length(p),
      Observed_noIEG = sum(Feature %in% regs_n), Expected_noIEG = .N * sum(p %in% regs_n) / length(p))
  }, by = Gene]
  # Poisson test of the summed observed vs expected (none if nothing is expected)
  pt <- if (sum(kr$Expected) > 0) poisson.test(sum(kr$Observed), sum(kr$Expected)) else NULL
  # The same counts per target and regulator (regulators in the target's pool), for the intervals over regulators
  reg_pairs[[ctx]] <<- d[, {
    p <- setdiff(pool, Gene[1])
    regs <- intersect(pairs[target == Gene[1], unique(source)], p)
    if (length(regs)) .(Regulator = regs, Observed = as.numeric(regs %in% Feature), Expected = .N / length(p),
                        IEG = is_ieg(Gene[1]) | is_ieg(regs))
  }, by = Gene][, `:=`(Study = d$Study[1], Context = ctx)]
  # One row per population: TF shares and odds ratio, known-regulator counts (with and without IEGs)
  data.table(Study = d$Study[1], Context = ctx, Species = ifelse(mouse, "mouse", "human"), Targets = uniqueN(d$Gene),
             TF_share_top = 100 * top_tf / top_n, TF_share_pool = 100 * pool_tf / pool_n,
             TF_OR = unname(ft$estimate), TF_OR_lo = ft$conf.int[1], TF_OR_hi = ft$conf.int[2], TF_p = ft$p.value,
             Known_reg_observed = sum(kr$Observed), Known_reg_expected = sum(kr$Expected),
             Known_reg_ratio = sum(kr$Observed) / sum(kr$Expected),
             Known_reg_p = if (is.null(pt)) NA_real_ else pt$p.value,
             Targets_with_regulators_in_pool = sum(kr$Expected > 0),
             Known_reg_observed_noIEG = sum(kr$Observed_noIEG), Known_reg_expected_noIEG = sum(kr$Expected_noIEG))
}))
# BH across the populations of a study; table saved; enriched populations per study in the log
res[, TF_FDR := p.adjust(TF_p, method = "BH"), by = Study]
fwrite(res, file.path(TAB_OUT, "tf_enrichment_per_context.csv"))
print(res[, .(Contexts = .N, Enriched_FDR = sum(TF_OR > 1 & TF_FDR < 0.05), Max_OR = max(TF_OR)), by = Study])
# Known regulators pooled over the contexts of each study (per-context counts are small)
pooled <- res[, .(Contexts = .N, Observed = sum(Known_reg_observed), Expected = sum(Known_reg_expected),
                   Observed_noIEG = sum(Known_reg_observed_noIEG), Expected_noIEG = sum(Known_reg_expected_noIEG)), by = Study][
  , `:=`(Ratio = Observed / Expected, P = mapply(function(o, e) poisson.test(o, e)$p.value, Observed, Expected),
         Ratio_noIEG = Observed_noIEG / Expected_noIEG,
         P_noIEG = mapply(function(o, e) poisson.test(o, e)$p.value, Observed_noIEG, Expected_noIEG))]
fwrite(pooled, file.path(TAB_OUT, "tf_known_regulators_pooled.csv"))
print(pooled)

# Known regulators per tissue and level (whole tissue; its cell types pooled) and over all internal contexts:
# observed / expected with a 95% interval from resampling regulators (B_TF resamples; mouse and human symbols matched
# ignoring case)
# Internal population rows with tissue and level
kr_ctx <- as_tibble(res) %>% dplyr::filter(Study == "Internal") %>%
  left_join(INTERNAL_CONTEXTS %>% dplyr::select(Context = Dataset, Tissue, Level), by = "Context") %>%
  mutate(Level = factor(ifelse(Level == "Tissue", "Whole tissue", "Cell types"), levels = c("Whole tissue", "Cell types")))
# Interval of observed / expected from resampling regulators, per tissue and level and over all internal contexts
rp <- merge(rbindlist(reg_pairs)[Study == "Internal"],
            as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue),
                                                 Level = ifelse(Level == "Tissue", "Whole tissue", "Cell types"))], by = "Context")
rp[, Reg_key := toupper(Regulator)]
# Per regulator: summed observed and expected; regulators resampled, ratio of sums; 95% interval
ci_of <- function(x) {
  r <- x[, .(o = sum(Observed), e = sum(Expected)), by = Reg_key]
  b <- replicate(B_TF, { i <- sample(nrow(r), replace = TRUE); sum(r$o[i]) / sum(r$e[i]) })
  quantile(b, c(0.025, 0.975), names = FALSE)
}
# Intervals per tissue and level and over all internal populations, for both versions
reg_ci <- rbindlist(lapply(c("All pairs", "Without immediate-early genes"), function(v) {
  y <- if (v == "All pairs") rp else rp[IEG == FALSE]
  rbind(y[, { ci <- ci_of(.SD); .(Lo = ci[1], Hi = ci[2]) }, by = .(Tissue, Level)],
        y[, { ci <- ci_of(.SD); .(Lo = ci[1], Hi = ci[2]) }, by = Level][, Tissue := "All internal"], use.names = TRUE)[, Version := v]
}))
reg_ci <- as.data.frame(reg_ci) %>% mutate(Level = factor(Level, levels = c("Whole tissue", "Cell types")))
# Two versions: all pairs, and without immediate-early genes (IEG)
kr_sum <-function(x, o, e) bind_rows(x %>% group_by(Tissue, Level) %>% summarise(Observed = sum(.data[[o]]), Expected = sum(.data[[e]]), .groups = "drop"),
                                      x %>% group_by(Level) %>% summarise(Observed = sum(.data[[o]]), Expected = sum(.data[[e]]), .groups = "drop") %>%
                                        mutate(Tissue = "All internal"))
# Summed counts and ratio per tissue and level, with the intervals; table saved
kr_rows <- bind_rows(kr_sum(kr_ctx, "Known_reg_observed", "Known_reg_expected") %>% mutate(Version = "All pairs"),
                     kr_sum(kr_ctx, "Known_reg_observed_noIEG", "Known_reg_expected_noIEG") %>% mutate(Version = "Without immediate-early genes")) %>%
  mutate(Ratio = Observed / Expected, Tissue = as.character(Tissue)) %>%
  left_join(reg_ci, by = c("Tissue", "Level", "Version")) %>%
  mutate(Tissue = factor(as.character(Tissue), levels = rev(c(levels(INTERNAL_CONTEXTS$Tissue), "All internal"))))
write.csv(kr_rows, file.path(TAB_OUT, "tf_known_regulators_by_tissue.csv"), row.names = FALSE)
print(kr_rows)

# The known regulator - target pairs found among the top predictors (internal contexts), with the regulator's rank and
# share of the target's importance (table; Figure 6 panel drawn by 04_feature_importance/17_fig6_panels.R)
kr_pairs <- rbindlist(lapply(split(top[Study == "Internal"], by = "Context"), function(d) {
  # Top predictor - target pairs that are species-matched CollecTRI pairs
  ctx <- d$Context[1]
  pr <- unique(if (is_mouse(ctx)) collectri_mouse else collectri)
  merge(d, pr, by.x = c("Feature", "Gene"), by.y = c("source", "target"))[, .(Context = ctx, Target = Gene, Regulator = Feature, Rank, Share)]
}))
# Tissue, level and label added; table saved
kr_pairs <- merge(kr_pairs, as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level, Label)], by = "Context")
fwrite(kr_pairs[order(Tissue, Level, -Share)], file.path(TAB_OUT, "tf_known_regulator_pairs.csv"))

# Figure 8: known regulator - target pairs among the top predictors of the tumour samples (same rule; the normal samples
# have none); header: number of pairs in the tumour
TUMOURS <- c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8", "LUAD_T255", "LUAD_T264")
# Top predictor - target pairs of each tumor that are CollecTRI pairs; table saved
ca_pairs <- rbindlist(lapply(TUMOURS, function(ctx) {
  merge(top[Study == "Cancer" & Context == ctx], unique(collectri), by.x = c("Feature", "Gene"), by.y = c("source", "target"))[
    , .(Context = ctx, Target = Gene, Regulator = Feature, Rank, Share)]
}))
fwrite(ca_pairs[order(Context, Rank)], file.path(TAB_OUT, "tf_known_regulator_pairs_tumours.csv"))
# Facet header per tumor; pair label "regulator → target"; y key ordered by tumor then rank
hdr <- res[Context %in% TUMOURS, .(Context, Head = sprintf("%s  (%d %s)", CANCER_LABELS[Context], Known_reg_observed, ifelse(Known_reg_observed == 1, "pair", "pairs")))]
ca_pairs <- merge(ca_pairs, hdr, by = "Context")
ca_pairs[, `:=`(Head = factor(Head, levels = hdr[match(TUMOURS, Context), Head]), Pair = sprintf("%s → %s", Regulator, Target))]
ca_pairs[, Key := factor(paste(Head, Pair, sep = "|"), levels = rev(unique(paste(Head, Pair, sep = "|")[order(Head, Rank)])))]
# Dot per pair at its rank, size = share of importance; one stacked facet per tumor; saved 65 x 75 mm
save_panel_to(ggplot(ca_pairs, aes(Rank, Key)) +
                geom_point(aes(size = 100 * Share), colour = "#542788") +
                scale_size_continuous(range = c(1, 3), name = "Share of the target's\nimportance (%)") +
                scale_x_continuous(breaks = c(1, 5, 10), expand = c(0, 0)) +
                coord_cartesian(xlim = c(0.5, TOP_K + 0.5)) +
                scale_y_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) +
                ggforce::facet_col(~ Head, scales = "free_y", space = "free") +
                labs(x = sprintf("Rank among top %d predictors", TOP_K), y = NULL) +
                guides(size = guide_legend(title.position = "top")) +
                theme_template(8) + theme(legend.position = "top", axis.text = element_text(colour = "black"),
                                             axis.text.y = element_text(face = "italic", size = 7, colour = "black"),
                                             panel.border = element_blank(), axis.line.y = element_blank(),
                                             panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
                                             strip.background = element_rect(fill = "grey94", colour = NA),
                                             strip.text = element_text(face = "bold", hjust = 0, size = 7, colour = "black"),
                                             plot.title = element_text(face = "bold", size = BASE + 1), panel.spacing.y = unit(1, "mm"),
                                             plot.title.position = "plot", plot.caption.position = "plot",
                                             plot.caption = element_text(size = 7, hjust = 0, colour = "black")),
              file.path(FIG_ROOT, "figures", "main", "Figure_8"), "fig8_known_regulator_pairs_tumours", 65, 75)
print(ca_pairs[, .(Head, Pair, Rank, Share = round(100 * Share, 2))])

# Supplementary Figure S22: TF odds ratio (top predictors vs pool) per population with its 95% interval, log scale
# Row group, display name and colour per population; rows sorted by odds ratio within each group
d <- as_tibble(res) %>% left_join(INTERNAL_CONTEXTS %>% dplyr::select(Context = Dataset, Tissue, Level, Label), by = "Context") %>%
  mutate(Group = factor(ifelse(Study == "Cancer", "Cancer samples", ifelse(Level == "Tissue", "Whole tissues", "Cell types")),
                        levels = c("Whole tissues", "Cell types", "Cancer samples")),
         Name = ifelse(Study == "Cancer", CANCER_LABELS[Context], ifelse(Level == "Tissue", as.character(Tissue), paste0(Tissue, ": ", Label))),
         Colour = ifelse(Study == "Cancer", "Cancer", as.character(Tissue))) %>%
  arrange(Group, desc(TF_OR)) %>% mutate(Name = factor(Name, levels = rev(unique(Name))))
# Forest plot: odds ratio with interval per population, tissue colours, line at 1
panel <- function(x) {
  ggplot(x, aes(y = Name)) + geom_vline(xintercept = 1, colour = INK_MUTED, linewidth = 0.3) +
    geom_errorbarh(aes(xmin = TF_OR_lo, xmax = TF_OR_hi, colour = Colour), height = 0, linewidth = 0.4) +
    geom_point(aes(x = TF_OR, colour = Colour), size = 1.8) +
    scale_colour_manual(values = c(INTERNAL_TISSUE_COLOURS, Cancer = "#525252"), guide = "none") +
    scale_x_log10() + facet_grid(Group ~ ., scales = "free_y", space = "free_y", drop = TRUE) +
    labs(x = sprintf("Odds ratio: TFs among the top %d predictors\nvs among all predictors (log scale)", TOP_K),
         y = NULL, title = "TFs among top predictors (RNA only)") +
    theme_template(BASE) + theme(strip.text.y = element_text(angle = 0, face = "bold"),
                                 plot.title = element_text(face = "bold", size = BASE + 1))
}
# Main-analysis populations only; saved 110 x 120 mm
save_panel_to(panel(d %>% dplyr::filter(Study == "Internal") %>% droplevels()), supp_dir(6), "figS_tf_enrichment", 110, 120)
message("Done")
