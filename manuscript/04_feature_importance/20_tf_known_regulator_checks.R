# Checks of the two tests of 04_feature_importance/06_tf_enrichment.R that do not test against an explicit null or
# assume independent counts (RNA-only random forest SHAP, top TOP_K predictors per target, same inputs and definitions
# as 06):
#   TF enrichment       permutation null: each target's top predictors drawn at random from the population's predictor
#                       pool (the target itself left out; hypergeometric TF count per target), B resamples; two-sided P
#                       from |log odds ratio|, Benjamini-Hochberg FDR across the populations of a study; compared with
#                       06's bootstrap P and FDR (tf_enrichment_per_context.csv)
#   Known regulators    observed / expected CollecTRI regulators among the top predictors (as 06), all pairs and without
#                       immediate-early genes, per scope (each study; main-analysis whole tissues; cell types); 95%
#                       intervals from B resamples of target genes (within each population) and, separately, of
#                       regulators (each regulator's observed and expected counts over all targets kept together; mouse
#                       and human symbols matched ignoring case); the Poisson P of 06 for comparison
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R), tables/shap/tf_enrichment_per_context.csv
#         (04_feature_importance/06_tf_enrichment.R), one shap_values_raw.rds per population (its predictor pool), TF_RESOURCES
#         (04_feature_importance/01_download_tf_resources.sh)
# Outputs: tables/shap/validation/ (or $VALIDATION_OUT): tf_enrichment_permutation.csv, known_regulators_resampling.csv
# Usage: Rscript 04_feature_importance/20_tf_known_regulator_checks.R [B] [population]
#        (B default 2000; a single population needs VALIDATION_OUT)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Resamples and optional single population from the arguments
args <- commandArgs(TRUE)
B <- if (length(args) >= 1) as.integer(args[1]) else 2000L
ONLY <- if (length(args) >= 2) args[2] else NA_character_
# Top predictors per target, fewest targets per population, seed (as 06)
TOP_K <- 10
MIN_TARGETS <- 30
SEED <- 2025
# TF resources and SHAP tables; output folder and its two tables (stop if either exists)
TF_DIR <- file.path(DATA_ROOT, "TF_RESOURCES")
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
OUT <- Sys.getenv("VALIDATION_OUT", unset = if (is.na(ONLY)) file.path(SHAP_DIR, "validation") else NA)
if (is.na(OUT)) stop("a single-population run needs VALIDATION_OUT")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUTS <- file.path(OUT, c("tf_enrichment_permutation.csv", "known_regulators_resampling.csv"))
for (f in OUTS) if (file.exists(f)) stop(f, " exists; move it before rerunning")
# Prefixes of the mouse populations
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")

# Human TFs, CollecTRI pairs, and mouse versions through one-to-one orthologs (as 06)
human_tf <- unique(readLines(file.path(TF_DIR, "humantfs_TF_names_v_1.01.txt")))
collectri <- fread(file.path(TF_DIR, "CollecTRI_regulons.csv"), select = c("source", "target"))
hom <- fread(file.path(TF_DIR, "HOM_MouseHumanSequence.rpt"), select = c("DB Class Key", "Common Organism Name", "Symbol"))
setnames(hom, c("Key", "Organism", "Symbol"))
# Homology groups with exactly one human and one mouse gene; human -> mouse symbol lookup
one2one <- hom[, if (sum(Organism == "human") == 1 && sum(grepl("mouse", Organism)) == 1)
  .(Human = Symbol[Organism == "human"], Mouse = Symbol[grepl("mouse", Organism)]), by = Key]
to_mouse <- setNames(one2one$Mouse, one2one$Human)
# Mouse TFs and mouse CollecTRI pairs (both genes with an ortholog); TRUE for a mouse population
mouse_tf <- unique(na.omit(to_mouse[human_tf]))
collectri_mouse <- collectri[, .(source = to_mouse[source], target = to_mouse[target])][!is.na(source) & !is.na(target)]
is_mouse <- function(ctx) any(startsWith(ctx, MOUSE))
# Immediate-early / stress-response genes (as 06)
IEG <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "DUSP1", "NR4A1", "NR4A2", "NR4A3", "ATF3", "IER2",
         "IER3", "KLF2", "KLF4", "KLF6", "ZFP36", "NFKBIA", "HSPA1A", "HSPA1B", "CYR61", "CCN1", "MYC", "BTG2")
is_ieg <- function(g) toupper(g) %in% IEG

# Top TOP_K RNA-only predictors: main-analysis targets with complete SHAP and all cancer targets (as 06)
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Arm == "RNA only" & Rank <= TOP_K]
top <- rbind(top[Study == "Cancer"], merge(top[Study == "Internal"], shap_internal_targets(top[Study == "Internal"]), by = c("Context", "Gene")))
if (!is.na(ONLY)) top <- top[Context == ONLY]
# Predictor pool of a population: the RNA features of one of its SHAP results (as 06)
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
pool_of <- function(study, ctx) {
  f <- if (study == "Internal") Sys.glob(file.path(T1000, "scRNA_only/results/shap_analysis", ctx, "pca/k20/hvg1000/RandomForest/HVG/*/shap_values_raw.rds"))[1]
       else Sys.glob(file.path(RESULTS_ROOT, c(".", "CANCER_REST_TARGETS_2026-11-07"), "scRNA_only/results/shap_analysis", ctx,
                               "pca/k20/all_expr_det10pct/RandomForest/Cancer_targets/*/shap_values_raw.rds"))[1]
  readRDS(f)$feature_names
}
# Odds of a share
odds <- function(s) s / (1 - s)

set.seed(SEED)
# Per-population rows of the two checks, filled inside the loop
tf_rows <- list(); reg_rows <- list()
for (d in split(top, by = c("Study", "Context"))) {
  # Skip populations with too few targets; species-matched TF list and CollecTRI pairs; predictor pool
  if (uniqueN(d$Gene) < MIN_TARGETS) next
  ctx <- d$Context[1]; study <- d$Study[1]; mouse <- is_mouse(ctx)
  message(ctx)
  tfs <- if (mouse) mouse_tf else human_tf
  pairs <- if (mouse) collectri_mouse else collectri
  pool <- unique(c(pool_of(study, ctx), d$Feature))
  pool_tf <- sum(pool %in% tfs); pool_n <- length(pool)
  # Observed odds ratio (as 06)
  per_t <- d[, .(TF = sum(Feature %in% tfs), N = .N), by = Gene]
  or_obs <- odds(sum(per_t$TF) / sum(per_t$N)) / odds(pool_tf / pool_n)
  # Permutation null: each target's N top predictors drawn from the pool without the target (hypergeometric TF count)
  tf_avail <- pool_tf - (per_t$Gene %in% tfs & per_t$Gene %in% pool)
  n_avail <- pool_n - (per_t$Gene %in% pool)
  null_tf <- vapply(seq_len(B), function(b) sum(rhyper(nrow(per_t), tf_avail, n_avail - tf_avail, per_t$N)), numeric(1))
  or_null <- odds(null_tf / sum(per_t$N)) / odds(pool_tf / pool_n)
  p_perm <- (1 + sum(abs(log(or_null)) >= abs(log(or_obs)))) / (B + 1)
  tf_rows[[ctx]] <- data.table(Study = study, Context = ctx, Targets = nrow(per_t), TF_OR = or_obs,
                               Null_OR_lo = quantile(or_null, 0.025, names = FALSE), Null_OR_hi = quantile(or_null, 0.975, names = FALSE),
                               P_permutation = p_perm)
  # Known regulators: one row per target and regulator in its pool; observed if among the top predictors, expected N / pool
  reg_rows[[ctx]] <- d[, {
    p <- setdiff(pool, Gene[1])
    regs <- intersect(pairs[target == Gene[1], unique(source)], p)
    if (length(regs)) .(Regulator = regs, Observed = as.numeric(regs %in% Feature), Expected = .N / length(p),
                        IEG = is_ieg(Gene[1]) | is_ieg(regs))
  }, by = Gene][, `:=`(Study = study, Context = ctx)]
}

# TF enrichment: permutation P and FDR next to 06's bootstrap P and FDR; calls at FDR < 0.05
tf <- rbindlist(tf_rows)
tf[, FDR_permutation := p.adjust(P_permutation, method = "BH"), by = Study]
old <- fread(file.path(SHAP_DIR, "tf_enrichment_per_context.csv"))[, .(Study, Context, TF_OR_06 = TF_OR, P_bootstrap = TF_p, FDR_bootstrap = TF_FDR)]
tf <- merge(tf, old, by = c("Study", "Context"), all.x = TRUE)
call <- function(or, fdr) ifelse(fdr < 0.05, ifelse(or > 1, "enriched", "depleted"), "not significant")
tf[, `:=`(Call_bootstrap = call(TF_OR, FDR_bootstrap), Call_permutation = call(TF_OR, FDR_permutation))]
fwrite(tf, OUTS[1])
print(tf[, .N, by = .(Study, Call_bootstrap, Call_permutation)][order(Study, Call_bootstrap)])

# Known regulators: rows with the analysis level of each main-analysis population; regulator symbols matched ignoring case
reg <- rbindlist(reg_rows)
lv <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Level = ifelse(Level == "Tissue", "Whole tissues", "Cell types"))]
reg <- merge(reg, lv, by = "Context", all.x = TRUE)
reg[, Reg_key := toupper(Regulator)]
# Scopes summarized
scopes <- list(Internal = quote(Study == "Internal"), Cancer = quote(Study == "Cancer"),
               `Internal whole tissues` = quote(Study == "Internal" & Level == "Whole tissues"),
               `Internal cell types` = quote(Study == "Internal" & Level == "Cell types"))
# 95% percentile interval of sum(o) / sum(e) from B resamples of units (targets: within each population)
ratio_ci <- function(o, e, unit) {
  if (unit == "target") {
    u <- data.table(o, e, k = attr(o, "ctx"))
    rs <- replicate(B, { i <- u[, .(i = .I[sample.int(.N, .N, replace = TRUE)]), by = k]$i; sum(u$o[i]) / sum(u$e[i]) })
  } else rs <- replicate(B, { i <- sample(length(o), replace = TRUE); sum(o[i]) / sum(e[i]) })
  quantile(rs, c(0.025, 0.975), names = FALSE)
}
# Per scope and version (all pairs, without IEG): totals, ratio, Poisson P and both intervals
kr <- rbindlist(lapply(names(scopes), function(s) {
  x <- reg[eval(scopes[[s]])]
  if (!nrow(x)) return(NULL)
  rbindlist(lapply(c("All pairs", "Without immediate-early genes"), function(v) {
    y <- if (v == "All pairs") x else x[IEG == FALSE]
    t <- y[, .(o = sum(Observed), e = sum(Expected)), by = .(Context, Gene)]
    r <- y[, .(o = sum(Observed), e = sum(Expected)), by = Reg_key]
    ot <- t$o; attr(ot, "ctx") <- t$Context
    ci_t <- ratio_ci(ot, t$e, "target"); ci_r <- ratio_ci(r$o, r$e, "regulator")
    o <- sum(y$Observed); e <- sum(y$Expected)
    data.table(Scope = s, Version = v, Contexts = uniqueN(y$Context), Targets_with_regulators = nrow(t), Regulators = nrow(r),
               Observed = o, Expected = e, Ratio = o / e, P_poisson = poisson.test(round(o), e)$p.value,
               CI_targets_lo = ci_t[1], CI_targets_hi = ci_t[2], CI_regulators_lo = ci_r[1], CI_regulators_hi = ci_r[2])
  }))
}))
# Table saved and printed
fwrite(kr, OUTS[2])
print(kr[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
message("Done")
