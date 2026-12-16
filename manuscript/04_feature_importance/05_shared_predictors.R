# Do many targets share the same top RNA predictors? RNA-only random forest SHAP. Targets: internal contexts, set by
# SHAP_TARGETS (figure_utils.R: the 500 random targets of the second SHAP round, or all targets of the populations whose
# SHAP is complete (default)); cancer samples, all modelled poor-prognosis genes. Each target's TOP_K predictors by mean |SHAP|. Per context and predictor:
#   Frequency   % of targets that have the predictor among their TOP_K
#   Mean_share  mean share of the target's total mean |SHAP| carried by the predictor, over the targets that have it
#   Total       sum of those shares over all targets / number of targets (frequency x mean share): its overall weight
# Random baseline: each target's TOP_K drawn at random from the context's predictor pool (median RNA predictors per
# target), N_PERM times; the 97.5% quantile of the most frequent random predictor's frequency (dashed line).
# Plot: per context, the N_BARS most frequent predictors (ties broken by Total) as bars; TFs (Lambert et al. 2018; mouse
# through MGI one-to-one orthologs) in dark teal, other predictors in light teal. The random baseline is kept in the table, not drawn.
# Contexts with fewer than MIN_TARGETS targets are left out (internal contexts until their 500 random targets are done).
# Inputs: tables/shap/shap_top_features.csv.gz, shap_gene_summary.csv.gz (04_feature_importance/02_shap_collect.R), shap_genes_v2/shap_gene_sets_v2.csv (04_feature_importance/04_shap_gene_sets.R)
# Outputs: tables/shap/shared_predictors_frequency.csv, shared_predictors_null.csv;
#          supplementary figS_cancer_shared_predictors (cancer samples); the whole-tissue and cell-type figures are drawn
#          by 04_feature_importance/11_figS_shared_predictors.R
# Usage: Rscript 04_feature_importance/05_shared_predictors.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

TOP_K <- 20
N_PERM <- 200
N_BARS <- 10
MIN_TARGETS <- 30
BASE <- 7
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
# Outputs: tables and figures below SHAP_OUT_ROOT (FIG_ROOT, or random500/ when SHAP_TARGETS=random500)
TAB_OUT <- file.path(SHAP_OUT_ROOT, "tables", "shap")
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)
FIG6 <- file.path(SHAP_OUT_ROOT, "figures", "main", "Figure_6")
FIG8 <- file.path(SHAP_OUT_ROOT, "figures", "main", "Figure_8")
SUPP <- supp_dir(6, SHAP_OUT_ROOT)
SUPP_CANCER <- supp_dir(8, SHAP_OUT_ROOT)
TF_DIR <- file.path(DATA_ROOT, "TF_RESOURCES")
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
CANCER_LABELS <- c(Squamous_Carcinoma_CA5 = "SCC tumour CA5", Squamous_Carcinoma_CA8 = "SCC tumour CA8",
                   Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                   LUAD_T255 = "LUAD tumour T255", LUAD_T264 = "LUAD tumour T264")
TF_COLOURS <- c(TF = "#01665e", `Not a TF` = "#c7eae5")

# Human TFs and their mouse one-to-one orthologs
human_tf <- unique(readLines(file.path(TF_DIR, "humantfs_TF_names_v_1.01.txt")))
hom <- fread(file.path(TF_DIR, "HOM_MouseHumanSequence.rpt"), select = c("DB Class Key", "Common Organism Name", "Symbol"))
setnames(hom, c("Key", "Organism", "Symbol"))
one2one <- hom[, if (sum(Organism == "human") == 1 && sum(grepl("mouse", Organism)) == 1)
  .(Human = Symbol[Organism == "human"], Mouse = Symbol[grepl("mouse", Organism)]), by = Key]
mouse_tf <- unique(one2one[Human %in% human_tf, Mouse])
is_tf <- function(f, ctx) f %in% (if (any(startsWith(ctx, MOUSE))) mouse_tf else human_tf)

# Top predictors: internal contexts restricted to the 500 random targets, cancer samples all targets
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Arm == "RNA only" & Rank <= TOP_K]
top <- rbind(top[Study == "Cancer"], merge(top[Study == "Internal"], shap_internal_targets(top[Study == "Internal"]), by = c("Context", "Gene")))
pool <- fread(file.path(SHAP_DIR, "shap_gene_summary.csv.gz"))[Arm == "RNA only", .(Pool = median(N_RNA)), by = .(Study, Context)]

set.seed(2025)
per_ctx <- lapply(split(top, by = c("Study", "Context")), function(d) {
  n <- uniqueN(d$Gene)
  if (n < MIN_TARGETS) return(NULL)
  ctx <- d$Context[1]
  freq <- d[, .(Targets = uniqueN(Gene), Mean_share = mean(Share), Median_rank = as.numeric(median(Rank)), Sum_share = sum(Share)), by = Feature][
    , `:=`(Study = d$Study[1], Context = ctx, N_targets = n, Frequency = 100 * Targets / n, Total = Sum_share / n,
           Is_TF = is_tf(Feature, ctx))][order(-Total)]
  p <- pool[Study == d$Study[1] & Context == ctx, Pool]; k <- d[, .N, by = Gene]$N
  null_max <- replicate(N_PERM, 100 * max(tabulate(unlist(lapply(k, function(m) sample.int(p, m))), nbins = p)) / n)
  list(freq = freq, null = data.table(Study = d$Study[1], Context = ctx, N_targets = n, Null_max_q975 = quantile(null_max, 0.975)))
})
per_ctx <- per_ctx[!vapply(per_ctx, is.null, logical(1))]
freq <- rbindlist(lapply(per_ctx, `[[`, "freq")); null <- rbindlist(lapply(per_ctx, `[[`, "null"))
fwrite(freq, file.path(TAB_OUT, "shared_predictors_frequency.csv"))
fwrite(null, file.path(TAB_OUT, "shared_predictors_null.csv"))
message("Contexts with >= ", MIN_TARGETS, " targets: ", paste(unique(freq$Context), collapse = ", "))

# Context names and groups
label_ctx <- function(x) as_tibble(x) %>%
  left_join(INTERNAL_CONTEXTS %>% dplyr::select(Context = Dataset, Tissue, Level, Label), by = "Context") %>%
  mutate(Group = ifelse(Study == "Cancer", "Cancer", ifelse(Level == "Tissue", "Tissue", "Cell type")),
         Name = ifelse(Study == "Cancer", CANCER_LABELS[Context], ifelse(Level == "Tissue", as.character(Tissue), paste0(Tissue, ": ", Label))),
         Name = sprintf("%s\n%d targets", Name, N_targets))
f_lab <- label_ctx(freq); n_lab <- label_ctx(null)

# Bars: the N_BARS most frequent predictors of each context (ties broken by Total), TFs in dark teal, dashed line at
# the most frequent random predictor (04_feature_importance/07_collectri_roc.R.5%)
CANCER_ORDER <- c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8", "Squamous_Carcinoma_HC1", "Squamous_Carcinoma_HC2",
                  "LUAD_T255", "LUAD_T264")
bars <- function(group, ncol) {
  f <- f_lab %>% dplyr::filter(Group == group)
  if (!nrow(f)) return(NULL)
  f <- f %>% group_by(Name) %>% arrange(desc(Frequency), desc(Total), .by_group = TRUE) %>% slice_head(n = N_BARS) %>% ungroup() %>%
    mutate(TF = factor(ifelse(Is_TF, "TF", "Not a TF"), levels = names(TF_COLOURS)), Key = paste(Name, Feature, sep = "|"),
           Key = factor(Key, levels = rev(unique(Key))),
           # Facets in the paper's tissue order; cancer samples in the order of Figure 8b (SCC tumours, SCC normals, LUAD)
           Name = factor(Name, levels = unique(Name[order(match(as.character(Tissue), levels(INTERNAL_CONTEXTS$Tissue)),
                                                          match(Context, CANCER_ORDER), Name)])))
  ggplot(f, aes(Frequency, Key, fill = TF)) + geom_col(width = 0.75) +
    scale_y_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) + scale_fill_manual(values = TF_COLOURS, name = NULL) +
    facet_wrap(~ Name, scales = "free_y", ncol = ncol) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = sprintf("Targets with the predictor in their top %d (%%)", TOP_K), y = NULL, title = "Most shared top predictors (RNA only)") +
    theme_template(BASE) + theme(legend.position = "top", plot.title = element_text(face = "bold", size = BASE + 1),
                                 axis.text.y = element_text(face = "italic"), strip.text = element_text(size = BASE - 0.5), strip.clip = "off")
}
# Whole-tissue (Figure 6) and cell-type (supplementary) panels: 04_feature_importance/11_figS_shared_predictors.R, from the table above
p <- bars("Cancer", 3); if (!is.null(p)) save_panel_to(p, SUPP_CANCER, "figS_cancer_shared_predictors", 160, 100)
message("Done")
