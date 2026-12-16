# Figures of the most shared top RNA predictors (RNA-only random forest SHAP), drawn from the table of
# 04_feature_importance/05_shared_predictors.R (nothing is recomputed). Per population, the N_BARS predictors found among the top TOP_K
# predictors of the most targets (ties broken by Total); TFs in green, other predictors in grey.
#   featured types    one panel per featured cell type (FEATURED_CELLTYPES, figure_utils.R), N_BARS_TISSUE
#                     predictors (supplement; main Figure 6 panels a, b: 04_feature_importance/17_fig6_panels.R)
#   cell types        one row per tissue (tissue name on the left in its colour), one panel per cell type, N_BARS_CELLTYPE
#                     predictors (supplementary to Figure 6)
# Inputs: tables/shap/shared_predictors_frequency.csv (04_feature_importance/05_shared_predictors.R), below SHAP_OUT_ROOT (FIG_ROOT, or random500/ when
#         SHAP_TARGETS=random500)
# Outputs: supplementary Figure_6/figS_shared_predictors_featured.pdf/png,
#          figS_shared_predictors_celltypes.pdf/png (below SHAP_OUT_ROOT, or in FIG_OUT when set)
# Usage: Rscript 04_feature_importance/11_figS_shared_predictors.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(patchwork) })

TOP_K <- 20
N_BARS_TISSUE <- 10
N_BARS_CELLTYPE <- 5
MAX_COLUMNS <- 6
BASE <- 7
TF_COLOURS <- c(TF = "#1b7837", `Not a TF` = "#cfcfcf")
SUPP <- Sys.getenv("FIG_OUT", unset = supp_dir(6, SHAP_OUT_ROOT))

freq <- fread(file.path(SHAP_OUT_ROOT, "tables", "shap", "shared_predictors_frequency.csv"))[Study == "Internal"]
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level = as.character(Level),
                                             Label = as.character(Label))]
freq <- merge(freq, pops, by = "Context")
freq[, Tissue := factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS))]
x_max <- max(freq$Frequency)

# Top n_bars predictors of each population, with a two-line panel title (name, number of targets)
top_of <- function(d, n_bars) {
  d <- d[order(Context, -Frequency, -Total)][, head(.SD, n_bars), by = Context]
  # Long names wrapped over two lines so they fit the panel width
  d[, `:=`(Name = sprintf("%s\n(n = %s)", stringr::str_wrap(ifelse(Level == "Tissue", as.character(Tissue), Label), 14),
                          format(N_targets, big.mark = ",", trim = TRUE)),
           TF = factor(ifelse(Is_TF, "TF", "Not a TF"), levels = names(TF_COLOURS)))]
  d[, Key := factor(paste(Context, Feature, sep = "|"), levels = rev(unique(paste(Context, Feature, sep = "|"))))]
  d
}
# Bar panels of populations side by side, one per facet, on a common x axis
bar_panels <- function(d, nrow = 1, x_title = TRUE) {
  d[, Name := factor(Name, levels = unique(Name[order(Tissue, Level != "Tissue", Label)]))]
  ggplot(d, aes(Frequency, Key, fill = TF)) + geom_col(width = 0.75) +
    scale_y_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) +
    scale_fill_manual(values = TF_COLOURS, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, x_max * 1.05), expand = expansion(mult = c(0, 0))) +
    facet_wrap(~ Name, scales = "free_y", nrow = nrow) +
    labs(x = if (x_title) sprintf("Targets with the predictor in their top %d (%%)", TOP_K) else NULL, y = NULL) +
    theme_template(BASE) + theme(axis.text.y = element_text(face = "italic"), strip.text = element_text(size = BASE - 0.5),
                                 strip.clip = "off", legend.position = "top")
}


# Featured cell types (supplement; main Figure 6 panels a, b: 04_feature_importance/17_fig6_panels.R): panel title tissue, cell type and number of targets
fct <- top_of(freq[Context %in% FEATURED_CELLTYPES], N_BARS_TISSUE)
fct[, Name := sprintf("%s\n%s (n = %s)", Tissue, Label, format(N_targets, big.mark = ",", trim = TRUE))]
p <- bar_panels(fct) + labs(title = "Most shared top predictors in featured cell types (RNA only)") +
  theme(plot.title = element_text(face = "bold", size = BASE + 1))
save_panel_to(p, SUPP, "figS_shared_predictors_featured", 36 * uniqueN(fct$Context) + 20, 62)

# Cell types (supplement): one row per tissue, empty space after rows with fewer than MAX_COLUMNS cell types
ct <- top_of(freq[Level == "Cell type"], N_BARS_CELLTYPE)
tissues <- levels(droplevels(ct$Tissue))
rows <- lapply(seq_along(tissues), function(i) {
  t <- tissues[i]
  d <- ct[Tissue == t]
  n <- uniqueN(d$Context)
  p <- bar_panels(d, x_title = i == length(tissues)) + labs(title = t) +
    theme(plot.title = element_text(face = "bold", size = BASE + 0.5, colour = INTERNAL_TISSUE_COLOURS[[t]]))
  if (n < MAX_COLUMNS) p <- p + plot_spacer() + plot_layout(widths = c(n, MAX_COLUMNS - n))
  p
})
# One legend for the whole figure, at the top
fig <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") +
  plot_annotation(title = "Most shared top predictors in cell types (RNA only)",
                  caption = sprintf("n: targets of the cell type. Percentage of its targets with the predictor among their top %d predictors (mean |SHAP|); TFs: Lambert et al. 2018.", TOP_K),
                  theme = theme(plot.title = element_text(face = "bold", size = BASE + 1, family = FONT),
                                plot.caption = element_text(size = BASE - 1, family = FONT))) &
  theme(legend.position = "top")
save_panel_to(fig, SUPP, "figS_shared_predictors_celltypes", 180, 48 * length(tissues) + 15)
message("Done: ", uniqueN(tis$Context), " tissues, ", uniqueN(ct$Context), " cell types")
