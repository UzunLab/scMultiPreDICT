# Figure 6 panels at printed size (placed at 100% in the figure layout), every text 7 pt or larger, drawn
# from saved tables (nothing is recomputed). GO pathways stay in the supplement (04_feature_importance/10_figS_go_grid.R).
#   a  fig6_shared_predictors_tissues     most shared top 20 RNA predictors, whole tissues (N_BARS per tissue; legend)
#   b  fig6_shared_predictors_featured    the same for the featured cell type of each tissue (no legend; as a)
#   c  fig6_regulator_recovery            AUROC / random and AUPRC / random of the SHAP ranking against CollecTRI, one
#                                         labelled row per population, whole tissues and cell types, coloured by tissue
#   d  fig6_known_regulator_pairs         per tissue the N_PAIRS whole-tissue known regulator -> target pairs with the
#                                         largest share of the target's importance and the best pair of the N_PAIRS cell
#                                         types with the largest shares (immediate-early genes left out, as in 04_feature_importance/06_tf_enrichment.R)
# Inputs: tables/shap/shared_predictors_frequency.csv (04_feature_importance/05_shared_predictors.R), collectri_roc/collectri_roc_auc_per_context.csv (04_feature_importance/07_collectri_roc.R),
#         tf_known_regulator_pairs.csv (04_feature_importance/06_tf_enrichment.R)
# Outputs: fig6_*.pdf/png in $FIG_OUT (default figures/main/Figure_6)
# Usage: Rscript 04_feature_importance/17_fig6_panels.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Output folder; SHAP tables folder
OUT <- Sys.getenv("FIG_OUT", unset = file.path(FIG_ROOT, "figures", "main", "Figure_6"))
SHAP <- file.path(FIG_ROOT, "tables", "shap")
# Base and label font sizes (pt); top predictors per target (axis title); bars per population; pairs per tissue
BASE <- 8
LABEL_PT <- 7
TOP_K <- 20
N_BARS <- 10
N_PAIRS <- 2
# Bar colours: TF green, other grey
TF_COLOURS <- c(TF = "#1b7837", `Not a TF` = "#cfcfcf")
# Immediate-early / stress-response genes (as in 04_feature_importance/06_tf_enrichment.R)
IEG <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "DUSP1", "NR4A1", "NR4A2", "NR4A3", "ATF3", "IER2",
         "IER3", "KLF2", "KLF4", "KLF6", "ZFP36", "NFKBIA", "HSPA1A", "HSPA1B", "CYR61", "CCN1", "MYC", "BTG2")
# Populations with tissue (in colour order), level and label
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = factor(as.character(Tissue), levels = names(INTERNAL_TISSUE_COLOURS)),
                                             Level = as.character(Level), Label = as.character(Label))]
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# a, b  shared predictors: per population its N_BARS predictors among the top TOP_K of most targets
freq <- merge(fread(file.path(SHAP, "shared_predictors_frequency.csv"))[Study == "Internal"], pops, by = "Context")
# Largest frequency: common x range of a and b
x_max <- max(freq$Frequency)
# Bar panel per population; name_of gives the facet title; legend on or off
bars <- function(d, name_of, legend) {
  # Most frequent first, ties by total weight; first N_BARS per population
  d <- d[order(Context, -Frequency, -Total)][, head(.SD, N_BARS), by = Context]
  # Facet title, TF status, facet order by tissue, unique y key (most frequent on top)
  d[, `:=`(Name = name_of(.SD), TF = factor(ifelse(Is_TF, "TF", "Not a TF"), levels = names(TF_COLOURS)))]
  d[, Name := factor(Name, levels = unique(Name[order(Tissue)]))]
  d[, Key := factor(paste(Context, Feature, sep = "|"), levels = rev(unique(paste(Context, Feature, sep = "|"))))]
  # Bars coloured by TF status; y labels show the predictor name only
  ggplot(d, aes(Frequency, Key, fill = TF)) + geom_col(width = 0.75) +
    scale_y_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) +
    scale_fill_manual(values = TF_COLOURS, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, x_max * 1.05), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0))) +
    facet_wrap(~ Name, scales = "free_y", nrow = 1) +
    labs(x = sprintf("Targets with the predictor in their top %d (%%)", TOP_K), y = NULL) +
    theme_template(BASE) + theme(axis.text.y = element_text(face = "italic", size = LABEL_PT), strip.clip = "off",
                                 legend.position = if (legend) "top" else "none", legend.margin = margin(0, 0, 0, 0),
                                 legend.box.margin = margin(0, 0, -6, 0))
}
# Number with thousands separator; a: whole tissues (legend), b: featured cell types
n_lab <- function(n) format(n, big.mark = ",", trim = TRUE)
save_panel_to(bars(freq[Level == "Tissue"], function(x) sprintf("%s\n(n = %s)", x$Tissue, n_lab(x$N_targets)), TRUE),
              OUT, "fig6_shared_predictors_tissues", 180, 55)
save_panel_to(bars(freq[Context %in% FEATURED_CELLTYPES], function(x) sprintf("%s\n%s", x$Tissue, x$Label), FALSE),
              OUT, "fig6_shared_predictors_featured", 180, 50)

# c  regulator recovery: one point per population, by level; dashed line = random ranking
# Internal AUC table; AUROC / 0.5 and AUPRC / baseline in long format
auc <- fread(file.path(SHAP, "collectri_roc", "collectri_roc_auc_per_context.csv"))[Study == "Internal"]
ab <- melt(auc[, .(Context, Tissue = factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS)), Level,
                   `AUROC / random` = AUROC / 0.5, `AUPRC / random` = AUPRC_over_baseline)],
           id.vars = c("Context", "Tissue", "Level"), variable.name = "Measure", value.name = "Value")
# One labelled row per population (cell types carry their tissue), rows by value; levels as facets (as in 04_feature_importance/07_collectri_roc.R)
ab[, Level := factor(ifelse(Level %in% c("Tissue", "Whole tissues"), "Whole\ntissues", "Cell\ntypes"), levels = c("Whole\ntissues", "Cell\ntypes"))]
lab <- unique(auc[, .(Context, Label)])
ab <- merge(ab, lab, by = "Context")
ab[, Row := ifelse(Level == "Cell\ntypes", sprintf("%s (%s)", Label, sub("^(Mouse|Human) ", "", Tissue)), as.character(Tissue))]
# Dot per population and measure, tissue colours, line at 1; rows level, columns measure; saved 100 x 120 mm
save_panel_to(ggplot(ab, aes(Value, reorder(Row, Value), colour = Tissue)) +
                geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
                geom_point(size = 1.4) +
                scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, name = NULL) +
                facet_grid(Level ~ Measure, scales = "free", space = "free_y") +
                scale_x_continuous(breaks = scales::breaks_extended(n = 3)) +
                guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2))) +
                labs(x = "Ratio to a random ranking", y = NULL) +
                theme_template(BASE) + theme(axis.text.y = element_text(size = LABEL_PT), legend.position = "top",
                                             legend.margin = margin(0, 0, 0, 0), strip.text.y = element_text(angle = -90, face = "bold")),
              OUT, "fig6_regulator_recovery", 100, 120)

# d  known regulator -> target pairs (as in 04_feature_importance/06_tf_enrichment.R): per tissue the N_PAIRS whole-tissue pairs with the largest share, then
#    the best pair of the N_PAIRS cell types with the largest shares (cell type named on the right)
kr <- fread(file.path(SHAP, "tf_known_regulator_pairs.csv"))[!(toupper(Regulator) %in% IEG | toupper(Target) %in% IEG)][order(-Share)]
kr[, Tissue := factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS))]
# Whole-tissue top pairs, then each cell type's best pair (top N_PAIRS cell types), per tissue
show <- rbind(kr[Level == "Tissue"][, head(.SD, N_PAIRS), by = Tissue],
              kr[Level != "Tissue"][, .SD[1], by = .(Tissue, Label)][order(-Share)][, head(.SD, N_PAIRS), by = Tissue], use.names = TRUE)
show[, `:=`(Pair = sprintf("%s → %s", Regulator, Target), Level = ifelse(Level == "Tissue", "Whole tissue", "Cell type"),
            Where = ifelse(Level == "Tissue", "", Label))]
# Unique y key; whole-tissue pairs first, then by share
show[, Key := paste(Tissue, Level, Pair, sep = "|")]
show[, Key := factor(Key, levels = rev(unique(Key[order(Tissue, Level != "Whole tissue", -Share)])))]
# Dot at the regulator's rank, size = share, filled (whole tissue) or open (cell type); cell type named right; saved 80 x 120 mm
save_panel_to(ggplot(show, aes(Rank, Key, colour = Tissue, shape = Level)) +
                geom_point(aes(size = 100 * Share), stroke = 0.6, fill = "white") +
                geom_text(aes(x = 10.9, label = Where), hjust = 0, size = LABEL_PT / .pt, family = FONT, colour = INK) +
                scale_colour_manual(values = INTERNAL_TISSUE_COLOURS, guide = "none") +
                scale_shape_manual(values = c(`Whole tissue` = 16, `Cell type` = 21), name = NULL) +
                scale_size_continuous(range = c(1, 3.5), name = "Share of the target's\nimportance (%)") +
                scale_x_continuous(breaks = c(1, 5, 10), expand = c(0, 0)) +
                coord_cartesian(xlim = c(0.5, 10.5), clip = "off") +
                scale_y_discrete(labels = function(k) sub("^.*\\|", "", k)) +
                ggforce::facet_col(~ Tissue, scales = "free_y", space = "free") +
                labs(x = "Rank among the target's top 10 predictors", y = NULL) +
                theme_template(BASE) + theme(axis.text.y = element_text(face = "italic", size = LABEL_PT),
                                             legend.position = "top", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
                                             legend.spacing.y = unit(0, "mm"), panel.border = element_blank(), axis.line.y = element_blank(),
                                             strip.background = element_rect(fill = "grey94", colour = NA),
                                             strip.text = element_text(face = "bold", hjust = 0, size = LABEL_PT),
                                             panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
                                             panel.spacing.y = unit(0.5, "mm"), plot.margin = margin(1, 22, 1, 1, "mm")),
              OUT, "fig6_known_regulator_pairs", 80, 120)
print(show[, .(Tissue, Level, Pair, Where, Rank, Share = round(Share, 3))])
message("Done: ", OUT)
