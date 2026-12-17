# Figure 8c: most shared RNA predictors of the poor-prognosis targets in the tumours only (no normal samples), one row per cancer type: tumour 1,
# tumour 2, combined. Frequency = % of the sample's targets with the predictor among their top 20 predictors by mean
# |SHAP| (RNA-only random forest; table of 04_feature_importance/05_shared_predictors.R). Tumour panels: the N_BARS most shared predictors (ties by Total, as 05_cancer/04_druggable_predictors.R).
# Combined panels: predictors present in both tumours, ranked by the mean of their two frequencies.
# Bars coloured by drug status (as 05_cancer/04_druggable_predictors.R). AL117329.1 is labeled EPIC1
# (ENSG00000224271 in the 10x h5 files; HGNC symbol EPIC1).
# No DEG marks; x-axis title under the bottom middle panel.
# Inputs: tables/shap/shared_predictors_frequency.csv (04_feature_importance/05_shared_predictors.R), tables/shap/cancer_druggable_predictors.csv (05_cancer/04_druggable_predictors.R),
#         tables/cancer_deg/scc_tumor_vs_normal_pseudobulk_deseq2.csv (05_cancer/02_scc_pseudobulk_deg.R)
# Outputs: figures/main/Figure_8/fig8c_tumors_combined.pdf/png;
#          tables/main/fig8c_tumors_combined.csv
# Usage: Rscript 05_cancer/06_fig8c_tumors_combined.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(patchwork) })

# SHAP tables folder; bars per panel; top predictors per target (axis title)
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
N_BARS <- 10
TOP_K <- 20
# Tumours per cancer type, with their panel titles
TYPES <- list(SCC = c(`tumor-1` = "Squamous_Carcinoma_CA5", `tumor-2` = "Squamous_Carcinoma_CA8"),
              LUAD = c(`tumor-1` = "LUAD_T255", `tumor-2` = "LUAD_T264"))
# Bar colors by drug status
FILLS <- c(`Cancer drug target` = "#542788", `Other drug target` = "#b2abd2", `No known drugs` = "#fdb863")
# Current HGNC symbols for clone-based or renamed gene names, and genes labeled in red (none)
RENAME <- c(AL117329.1 = "EPIC1", ARNTL2 = "BMAL2")
RED <- character(0)

# Cancer predictor frequencies; stop unless every tumor is present
fr <- fread(file.path(SHAP_DIR, "shared_predictors_frequency.csv"))[Study == "Cancer"]
stopifnot(all(unlist(TYPES) %in% fr$Context))
# Per tumour: top N_BARS by frequency (ties by Total); combined: mean of the two tumours' frequencies (ties by the lower)
d <- rbindlist(lapply(names(TYPES), function(t) {
  # Each tumor's top N_BARS
  tum <- TYPES[[t]]
  one <- rbindlist(lapply(names(tum), function(s)
    fr[Context == tum[[s]]][order(-Frequency, -Total)][seq_len(N_BARS), .(Type = t, Panel = s, Feature, Frequency, Order = seq_len(N_BARS))]))
  # Predictors in both tumors: mean and lower frequency; top N_BARS by mean
  w <- dcast(fr[Context %in% tum, .(Sample = names(tum)[match(Context, tum)], Feature, Frequency)], Feature ~ Sample, value.var = "Frequency")
  w <- w[complete.cases(w)]
  w[, `:=`(Frequency = rowMeans(.SD), Lowest = do.call(pmin, .SD)), .SDcols = names(tum)]
  w <- w[order(-Frequency, -Lowest)]
  rbind(one, w[seq_len(N_BARS), .(Type = t, Panel = "combined", Feature, Frequency, Order = seq_len(N_BARS))])
}))

# Drug status (approved DGIdb drug; anti-cancer = ATC L01/L02), as in 05_cancer/04_druggable_predictors.R
drug <- unique(fread(file.path(SHAP_DIR, "cancer_druggable_predictors.csv"))[!is.na(Drugs) & Drugs != "", .(Predictor, Anti_cancer, Anti_cancer_drugs)], by = "Predictor")
d <- merge(d, drug, by.x = "Feature", by.y = "Predictor", all.x = TRUE)
d[, Drug := factor(fifelse(Anti_cancer %in% TRUE, names(FILLS)[1], fifelse(!is.na(Anti_cancer), names(FILLS)[2], names(FILLS)[3])), levels = names(FILLS))]
# SCC DEGs (05_cancer/02_scc_pseudobulk_deg.R); LUAD has no normal samples
deg <- fread(file.path(FIG_ROOT, "tables", "cancer_deg", "scc_tumor_vs_normal_pseudobulk_deseq2.csv"))[DEG == TRUE, Gene]
d[, DEG := Type == "SCC" & Feature %in% deg]
# Display name; rows in figure order; table saved
d[, Name := fifelse(Feature %in% names(RENAME), RENAME[Feature], Feature)]
d <- d[order(match(Type, names(TYPES)), match(Panel, c("tumor-1", "tumor-2", "combined")), Order)]
fwrite(d[, .(Type, Panel, Rank = Order, Predictor = Feature, Shown_as = Name, Frequency_pct = round(Frequency, 2), Drug,
             Anti_cancer_drugs, SCC_DEG = DEG)], file.path(FIG_ROOT, "tables", "main", "fig8c_tumors_combined.csv"))

# Common x range of all panels
X_MAX <- ceiling(max(d$Frequency))
# One panel: bars of one cancer type and panel, gene names italic (red for RED), DEGs starred when star = TRUE
panel <- function(t, p, star, x_title) {
  # Rows of the panel; labels; title underlined (combined also bold)
  x <- d[Type == t & Panel == p]
  lab <- paste0(x$Name, fifelse(star & x$DEG, "*", ""))
  title <- if (p == "combined") bquote(bold(underline(.(paste(t, p))))) else bquote(underline(.(paste(t, p))))
  # Bars, rank 1 on top, colored by drug status
  ggplot(x, aes(Frequency, factor(Order, levels = rev(Order)), fill = Drug)) + geom_col(width = 0.75, show.legend = TRUE) +
    scale_y_discrete(labels = rev(lab)) + scale_fill_manual(values = FILLS, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, X_MAX), breaks = c(0, 5, 10), expand = expansion(mult = c(0, 0.02))) +
    labs(title = title, x = x_title, y = NULL) +
    theme_template(8) +
    theme(panel.border = element_blank(), axis.line.x = element_line(colour = INK, linewidth = 0.3), axis.ticks.y = element_blank(),
          axis.text.y = suppressWarnings(element_text(size = 7, face = "italic", colour =rev(fifelse(x$Name %in% RED, "red", INK)))),
          plot.title = element_text(size = 7.5, face = "plain", hjust = 0.5, margin = margin(b = 1)),
          plot.title.position = "plot",
          legend.position = "top", legend.key.size = unit(3, "mm"))
}
# Six panels, legend on top; x_title only under the bottom middle panel
figure <- function(star, x_title) {
  ps <- list()
  for (t in names(TYPES)) for (p in c("tumor-1", "tumor-2", "combined")) {
    ps[[length(ps) + 1]] <- panel(t, p, star, if (t == "LUAD" && p == "tumor-2") x_title else NULL)
  }
  # Legend in its own row above the panels
  wrap_plots(c(list(guide_area()), ps), design = "AAA\nBCD\nEFG", heights = c(1, 10, 10)) +
    plot_layout(guides = "collect") & theme(legend.position = "top", legend.text = element_text(size = 7))
}
# Figure without DEG stars, saved 112 x 85 mm
suppressWarnings({
  save_panel_to(figure(FALSE, sprintf("Targets with the predictor in their top %d (%%)", TOP_K)),
                file.path(FIG_ROOT, "figures", "main", "Figure_8"), "fig8c_tumors_combined", 112, 85)
})
print(d[, .(Type, Panel, Name, Frequency = round(Frequency, 1), Drug, DEG)])
