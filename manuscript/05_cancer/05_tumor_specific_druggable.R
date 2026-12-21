# Tumour-specific predictors in sinonasal SCC (RNA-only random forest SHAP): on the targets modelled in all four
# samples (tumours CA5, CA8; normals HC1, HC2), the frequency of each predictor among the targets' top TOP_K
# predictors in each sample (% of the shared targets), for druggable predictors and for all predictors. Druggable
# predictors and their anti-cancer status as in 05_cancer/04_druggable_predictors.R (predictors with an approved DGIdb drug).
#   Class   tumour-specific: in the top TOP_K of at least one shared target in both tumours and in neither normal;
#           tumour-enriched: mean tumour frequency at least ENRICH times the mean normal frequency (normal > 0);
#           normal-specific / shared: the reverse, or present in both conditions
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R), tables/shap/cancer_druggable_predictors.csv (05_cancer/04_druggable_predictors.R),
#         tables/cancer_deg/scc_tumor_vs_normal_pseudobulk_deseq2.csv (05_cancer/02_scc_pseudobulk_deg.R; DEGs starred in the panel)
# Outputs: tables/shap/cancer_scc_tumour_vs_normal_druggable.csv (druggable predictors), cancer_scc_tumour_vs_normal_predictors.csv
#          (all predictors, with drug status); figures/main/Figure_8/fig8_tumour_normal_drug_targets.pdf/png (the N_PANEL tumour-
#          specific or tumour-enriched predictors, coloured by drug status)
# Usage: Rscript 05_cancer/05_tumor_specific_druggable.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Top predictors per target; enrichment ratio; SHAP tables folder
TOP_K <- 20
ENRICH <- 2
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
# Short sample name = context, tumors then normals
TUMOURS <- c(CA5 = "Squamous_Carcinoma_CA5", CA8 = "Squamous_Carcinoma_CA8")
NORMALS <- c(HC1 = "Squamous_Carcinoma_HC1", HC2 = "Squamous_Carcinoma_HC2")
SAMPLES <- c(TUMOURS, NORMALS)
# Output tables; stop if the druggable table exists
OUT <- file.path(SHAP_DIR, "cancer_scc_tumour_vs_normal_druggable.csv")
OUT_ALL <- file.path(SHAP_DIR, "cancer_scc_tumour_vs_normal_predictors.csv")
if (file.exists(OUT)) stop(OUT, " exists; move it before rerunning")
# Predictors in the Figure 8 panel; drug-status colours of the panel (as Figure 8c, 05_cancer/04_druggable_predictors.R)
N_PANEL <- 10
DRUG_COLOURS <- c(`Anti-cancer drug target` = "#542788", `Other approved drug` = "#b2abd2", `No approved drug` = "#fdb863")
# Legend labels of the drug statuses (as Figure 8c and 8e)
DRUG_LABELS <- c(`Anti-cancer drug target` = "Cancer drug target", `Other approved drug` = "Other drug target",
                 `No approved drug` = "No known drugs")

# RNA-only top predictors of the four samples; targets modelled in all four; their top TOP_K
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == "Cancer" & Arm == "RNA only" & Context %in% SAMPLES]
shared <- Reduce(intersect, lapply(SAMPLES, function(s) unique(top[Context == s, Gene])))
top <- top[Gene %in% shared & Rank <= TOP_K]
# Druggable predictors (approved DGIdb drug: non-empty drug list; HPA FDA-target genes without a DGIdb drug left out)
drug <- unique(fread(file.path(SHAP_DIR, "cancer_druggable_predictors.csv"))[!is.na(Drugs) & Drugs != "", .(Predictor, Anti_cancer, Anti_cancer_drugs, Drugs)], by = "Predictor")
d <- merge(top, drug, by.x = "Feature", by.y = "Predictor")
# Frequency per sample (% of the shared targets), 0 when absent
f <- dcast(d[, .(Freq = 100 * uniqueN(Gene) / length(shared)), by = .(Feature, Context)], Feature ~ Context, value.var = "Freq", fill = 0)
for (s in setdiff(SAMPLES, names(f))) f[, (s) := 0]
setnames(f, SAMPLES, names(SAMPLES))
# Tumor and normal means; class by the rule in the header
f[, `:=`(Tumour_mean = (CA5 + CA8) / 2, Normal_mean = (HC1 + HC2) / 2)]
f[, Class := fcase(CA5 > 0 & CA8 > 0 & HC1 == 0 & HC2 == 0, "Tumour-specific",
                   Normal_mean > 0 & Tumour_mean >= ENRICH * Normal_mean, "Tumour-enriched",
                   HC1 > 0 & HC2 > 0 & CA5 == 0 & CA8 == 0, "Normal-specific",
                   Tumour_mean > 0 & Normal_mean >= ENRICH * Tumour_mean, "Normal-enriched",
                   default = "Shared or sample-specific")]
# Drug columns added; table saved; class counts and tumor/normal predictors in the log
f <- merge(f, drug, by.x = "Feature", by.y = "Predictor")[order(Class, -Tumour_mean)]
fwrite(f, OUT)
message(length(shared), " shared targets; ", nrow(f), " druggable predictors")
print(f[, .N, by = Class])
print(f[Class %in% c("Tumour-specific", "Tumour-enriched"), .(Class, Feature, CA5 = round(CA5, 1), CA8 = round(CA8, 1), HC1 = round(HC1, 1),
                                                               HC2 = round(HC2, 1), Anti_cancer, Anti_cancer_drugs = substr(Anti_cancer_drugs, 1, 50))])
print(f[Class %in% c("Normal-specific", "Normal-enriched"), .(Class, Feature, CA5 = round(CA5, 1), CA8 = round(CA8, 1), HC1 = round(HC1, 1), HC2 = round(HC2, 1))])

# All predictors (druggable or not), classified with the same rule; drug status as an annotation
fa <- dcast(top[, .(Freq = 100 * uniqueN(Gene) / length(shared)), by = .(Feature, Context)], Feature ~ Context, value.var = "Freq", fill = 0)
for (s in setdiff(SAMPLES, names(fa))) fa[, (s) := 0]
setnames(fa, SAMPLES, names(SAMPLES))
fa[, `:=`(Tumour_mean = (CA5 + CA8) / 2, Normal_mean = (HC1 + HC2) / 2)]
fa[, Class := fcase(CA5 > 0 & CA8 > 0 & HC1 == 0 & HC2 == 0, "Tumour-specific",
                    Normal_mean > 0 & Tumour_mean >= ENRICH * Normal_mean, "Tumour-enriched",
                    HC1 > 0 & HC2 > 0 & CA5 == 0 & CA8 == 0, "Normal-specific",
                    Tumour_mean > 0 & Normal_mean >= ENRICH * Tumour_mean, "Normal-enriched",
                    default = "Shared or sample-specific")]
# Drug columns added (NA if none); drug status; table saved
fa <- merge(fa, drug, by.x = "Feature", by.y = "Predictor", all.x = TRUE)
fa[, Drug := factor(fifelse(Anti_cancer %in% TRUE, "Anti-cancer drug target", fifelse(!is.na(Drugs), "Other approved drug", "No approved drug")),
                    levels = names(DRUG_COLOURS))]
fwrite(fa[order(Class, -Tumour_mean)], OUT_ALL)
message(nrow(fa), " predictors; ", fa[Class %in% c("Tumour-specific", "Tumour-enriched"), .N], " tumour-specific or tumour-enriched")

# Figure 8 panel: the N_PANEL tumour-specific or tumour-enriched predictors (any drug status, present in both tumours) found among the top TOP_K
# predictors of the most shared targets in the tumours; dot size = number of shared targets with the predictor in their
# top TOP_K in each SCC sample (empty = none), colour = drug status (as Figure 8c); approved anti-cancer drugs in brackets
p <- fa[Class %in% c("Tumour-specific", "Tumour-enriched") & CA5 > 0 & CA8 > 0][order(-Tumour_mean, Feature)][seq_len(min(N_PANEL, .N))]
# Distinct drugs: biosimilar suffix (e.g. "-AWWB") and salt or ester (words after the first) removed
n_drugs <- function(x) vapply(strsplit(x, "; "), function(d) uniqueN(sub(" .*$", "", sub("-[A-Z]{4}$", "", d))), 0L)
# DEGs, pseudobulk tumours vs normals (05_cancer/02_scc_pseudobulk_deg.R): asterisk after the gene name
deg <- fread(file.path(FIG_ROOT, "tables", "cancer_deg", "scc_tumor_vs_normal_pseudobulk_deseq2.csv"))[DEG == TRUE, Gene]
p[, DEG := Feature %in% deg]
# Row label: gene, DEG star, number of distinct anti-cancer drugs in brackets
p[, Name := paste0(Feature, fifelse(DEG, "*", ""))]
p[, Label := ifelse(Anti_cancer %in% TRUE, sprintf("%s (%d)", Name, n_drugs(Anti_cancer_drugs)), Name)]
# Long format: one row per predictor and sample; frequency back to number of targets; sample axis labels
long <- melt(p[, c("Label", "Drug", "DEG", names(SAMPLES)), with = FALSE], id.vars = c("Label", "Drug", "DEG"), variable.name = "Sample", value.name = "Freq")
long[, `:=`(Label = factor(Label, levels = rev(p$Label)), Targets = round(Freq * length(shared) / 100))]
long[, Sample := factor(Sample, levels = names(SAMPLES), labels = c("CA5\ntumor", "CA8\ntumor", "HC1\nnormal", "HC2\nnormal"))]
# Dots where the predictor is present (all rows kept on the axis); saved 65 x 85 mm
save_panel_to(ggplot(long[Targets > 0], aes(Sample, Label, size = Targets, colour = Drug)) +
                geom_point() + geom_blank(data = long) +
                scale_size_area(max_size = 4, breaks = c(1, 5, 10), name = sprintf("Shared targets with the\npredictor in their top %d", TOP_K)) +
                scale_colour_manual(values = DRUG_COLOURS, labels = DRUG_LABELS, name = NULL, drop = TRUE) +
                labs(x = NULL, y = NULL, caption = "* DEG, tumor vs normal (pseudobulk)") +
                guides(size = guide_legend(order = 1, nrow = 1, title.position = "top"),
                       colour = guide_legend(order = 2, ncol = 1, override.aes = list(size = 2.5))) +
                theme_template(8) + theme(axis.text.y = element_text(face = "italic", size = 7), axis.text.x = element_text(size = 7),
                                          legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
                                          legend.margin = margin(0, 0, 0, 0), plot.caption = element_text(size = 6, hjust = 0),
                                          plot.caption.position = "plot",
                                          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3)),
              file.path(FIG_ROOT, "figures", "main", "Figure_8"), "fig8_tumour_normal_drug_targets", 65, 85)
print(p[, .(Label, Class, Drug, CA5 = round(CA5, 1), CA8 = round(CA8, 1), HC1 = round(HC1, 1), HC2 = round(HC2, 1))])
