# Figure 8 panels and Supplementary Figure S31: druggable top RNA predictors of the poor-prognosis targets in the cancer samples (RNA-only random forest SHAP).
# Each target's TOP_K predictors by mean |SHAP|; a predictor is druggable when it has an approved drug in DGIdb from
# ChEMBL mechanism-of-action records with a defined interaction type, or is an HPA "FDA approved drug target" (the
# definition of the cancer target annotation, paper_pipeline/run_scripts/cancer_targets/02_build_cancer_target_lists.R;
# Guide to Pharmacology rows are not used).
# Anti-cancer drug: WHO ATC class L01 (antineoplastic agents) or L02 (endocrine therapy) from ChEMBL (05_cancer/01_download_chembl_atc.py); drugs without
# an ATC code fall back to the DGIdb anti_neoplastic flag (that flag alone also marks e.g. metformin and aspirin).
# Anti_cancer (gene) = at least one of its approved drugs is anti-cancer.
# Ribosomal protein genes are excluded (their ChEMBL drug, ataluren, acts on the ribosome as a whole); the figure shows
# predictors with an approved DGIdb drug, HPA FDA-target genes without a listed drug are kept in the table.
# Per sample and druggable predictor: the targets that have it among their TOP_K, its frequency (% of targets), its mean
# share of their importance, and its drugs (all, and anti-cancer ones).
# Inputs: tables/shap/shap_top_features.csv.gz (04_feature_importance/02_shap_collect.R), CANCER_TARGET_RESOURCES (DGIdb 2026-10-20, HPA v23,
#         ChEMBL_ATC/drug_atc_2026-11-10.tsv from 05_cancer/01_download_chembl_atc.py)
# Outputs: tables/shap/cancer_druggable_predictors.csv (per sample and druggable predictor),
#          cancer_target_druggable_predictors.csv (per target: its druggable top predictors);
#          figures/supplementary/Figure_8/figS_cancer_druggable_predictors.pdf/png (druggable predictors only);
#          figures/main/Figure_8/fig8_shared_druggable_predictors.pdf/png (the most shared predictors, druggable ones
#          coloured; needs 04_feature_importance/05_shared_predictors.R; SCC DEGs from 05_cancer/02_scc_pseudobulk_deg.R starred), fig8_example_gene_predictors.pdf/png
# Usage: Rscript 05_cancer/04_druggable_predictors.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Top predictors per target, bars per sample, base font size (pt)
TOP_K <- 20
N_BARS <- 10
BASE <- 7
# SHAP tables folder; drug resources folder; sample display names; bar colors by drug status
SHAP_DIR <- file.path(FIG_ROOT, "tables", "shap")
RES <- file.path(DATA_ROOT, "CANCER_TARGET_RESOURCES")
CANCER_LABELS <- c(Squamous_Carcinoma_CA5 = "SCC tumor CA5", Squamous_Carcinoma_CA8 = "SCC tumor CA8",
                   Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
                   LUAD_T255 = "LUAD tumor T255", LUAD_T264 = "LUAD tumor T264")
DRUG_FILLS <- c(`Anti-cancer drug target` = "#542788", `Other approved drug` = "#b2abd2")

# Druggable genes: HPA FDA-approved drug targets and DGIdb (ChEMBL) approved drugs with a defined interaction type
hpa <- fread(file.path(RES, "HPA_v23", "proteinatlas.tsv"), select = c("Gene", "Protein class"))
fda <- unique(hpa[grepl("FDA approved drug targets", `Protein class`), Gene])
atc <- fread(file.path(RES, "ChEMBL_ATC", "drug_atc_2026-11-10.tsv"))
dgidb <- fread(file.path(RES, "DGIdb", "interactions_2026-10-20.tsv"), colClasses = "character")[
  approved == "TRUE" & interaction_source_db_name == "ChEMBL" & interaction_type != "" & interaction_type != "NULL"]
# Anti-cancer drug: ATC L01 or L02; no ATC code -> DGIdb anti_neoplastic flag
dgidb[, ATC := atc$ATC[match(toupper(drug_name), atc$Drug)]]
dgidb[, Anti_cancer := ifelse(!is.na(ATC) & ATC != "", grepl("(^|;)L0[12]", ATC), anti_neoplastic == "TRUE")]
# Drugs without an ATC code whose DGIdb anti-neoplastic flag disagrees with their approved indication
NOT_ANTI_CANCER <- c("TEPROTUMUMAB-TRBW", "INTERFERON ALFA-N3", "SAPANISERTIB", "URACIL")
ANTI_CANCER <- c("BELANTAMAB MAFODOTIN-BLMF", "TISOTUMAB VEDOTIN-TFTV", "TAGRAXOFUSP-ERZS", "TIPIRACIL HYDROCHLORIDE")
dgidb[toupper(drug_name) %in% NOT_ANTI_CANCER, Anti_cancer := FALSE]
dgidb[toupper(drug_name) %in% ANTI_CANCER, Anti_cancer := TRUE]
# Per gene: all approved drugs, anti-cancer drugs, any anti-cancer
dgidb <- dgidb[, .(Drugs = paste(sort(unique(drug_name)), collapse = "; "),
                   Anti_cancer_drugs = paste(sort(unique(drug_name[Anti_cancer])), collapse = "; "),
                   Anti_cancer = any(Anti_cancer)), by = .(Gene = gene_name)]
# Druggable genes (HPA FDA target or DGIdb drug) with flags: FDA target, anti-cancer, has a DGIdb drug
drug <- merge(data.table(Gene = unique(c(fda, dgidb$Gene))), dgidb, by = "Gene", all.x = TRUE)
drug[, `:=`(FDA_target = Gene %in% fda, Anti_cancer = Anti_cancer %in% TRUE, Has_drug = !is.na(Drugs))]
# Ribosomal protein genes are left out: their only ChEMBL drug (ataluren) targets the ribosome as a whole
drug <- drug[!grepl("^RP[LS][0-9]|^RPLP[0-9]", Gene)]

# Top RNA predictors of the cancer targets, with druggability
top <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == "Cancer" & Arm == "RNA only" & Rank <= TOP_K]
top <- merge(top, drug, by.x = "Feature", by.y = "Gene")
# Targets per sample (all RNA-only SHAP targets)
n_targets <- fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == "Cancer" & Arm == "RNA only", .(N_targets = uniqueN(Gene)), by = Context]
# Per sample and druggable predictor: targets, their names, mean share, best rank, drugs
per_pred <- top[, .(Targets = uniqueN(Gene), Target_genes = paste(sort(unique(Gene)), collapse = "; "), Mean_share = mean(Share),
                    Best_rank = min(Rank), Drugs = Drugs[1], Anti_cancer = Anti_cancer[1], Anti_cancer_drugs = Anti_cancer_drugs[1],
                    FDA_target = FDA_target[1]), by = .(Context, Predictor = Feature)]
per_pred <- merge(per_pred, n_targets, by = "Context")[, Frequency := 100 * Targets / N_targets][order(Context, -Targets, -Mean_share)]
fwrite(per_pred, file.path(SHAP_DIR, "cancer_druggable_predictors.csv"))
# Per target: its druggable and anti-cancer top predictors, by rank
fwrite(top[, .(Druggable_predictors = paste(sprintf("%s (rank %d)", Feature, Rank)[order(Rank)], collapse = "; "),
               Anti_cancer_predictors = paste(Feature[Anti_cancer][order(Rank[Anti_cancer])], collapse = "; ")),
           by = .(Context, Target = Gene)], file.path(SHAP_DIR, "cancer_target_druggable_predictors.csv"))

# Figure: per sample, the N_BARS predictors with an approved DGIdb drug in the most targets' top TOP_K, dark when one
# of the drugs is anti-cancer (HPA FDA-target genes without a listed drug stay in the table only)
d <- per_pred[!is.na(Drugs)][, head(.SD, N_BARS), by = Context][
  , `:=`(Sample = factor(CANCER_LABELS[Context], levels = CANCER_LABELS), Drug = factor(ifelse(Anti_cancer, names(DRUG_FILLS)[1], names(DRUG_FILLS)[2]), levels = names(DRUG_FILLS)))]
d[, Key := factor(paste(Sample, Predictor, sep = "|"), levels = rev(unique(paste(Sample, Predictor, sep = "|"))))]
# Bars per sample (3 columns), predictor names only on y; saved 150 x 100 mm
save_panel_to(ggplot(d, aes(Frequency, Key, fill = Drug)) + geom_col(width = 0.75) +
                scale_y_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) + scale_fill_manual(values = DRUG_FILLS, name = NULL, drop = FALSE) +
                facet_wrap(~ Sample, scales = "free_y", ncol = 3) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
                labs(x = sprintf("Targets with the predictor in their top %d (%%)", TOP_K), y = NULL) +
                theme_template(BASE) + theme(legend.position = "top", axis.text.y = element_text(face = "italic")),
              supp_dir(8), "figS_cancer_druggable_predictors", 150, 100)
print(per_pred[, head(.SD, 5), by = Context][, .(Context, Predictor, Targets, N_targets, Anti_cancer, Anti_cancer_drugs)])

# Figure: per sample, the N_SHARED most shared top predictors (04_feature_importance/05_shared_predictors.R; ties broken by Total), coloured by druggability
# (approved anti-cancer drug, other approved drug, no approved drug)
N_SHARED <- 10
SHARED_FILLS <- c(DRUG_FILLS, `No approved drug` = "#fdb863")
# Top N_SHARED shared predictors per sample with drug status and display order
sh <- fread(file.path(SHAP_DIR, "shared_predictors_frequency.csv"))[Study == "Cancer"][order(Context, -Frequency, -Total)][
  , head(.SD, N_SHARED), by = Context]
sh <- merge(sh, drug[Has_drug == TRUE, .(Feature = Gene, Anti_cancer)], by = "Feature", all.x = TRUE)
sh[, `:=`(Sample = factor(CANCER_LABELS[Context], levels = CANCER_LABELS),
          Drug = factor(fifelse(Anti_cancer %in% TRUE, names(SHARED_FILLS)[1], fifelse(!is.na(Anti_cancer), names(SHARED_FILLS)[2], names(SHARED_FILLS)[3])),
                        levels = names(SHARED_FILLS)))]
sh <- sh[order(Sample, -Frequency, -Total)]
sh[, Key := factor(paste(Sample, Feature, sep = "|"), levels = rev(unique(paste(Sample, Feature, sep = "|"))))]
# DEGs, pseudobulk SCC tumours vs normals (05_cancer/02_scc_pseudobulk_deg.R): asterisk after the gene name in the SCC panels (LUAD has no normals)
deg <- fread(file.path(FIG_ROOT, "tables", "cancer_deg", "scc_tumor_vs_normal_pseudobulk_deseq2.csv"))[DEG == TRUE, Gene]
sh[, DEG := fifelse(grepl("^Squamous_Carcinoma_", Context), Feature %in% deg, NA)]
sh[, Label := paste0(Feature, fifelse(DEG %in% TRUE, "*", ""))]
# Bars per sample (3 columns); saved 112 x 85 mm; counts of druggable predictors per sample in the log
save_panel_to(ggplot(sh, aes(Frequency, Key, fill = Drug)) + geom_col(width = 0.75) +
                scale_y_discrete(labels = setNames(sh$Label, as.character(sh$Key))) + scale_fill_manual(values = SHARED_FILLS, name = NULL, drop = FALSE) +
                facet_wrap(~ Sample, scales = "free_y", ncol = 3) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
                labs(x = sprintf("Targets with the predictor in their top %d (%%)", TOP_K), y = NULL) +
                theme_template(8) + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 7),
                                             legend.key.size = unit(3, "mm"), legend.box.spacing = unit(1, "mm"),
                                             strip.text = element_text(size = 7), strip.clip = "off"),
              file.path(FIG_ROOT, "figures", "main", "Figure_8"), "fig8_shared_druggable_predictors", 112, 85)
print(sh[, .(Druggable = sum(Drug != names(SHARED_FILLS)[3]), Anti_cancer = sum(Drug == names(SHARED_FILLS)[1])), by = Sample])

# Figure: per cancer type, the highest-ranked HPA unfavourable gene modelled in both tumours, predicted with test Spearman
# >= 0.5 in both and with an established prognostic role (CTTN, sinonasal SCC; FAM83A, LUAD), in each of its two tumours
# (rows: genes, columns: tumours), and its top N_EX RNA predictors (share of importance);
# predictors coloured as anti-cancer drug target, other approved drug, known regulator of the gene (CollecTRI), other
# Predictors per example; the example gene of each tumor; bar colors
N_EX <- 10
EX <- data.table(Context = c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8", "LUAD_T255", "LUAD_T264"),
                 Gene = c("CTTN", "CTTN", "FAM83A", "FAM83A"))
EX_FILLS <- c(`Cancer drug target` = "#542788", `Other drug target` = "#b2abd2", `Known regulator (CollecTRI)` = "#01665e",
              `No known drugs` = "#fdb863")
# HGNC symbols for clone-based GENCODE names
EX_RENAME <- c(AL117329.1 = "EPIC1")
# Panel names of target genes renamed by HGNC (current symbol, then the name in the data)
EX_TARGET_NAMES <- c(CTTN = "CTTN", FAM83A = "SACK1A (FAM83A)")
# CollecTRI regulator -> target pairs
collectri <- unique(fread(file.path(DATA_ROOT, "TF_RESOURCES", "CollecTRI_regulons.csv"),
                          select = c("source", "target")))
# Top N_EX predictors of each example, with drug status and regulator flag; one kind per predictor (drug status first)
ex <- merge(fread(file.path(SHAP_DIR, "shap_top_features.csv.gz"))[Study == "Cancer" & Arm == "RNA only" & Rank <= N_EX], EX, by = c("Context", "Gene"))
ex <- merge(ex, drug[, .(Feature = Gene, Has_drug, Anti_cancer)], by = "Feature", all.x = TRUE)
ex[, Regulator := paste(Feature, Gene) %in% collectri[, paste(source, target)]]
ex[, Kind := factor(fifelse(Anti_cancer %in% TRUE, names(EX_FILLS)[1], fifelse(Has_drug %in% TRUE, names(EX_FILLS)[2],
                                                                                fifelse(Regulator, names(EX_FILLS)[3], names(EX_FILLS)[4]))),
                    levels = names(EX_FILLS))]
# Panel title (italic gene, sample) as a plotmath expression; y key per panel and rank
ex[, Panel := factor(sprintf('italic("%s")~"(%s)"', EX_TARGET_NAMES[Gene], CANCER_LABELS[Context]),
                     levels = EX[, sprintf('italic("%s")~"(%s)"', EX_TARGET_NAMES[Gene], CANCER_LABELS[Context])])]
ex[, Key := factor(paste(Panel, Rank, sep = "|"), levels = rev(paste(rep(levels(Panel), each = N_EX), seq_len(N_EX), sep = "|")))]
# Table saved; bars of share per predictor, 2 x 2 panels; saved 112 x 75 mm
fwrite(ex[order(Panel, Rank), .(Context, Gene, Rank, Feature, Share, Kind)], file.path(SHAP_DIR, "fig8_example_gene_predictors.csv"))
save_panel_to(ggplot(ex, aes(100 * Share, Key, fill = Kind)) + geom_col(width = 0.75) +
                scale_y_discrete(labels = setNames(fifelse(ex$Feature %in% names(EX_RENAME), EX_RENAME[ex$Feature], ex$Feature), as.character(ex$Key))) +
                scale_fill_manual(values = EX_FILLS, name = NULL, drop = TRUE) +
                scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
                facet_wrap(~ Panel, ncol = 2, scales = "free", labeller = label_parsed) +
                labs(x = "Share of the gene's importance (%, mean |SHAP|)", y = NULL) +
                guides(fill = guide_legend(nrow = 1)) +
                theme_template(8) + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 7),
                                             strip.text = element_text(size = 7), strip.clip = "off",
                                             legend.key.size = unit(3, "mm"), legend.box.spacing = unit(1, "mm")),
              file.path(FIG_ROOT, "figures", "main", "Figure_8"), "fig8_example_gene_predictors", 112, 75)
print(ex[order(Panel, Rank), .(Gene, Rank, Feature, Share = round(100 * Share, 2), Kind)])
message("Done")
