# Figure 8b and Supplementary Figure S29 (cancer case studies): genes with an unfavourable prognosis in the Human Protein Atlas (v23)
# that are detected in >= 10% of cells and have >= 1 variable peak within 25 kb of the TSS in a sample, modelled in
# sinonasal squamous cell carcinoma (tumours CA5, CA8; normal mucosa HC1, HC2) and lung adenocarcinoma (tumours T255,
# T264). Random forest test Spearman per gene. Samples or arms without results are left out.
#   (8a: design schematic drawn outside R)
#   b  test Spearman per gene of the three arms, one facet per sample (same genes in every arm) (fig8b_arms_per_sample)
#   S29  target genes per sample, HPA unfavourable and eligible (modelled) (figS_cancer_targets_per_sample)
#   (the final RNA-only SCC tumour-versus-normal panel is assembled in 07_supplementary/01_figS1-S31.R)
# Inputs: models of the first 100 targets (RESULTS/<arm>/results/models) and of the remaining targets
#         (CANCER_REST_TARGETS_2026-11-07/<arm>/results/models); HPA annotation tables (CANCER_TARGETS_2026-10-20/tables)
# Outputs: figures/main/Figure_8/fig8b_arms_per_sample.pdf/png; figures/supplementary/Figure_8/figS_cancer_targets_per_sample;
#          tables/main/fig8_source_data.csv (also read by 07_supplementary/01_figS1-S31.R for S30)
# Usage: Rscript 05_cancer/03_fig8_cancer.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(ggrepel))

# Figure and table output folders; results of the remaining targets; base font size (pt)
OUT_DIR <- file.path(FIG_ROOT, "figures", "main", "Figure_8")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
REST_ROOT <- file.path(RESULTS_ROOT, "CANCER_REST_TARGETS_2026-11-07")
BASE <- 7
# Sample display names; cancer prefix -> HPA table name
SAMPLES <- c(Squamous_Carcinoma_CA5 = "SCC tumor CA5", Squamous_Carcinoma_CA8 = "SCC tumor CA8",
             Squamous_Carcinoma_HC1 = "SCC normal HC1", Squamous_Carcinoma_HC2 = "SCC normal HC2",
             LUAD_T255 = "LUAD tumor T255", LUAD_T264 = "LUAD tumor T264")
CANCER <- c(Squamous_Carcinoma = "Sinonasal_SCC", LUAD = "LUAD")
ARM_COLOURS <- FEATURE_ARM_COLOURS  # shared arm colours (figure_utils.R)
title_theme <- theme(plot.title = element_text(face = "bold", size = BASE + 1))

# Random forest test Spearman per gene of one arm and sample: first 100 targets and the remaining targets
ARM_PATHS <- list(`RNA only` = c("scRNA_only", "pca/k20/all_expr_det10pct/rf100_seed123/Cancer_targets/aggregated_metrics.csv"),
                  `RNA + ATAC` = c("scRNA_scATAC", "pca_lsi/k20/w250kb_all_expr_det10pct/rf100_seed123/peak_approach/Cancer_targets/all_genes_combined_metrics.csv"),
                  `ATAC only` = c("scATAC_only", "lsi/k20/w250kb/rf100_seed123/peak_approach/Cancer_targets/aggregated_metrics.csv"))
read_arm <- function(arm, sample) {
  # Metrics files of both runs that exist (NULL if none)
  p <- ARM_PATHS[[arm]]
  files <- file.path(c(RESULTS_ROOT, REST_ROOT), p[1], "results/models/LINEAR_AND_TREE_BASED", sample, p[2])
  files <- files[file.exists(files)]
  if (!length(files)) return(NULL)
  # Random forest test rows with a finite score, one per gene
  bind_rows(lapply(files, read.csv)) %>% dplyr::filter(Model == "RandomForest", Split == "Test", is.finite(Spearman)) %>%
    distinct(Gene, .keep_all = TRUE) %>% transmute(Sample_id = sample, Arm = arm, Gene = as.character(Gene), Spearman)
}
# All samples and arms; genes per sample and arm in the log
metrics <- bind_rows(lapply(names(SAMPLES), function(s) bind_rows(lapply(names(ARM_PATHS), read_arm, sample = s)))) %>%
  mutate(Sample = factor(SAMPLES[Sample_id], levels = SAMPLES), Arm = factor(Arm, levels = names(ARM_COLOURS)))
message("Genes per sample and arm:"); print(table(metrics$Sample, metrics$Arm))

# Genes modelled in all three arms of a sample, wide by arm
wide <- metrics %>% group_by(Sample_id, Gene) %>% dplyr::filter(n_distinct(Arm) == 3) %>% ungroup() %>%
  tidyr::pivot_wider(names_from = Arm, values_from = Spearman) %>% mutate(Gain = `RNA + ATAC` - `RNA only`)
write.csv(wide, file.path(TABLE_DIR, "fig8_source_data.csv"), row.names = FALSE)

# S29  targets per sample: HPA unfavourable genes of the cancer and the eligible (modelled) genes of the sample
annot <- bind_rows(lapply(CANCER, function(ca) read.csv(file.path(RESULTS_ROOT, "CANCER_TARGETS_2026-10-20", "tables",
                                                              paste0(ca, "_HPA_unfavourable_annotated.csv"))) %>% mutate(Cancer = ca)))
# Per sample: HPA genes of its cancer, and those detected in >= 10% of cells with >= 1 variable peak
counts <- bind_rows(lapply(names(SAMPLES), function(s) {
  a <- annot %>% dplyr::filter(Cancer == CANCER[[names(CANCER)[startsWith(s, names(CANCER))]]])
  pct <- a[[paste0("Pct_detected_", s)]]; peaks <- a[[paste0("N_variable_peaks_", s)]]
  tibble(Sample_id = s, `HPA unfavourable` = nrow(a), `Eligible (modelled)` = sum(!is.na(pct) & pct >= 10 & !is.na(peaks) & peaks >= 1))
})) %>% tidyr::pivot_longer(-Sample_id, names_to = "Stage", values_to = "Genes") %>%
  mutate(Stage = factor(Stage, levels = c("HPA unfavourable", "Eligible (modelled)")), Sample = factor(SAMPLES[Sample_id], levels = SAMPLES))
# Paired bars with counts on top; saved 110 x 70 mm
save_panel_to(ggplot(counts, aes(Sample, Genes, fill = Stage)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
                geom_text(aes(label = Genes), position = position_dodge(width = 0.8), vjust = -0.3, size = 1.8, family = FONT) +
                scale_fill_manual(values = c("#dfc27d", "#8c510a"), name = NULL) +
                scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
                labs(x = NULL, y = "Genes") +
                theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top"),
              supp_dir(8), "figS_cancer_targets_per_sample", 110, 70)

# b  three arms per sample on the same genes
long <- wide %>% tidyr::pivot_longer(names(ARM_COLOURS), names_to = "Arm", values_to = "Spearman") %>%
  mutate(Arm = factor(Arm, levels = names(ARM_COLOURS)), Sample = factor(SAMPLES[Sample_id], levels = SAMPLES))
# Box statistics per sample and arm; gene count label per sample
stats <- template_box_stats(long, Spearman, Sample, Arm) %>% mutate(x = as.integer(Arm), fill = as.character(Arm))
n_genes <- wide %>% count(Sample_id) %>% mutate(Sample = factor(SAMPLES[Sample_id], levels = SAMPLES), label = paste0("n = ", n))
# Boxes per arm, one facet per sample, y from -0.5 to 1; saved 180 x 60 mm
save_panel_to(ggplot() + geom_hline(yintercept = 0, colour = INK_MUTED, linewidth = 0.25) +
                template_box_layers(stats, width = 0.65, fill_values = ARM_COLOURS) +
                geom_text(data = n_genes, aes(x = 2, y = -0.45, label = label), size = 7 / .pt, family = FONT, colour = INK_SECONDARY) +
                scale_x_continuous(breaks = 1:3, labels = names(ARM_COLOURS), expand = expansion(add = 0.5)) +
                facet_wrap(~ Sample, nrow = 1, drop = FALSE) + coord_cartesian(ylim = c(-0.5, 1)) +
                labs(x = NULL, y = "Test Spearman per gene\n(random forest)") +
                theme_template(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none"),
              OUT_DIR, "fig8b_arms_per_sample", 180, 60)


message("Done")
