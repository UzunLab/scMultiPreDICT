# Quality control of every sample of the manuscript (internal benchmark, embryo time course, cross-sample test samples,
# external benchmark, cancer samples): per-cell QC metrics of the cells kept (and of the removed cells where the pre-QC
# metrics were saved), the thresholds of the run that produced each object, and a check that every kept cell lies within them.
# Threshold sources: QC summaries and filter summaries written by the runs, the BMMC export script, the external source
# scripts, for the embryo and SCC samples their step-01 configs (which match the QC summaries where both exist), for
# lung and heart paper_pipeline/dataset_preparation/06_lung_source.R / 09_heart_settings.R, for LUAD
# 15_luad_qc_filter.R (Source column: original script names, mapped in dataset_preparation/README.md).
# ATAC counts differ by sample: lung and heart count Tn5 insertions in 5 kb tiles, LUAD counts in its MACS2 peaks,
# the others count in the peaks of their input matrix (Note column of the threshold table).
# Outputs: tables/qc/supp_table_qc_thresholds.csv     thresholds, cells before/after QC and the source of each record
#          tables/qc/supp_table_qc_metric_summary.csv  median and range of each metric in the kept cells
#          tables/qc/qc_threshold_check.csv            kept cells outside a threshold (should be 0)
#          tables/qc/qc_per_cell_metrics.csv.gz        per-cell metrics of every sample and whether the cell was kept
# Usage: Rscript 01_data_qc/01_qc_tables.R   (run as a job: reads the post-QC objects)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(SeuratObject); library(tidyr) })

QC_TABLE_DIR <- file.path(FIG_ROOT, "tables", "qc")
QC_FIG_DIR <- file.path(FIG_ROOT, "figures", "qc")
dir.create(QC_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
OLD <- file.path(RESULTS_ROOT, "scRNA_scATAC/data/processed")
PBMC_DIR <- file.path(SOURCE_ROOT, "Human_PBMC_Dataset/Peak_Approach/scRNA_scATAC/data/processed/seurat_obj/Human_PBMC_Dataset")
EXT <- file.path(RESULTS_ROOT, "DATASET_PREP_EXTERNAL_2026-11-02")
ENCODE_PREP <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-11-06")
LUAD_PREP <- file.path(RESULTS_ROOT, "DATASET_PREP_2026-10-19", "luad")
SCC <- c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8", "Squamous_Carcinoma_HC1", "Squamous_Carcinoma_HC2")
METRICS <- c(RNA_counts = "RNA counts", RNA_genes = "Genes detected", Percent_mt = "% mitochondrial",
             ATAC_counts = "ATAC fragments", TSS_enrichment = "TSS enrichment", Nucleosome_signal = "Nucleosome signal")
GROUP_ORDER <- c("Internal", "Time course", "Cross-sample", "External", "Cancer")

# Samples: label, group, where the per-cell metrics come from
SAMPLES <- tribble(
  ~Sample,            ~Label,                  ~Group,
  "E7.5_rep2",        "Embryo E7.5 rep2",      "Internal",
  "MOUSE_BRAIN",      "Mouse brain",           "Internal",
  "PBMC_10K_D1",      "PBMC donor 1",          "Internal",
  "BMMC_s4d1",        "BMMC s4d1",             "Internal",
  "HUMAN_HEART_RV",   "Human heart (right ventricle)", "Internal",
  "HUMAN_LUNG",       "Human lung",            "Internal",
  "E8.0_rep1",       "Embryo E8.0 rep1",      "Time course",
  "E8.5_rep1",        "Embryo E8.5 rep1",      "Time course",
  "E8.75_rep1",       "Embryo E8.75 rep1",     "Time course",
  "E7.5_rep1",        "Embryo E7.5 rep1",      "Cross-sample",
  "PBMC_10K_D2",      "PBMC donor 2",          "Cross-sample",
  "BMMC_s4d8",        "BMMC s4d8",             "Cross-sample",
  "MOUSE_KIDNEY",     "Mouse kidney",          "External",
  "HUMAN_LIVER_D623", "Human liver",           "External",
  "HUMAN_BRAIN_10K",  "Human brain",           "External",
  "Squamous_Carcinoma_CA5", "SCC tumour CA5",  "Cancer",
  "Squamous_Carcinoma_CA8", "SCC tumour CA8",  "Cancer",
  "Squamous_Carcinoma_HC1", "SCC normal HC1",  "Cancer",
  "Squamous_Carcinoma_HC2", "SCC normal HC2",  "Cancer",
  "LUAD_T255",        "LUAD tumour T255",      "Cancer",
  "LUAD_T264",        "LUAD tumour T264",      "Cancer")

# Thresholds of the run that produced each object (NA = not filtered on), with the record they come from
TH <- tribble(
  ~Sample, ~RNA_counts_min, ~RNA_counts_max, ~RNA_genes_min, ~RNA_genes_max, ~Percent_mt_max, ~ATAC_counts_min, ~ATAC_counts_max, ~TSS_min, ~Nucleosome_max, ~Other, ~Source,
  "E7.5_rep2",   1500, 30000, 1000, 5000, 35, 1500,  80000, 3,   1.5, "",                                     "step-01 config; matches QC summary",
  "E7.5_rep1",   2000, 50000, 1000, 6000, 25, 1500, 100000, 4,   1.5, "",                                     "step-01 config; matches QC summary",
  "E8.0_rep1",   3000, 40000, 2000, 7000, 20, 1000, 100000, 4,   1.4, "",                                     "step-01 config",
  "E8.5_rep1",   1500, 40000, 1000, 6000, 25, 1500, 100000, 4,   1.6, "",                                     "step-01 config",
  "E8.75_rep1",  4800, 50000, 2500, 8000, 20, 2000, 130000, 4,   1.2, "",                                     "step-01 config",
  "PBMC_10K_D1",  500,  9000,  500, 3200, 15, 4000,  90000, 4,   1.2, "",                                     "Step_031 config; matches QC summary",
  "PBMC_10K_D2", 1000, 25000,  500, 6000, 15, 1800, 100000, 1,   2.0, "",                                     "Step_030 (PBMC_10K_D2_Tcells) thresholds; match QC summary",
  "MOUSE_BRAIN", 1000, 25000,  500, 5000, 10,  500,  24000, 3,   1.0, "",                                     "preprocessing.R run config; per-cell pass flags reproduce 14,128 cells",
  "BMMC_s4d1",    400,  6000,  300, 3000,  7,  400,  20000, NA,  1.3, "reads in peaks >= 35%",                "BMMC export script (authors' QC metrics)",
  "BMMC_s4d8",    400,  6000,  300, 3000,  7,  400,  20000, NA,  1.3, "reads in peaks >= 35%",                "BMMC export script (authors' QC metrics)",
  "HUMAN_LIVER_D623", 1000, 50000, 500, 8000, 10, 1000, 40000, 2.5, 1.5, "donor-623 singlets (demuxlet and souporcell)", "external source script",
  "MOUSE_KIDNEY",   1000, 60000, 500, 9000,  5, 1000, 60000, 2,   1.0, "",                                     "external source script",
  "HUMAN_BRAIN_10K", 1000, 100000, 500, 12000, 5, 1000, 100000, 2.5, 1.0, "",                                  "external source script",
  "HUMAN_LUNG",      1000,  40000, 500,  9000, 5, 2000, 200000, 2,   1.5, "",                                  "39_lung_source.R",
  "HUMAN_HEART_RV",  1000,  40000, 500,  9000, 5, 2000, 200000, 2,   1.5, "",                                  "45_encode_tissue_settings.R (same as lung)",
  "Squamous_Carcinoma_CA5", 500, 22000, 500, 8000, 10, 1000, 80000, 2, 1.5, "",                               "step-01 config; recomputed metrics reproduce the kept cells",
  "Squamous_Carcinoma_CA8", 500, 20000, 500, 4800, 10,  200,  9000, 1, 1.0, "",                               "step-01 config; recomputed metrics reproduce the kept cells",
  "Squamous_Carcinoma_HC1", 500, 21000, 500, 5500, 10,  800, 80000, 1, 0.8, "",                               "step-01 config; recomputed metrics reproduce the kept cells",
  "Squamous_Carcinoma_HC2", 500, 20000, 500, 5000, 10,  800, 80000, 1, 0.8, "",                               "step-01 config; recomputed metrics reproduce the kept cells",
  "LUAD_T255",        500,  50000, 500,  8000, 15,  500,  30000, 2,   1.5, "",                                  "08_luad_qc_filter.R",
  "LUAD_T264",        500,  50000, 500,  8000, 15,  500,  30000, 2,   1.5, "",                                  "08_luad_qc_filter.R")

# Per-cell metrics in the common column names, with whether the cell was kept
std <- function(m, kept, sample) {
  tibble(Sample = sample, Kept = kept, RNA_counts = m$nCount_RNA, RNA_genes = m$nFeature_RNA, Percent_mt = m$percent.mt,
         ATAC_counts = m$nCount_ATAC, TSS_enrichment = m$TSS.enrichment, Nucleosome_signal = m$nucleosome_signal)
}
meta_of <- function(path) readRDS(path)@meta.data
PRE_DIR <- file.path(QC_TABLE_DIR, "prefilter")
verified <- read.csv(file.path(PRE_DIR, "prefilter_verification.csv"))
# Embryo and PBMC donor 1: recomputed pre-filter metrics of every cell where they reproduce the kept cells exactly
# (tables/qc/prefilter/, on Zenodo), kept = cells of the saved object; otherwise the object's kept cells only
objects <- c(setNames(file.path(OLD, "splits", c("E7.5_rep2", "E7.5_rep1", "E8.0_rep1", "E8.5_rep1", "E8.75_rep1"),
                                paste0(c("E7.5_rep2", "E7.5_rep1", "E8.0_rep1", "E8.5_rep1", "E8.75_rep1"), "_seurat_obj_with_splits.rds")),
                      c("E7.5_rep2", "E7.5_rep1", "E8.0_rep1", "E8.5_rep1", "E8.75_rep1")),
             PBMC_10K_D1 = file.path(PBMC_DIR, "Human_PBMC_With_Cell_Annotations_Multiome_processed.rds"))
cells <- list()
for (s in names(objects)) {
  meta <- meta_of(objects[[s]])
  if (isTRUE(verified$Identical[verified$Sample == s])) {
    m <- read.delim(file.path(PRE_DIR, paste0(s, "_prefilter_qc.tsv")), check.names = FALSE)
    cells[[s]] <- std(m, m$barcode %in% rownames(meta), s)
  } else {
    cells[[s]] <- std(meta, TRUE, s)
  }
}
# PBMC donor 2: metadata of all cells before QC, kept = cells after QC
before <- read.csv(file.path(PBMC_DIR, "PBMC_10K_D2_Tcells_metadata_before_qc.csv"), row.names = 1)
after <- read.csv(file.path(PBMC_DIR, "PBMC_10K_D2_Tcells_metadata_after_qc.csv"), row.names = 1)
cells$PBMC_10K_D2 <- std(before, rownames(before) %in% rownames(after), "PBMC_10K_D2")
# Mouse brain: pre-filter metrics of every cell saved by the run, kept = its pass flag
brain <- read.csv(file.path(SOURCE_ROOT, "Mouse_Brain/data/processed/qc_plots/MOUSE_BRAIN_qc_metrics_before.csv.gz"))
cells$MOUSE_BRAIN <- std(brain, brain$passes_qc, "MOUSE_BRAIN")
# BMMC: the authors' QC metrics of every cell of the batch (fragments not available, so no TSS enrichment)
bmmc <- read.delim(file.path(QC_TABLE_DIR, "bmmc_s4d1_s4d8_obs_qc.tsv"))
for (b in c("s4d1", "s4d8")) {
  o <- bmmc[bmmc$batch == b, ]
  th <- TH[TH$Sample == paste0("BMMC_", b), ]
  kept <- with(o, GEX_n_genes >= th$RNA_genes_min & GEX_n_genes <= th$RNA_genes_max & GEX_pct_counts_mt <= th$Percent_mt_max &
                  GEX_n_counts >= th$RNA_counts_min & GEX_n_counts <= th$RNA_counts_max & ATAC_nCount_peaks >= th$ATAC_counts_min &
                  ATAC_nCount_peaks <= th$ATAC_counts_max & ATAC_nucleosome_signal <= th$Nucleosome_max & ATAC_reads_in_peaks_frac >= 0.35)
  cells[[paste0("BMMC_", b)]] <- tibble(Sample = paste0("BMMC_", b), Kept = kept, RNA_counts = o$GEX_n_counts, RNA_genes = o$GEX_n_genes,
                                        Percent_mt = o$GEX_pct_counts_mt, ATAC_counts = o$ATAC_nCount_peaks, TSS_enrichment = NA_real_,
                                        Nucleosome_signal = o$ATAC_nucleosome_signal)
}
# External samples: QC metrics of every cell, kept = cells of the label file written after QC
for (s in c("HUMAN_LIVER_D623", "MOUSE_KIDNEY", "HUMAN_BRAIN_10K")) {
  sub <- c(HUMAN_LIVER_D623 = "liver", MOUSE_KIDNEY = "kidney", HUMAN_BRAIN_10K = "brain")[[s]]
  m <- read.delim(file.path(EXT, sub, paste0(s, "_qc_metrics.tsv")))
  kept <- m$barcode %in% read.delim(file.path(EXT, "labels", paste0(s, "_celltype_labels.tsv")))$barcode
  cells[[s]] <- std(m, kept, s)
}
# Lung and heart: QC metrics of every cell, kept = cells of the label file written after QC
for (s in c("HUMAN_LUNG", "HUMAN_HEART_RV")) {
  sub <- c(HUMAN_LUNG = "lung", HUMAN_HEART_RV = "heart_rv")[[s]]
  m <- read.delim(file.path(ENCODE_PREP, sub, paste0(s, "_qc_metrics.tsv")))
  kept <- m$barcode %in% read.delim(file.path(ENCODE_PREP, "labels", paste0(s, "_celltype_labels.tsv")))$barcode
  cells[[s]] <- std(m, kept, s)
}
# LUAD: QC metrics of every cell of both tumours, kept = the QC-passing barcodes of each tumour
luad <- read.csv(file.path(LUAD_PREP, "LUAD_qc_metrics_per_cell.csv"))
for (t in c("T255", "T264")) {
  m <- luad[luad$Sample == t, ]
  kept <- m$Cell %in% readLines(file.path(LUAD_PREP, sprintf("LUAD_%s_qc_cells.txt", t)))
  cells[[paste0("LUAD_", t)]] <- std(m, kept, paste0("LUAD_", t))
}
# SCC: recomputed pre-filter metrics of every cell (tables/qc/prefilter/, on Zenodo: they reproduce the kept cells exactly),
# kept = cells of the step-01 run (its split table)
verified_scc <- read.csv(file.path(PRE_DIR, "prefilter_verification_scc.csv"))
for (s in SCC) {
  if (!isTRUE(verified_scc$Identical[verified_scc$Sample == s])) stop("Recomputed metrics of ", s, " do not reproduce its kept cells")
  m <- read.delim(file.path(PRE_DIR, paste0(s, "_prefilter_qc.tsv")), check.names = FALSE)
  kept <- m$barcode %in% read.csv(file.path(OLD, "splits", s, "cell_data_splits.csv"))$cell_barcode
  cells[[s]] <- std(m, kept, s)
}
cells <- bind_rows(cells) %>% left_join(SAMPLES, by = "Sample")
# Per-cell metrics of every sample, with whether the cell was kept (read by 01_data_qc/02_figS_qc.R)
data.table::fwrite(cells, file.path(QC_TABLE_DIR, "qc_per_cell_metrics.csv.gz"))

# Kept cells outside a threshold, per sample and metric (a record that does not describe the object shows up here)
long <- cells %>% pivot_longer(names(METRICS), names_to = "Metric", values_to = "Value")
th_long <- TH %>% dplyr::select(-Other, -Source) %>% pivot_longer(-Sample, names_to = "key", values_to = "Threshold") %>%
  separate(key, c("Metric", "Bound"), sep = "_(?=(min|max)$)") %>%
  mutate(Metric = recode(Metric, TSS = "TSS_enrichment", Nucleosome = "Nucleosome_signal"))
check <- long %>% dplyr::filter(Kept, !is.na(Value)) %>% inner_join(th_long %>% dplyr::filter(!is.na(Threshold)), by = c("Sample", "Metric"),
                                                                     relationship = "many-to-many") %>%
  mutate(Outside = ifelse(Bound == "min", Value < Threshold, Value > Threshold)) %>%
  group_by(Sample, Metric, Bound, Threshold) %>% summarise(Kept_cells = n(), Outside = sum(Outside), .groups = "drop")
write.csv(check, file.path(QC_TABLE_DIR, "qc_threshold_check.csv"), row.names = FALSE)

# Table: thresholds, cells before (where all cells' metrics exist) and after QC, and the record
counts <- cells %>% group_by(Sample) %>% summarise(Cells_after_QC = sum(Kept),
                                                   Cells_before_QC = ifelse(all(Kept), NA_integer_, n()), .groups = "drop")
# Samples with only kept cells: cells before QC from the QC summaries, or the barcodes of the raw 10x matrix (E8 samples)
known_before <- c(E7.5_rep2 = 13181, E7.5_rep1 = 8936, PBMC_10K_D1 = 10970, E8.0_rep1 = 6598, E8.5_rep1 = 10903, E8.75_rep1 = 3892)
fill <- is.na(counts$Cells_before_QC) & counts$Sample %in% names(known_before)
counts$Cells_before_QC[fill] <- known_before[counts$Sample[fill]]
thresholds <- SAMPLES %>% left_join(counts, by = "Sample") %>% left_join(TH, by = "Sample") %>%
  # Embryo objects without verified pre-filter metrics store RNA counts after the 10% gene filter, so a few kept cells fall below the RNA minimum applied before it
  mutate(Note = ifelse(Sample %in% names(objects) & !Sample %in% verified$Sample[verified$Identical] & grepl("^E[0-9]", Sample),
                       "RNA counts and genes in the object are after the 10% gene filter (QC used all genes)", ""),
         Note = ifelse(Sample %in% c("HUMAN_LUNG", "HUMAN_HEART_RV"), "ATAC counts: Tn5 insertions in 5 kb genome tiles (about 2 per fragment)",
                       ifelse(startsWith(Sample, "LUAD_"), "ATAC counts: counts in the sample's MACS2 peaks", Note)))
write.csv(thresholds, file.path(QC_TABLE_DIR, "supp_table_qc_thresholds.csv"), row.names = FALSE)
metric_summary <- long %>% dplyr::filter(Kept, !is.na(Value)) %>% group_by(Sample, Metric) %>%
  summarise(Median = median(Value), Min = min(Value), Max = max(Value), .groups = "drop")
write.csv(metric_summary, file.path(QC_TABLE_DIR, "supp_table_qc_metric_summary.csv"), row.names = FALSE)

print(as.data.frame(counts))
print(as.data.frame(check %>% dplyr::filter(Outside > 0)))
