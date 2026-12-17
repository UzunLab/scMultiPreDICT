# Builds the cancer target gene lists from Human Protein Atlas (HPA v23) unfavourable prognostic genes.
#   1. HPA genes flagged "prognostic - unfavorable" for the cancer (log-rank p < 0.001 in TCGA, as published by HPA),
#      ranked by p-value.
#   2. Eligibility in every tumour sample of the cancer, with the same rules as the pipeline's other targets:
#      detected in >= 10% of QC cells (gene kept by the QC gene filter) and >= 1 variable ATAC peak
#      (FindTopFeatures q5 on training cells) within +/- 25 kb of the TSS. Detection in normal samples is reported only.
#      (The benchmark targets use >= 5 peaks; tumour CA8 has 43k peaks, so >= 5 leaves only 8 genes.)
#   3. The 100 eligible genes with the smallest p-value are the targets.
#   4. Druggability annotation: approved drug in DGIdb from ChEMBL mechanism-of-action records with a defined
#      interaction type, or HPA protein class "FDA approved drug targets". Guide to Pharmacology rows are not used:
#      in DGIdb they map drugs to unrelated genes (e.g. BTK inhibitors to EFNB2, ALK inhibitors to HBEGF).
# Inputs are downloaded by 01_download_external_data.sh. Usage: Rscript 02_build_cancer_target_lists.R

# Packages for tables, Seurat/Signac and genomic ranges
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
  library(Seurat); library(Signac); library(GenomicRanges); library(GenomeInfoDb)
})

# Folder variables (scmp_path) from dataset_preparation/paths.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "dataset_preparation", "paths.R"))
# Output, resource and splits folders, code checkout, number of targets, TSS window, minimum variable peaks, peak cutoff and DGIdb sources
OUT_DIR <- file.path(scmp_path("SCMP_RESULTS_ROOT"), "CANCER_TARGETS_2026-10-20")
RESOURCES <- file.path(scmp_path("SCMP_DATA_ROOT"), "CANCER_TARGET_RESOURCES")
SPLITS_DIR <- file.path(scmp_path("SCMP_RESULTS_ROOT"), "scRNA_scATAC/data/processed/splits")
REPO_DIR <- scmp_path("SCMP_REPO")
N_TARGETS <- 100
WINDOW_KB <- 25
MIN_PEAKS <- 1
PEAK_QUANTILE <- "q5"
MECHANISM_SOURCES <- c("ChEMBL")
# Cancer -> HPA cancer name, tumour samples (eligibility) and normal samples (reported only)
CANCERS <- list(
  Sinonasal_SCC = list(hpa = "head and neck cancer",
                       tumour = c("Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8"),
                       normal = c("Squamous_Carcinoma_HC1", "Squamous_Carcinoma_HC2")),
  LUAD = list(hpa = "lung cancer", tumour = c("LUAD_T255", "LUAD_T264"), normal = character(0))
)

# One gene-level range per gene (TSS fix shared with the pipeline)
source(file.path(REPO_DIR, "shared", "R", "gene_annotation_utils.R"))
# Create the output folders
dir.create(file.path(OUT_DIR, "tables"), showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "targets"), showWarnings = FALSE)

# HPA unfavourable prognostic genes with their p-value
pathology <- read_tsv(file.path(RESOURCES, "HPA_v23", "pathology.tsv"), show_col_types = FALSE)
unfavourable <- pathology %>% filter(!is.na(`prognostic - unfavorable`)) %>%
  transmute(Cancer = Cancer, Ensembl = Gene, Gene = `Gene name`, HPA_p = `prognostic - unfavorable`)

# HPA FDA-approved drug targets
hpa_classes <- read_tsv(file.path(RESOURCES, "HPA_v23", "proteinatlas.tsv"), show_col_types = FALSE,
                        col_select = c(Ensembl, `Protein class`))
fda_targets <- hpa_classes$Ensembl[grepl("FDA approved drug targets", hpa_classes$`Protein class`)]

# Approved drugs per gene from DGIdb mechanism-of-action sources with a defined interaction type
dgidb_file <- sort(Sys.glob(file.path(RESOURCES, "DGIdb", "interactions_*.tsv")), decreasing = TRUE)[1]
dgidb <- read_tsv(dgidb_file, show_col_types = FALSE, col_types = cols(.default = "c")) %>%
  filter(approved == "TRUE", interaction_source_db_name %in% MECHANISM_SOURCES,
         !is.na(interaction_type), interaction_type != "NULL") %>%
  group_by(gene_name) %>%
  summarise(DGIdb_approved_drugs = paste(sort(unique(drug_name)), collapse = "; "),
            DGIdb_anti_neoplastic = any(anti_neoplastic == "TRUE"), .groups = "drop")

# Detection, peak count and eligibility of every gene in one sample
sample_eligibility <- function(ds) {
  obj <- readRDS(file.path(SPLITS_DIR, ds, paste0(ds, "_seurat_obj_with_splits.rds")))
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
  # Percent of QC cells with at least one count, for genes kept by the QC gene filter
  detection <- tibble(Gene = rownames(counts), Pct_detected = 100 * Matrix::rowMeans(counts > 0))
  # Variable ATAC peaks on training cells, as in target selection
  train <- obj[, obj$data_split == "train"]
  DefaultAssay(train) <- "ATAC"
  train <- FindTopFeatures(train, assay = "ATAC", min.cutoff = PEAK_QUANTILE, verbose = FALSE)
  variable_peaks <- VariableFeatures(train)
  peaks <- granges(train[["ATAC"]])
  names(peaks) <- rownames(train[["ATAC"]])
  peaks <- peaks[variable_peaks]
  # TSS windows of the annotated genes
  annotation <- Annotation(train[["ATAC"]])
  seqlevelsStyle(annotation) <- seqlevelsStyle(peaks)
  genes <- collapse_to_gene_ranges(annotation[!is.na(annotation$gene_name)])
  windows <- promoters(genes, upstream = WINDOW_KB * 1000, downstream = WINDOW_KB * 1000)
  # Variable peaks per gene window
  n_peaks <- tibble(Gene = windows$gene_name, N_variable_peaks = countOverlaps(windows, peaks, ignore.strand = TRUE))
  rm(obj, train); invisible(gc())
  # Join detection and peak counts; genes without a window have 0 peaks
  full_join(detection, n_peaks, by = "Gene") %>%
    mutate(Sample = ds, N_variable_peaks = coalesce(N_variable_peaks, 0L),
           Detected = !is.na(Pct_detected), Eligible = Detected & N_variable_peaks >= MIN_PEAKS)
}

# Annotate, check and select the targets of each cancer
summary_rows <- list()
for (cancer in names(CANCERS)) {
  cfg <- CANCERS[[cancer]]
  # HPA unfavourable genes of this cancer, ranked by p-value, with druggability
  genes <- unfavourable %>% filter(Cancer == cfg$hpa) %>% arrange(HPA_p) %>%
    mutate(HPA_rank = row_number(), HPA_FDA_drug_target = Ensembl %in% fda_targets) %>%
    left_join(dgidb, by = c("Gene" = "gene_name")) %>%
    mutate(DGIdb_has_approved_drug = !is.na(DGIdb_approved_drugs),
           DGIdb_anti_neoplastic = coalesce(DGIdb_anti_neoplastic, FALSE),
           Druggable = HPA_FDA_drug_target | DGIdb_has_approved_drug)

  samples <- c(cfg$tumour, cfg$normal)
  # Eligibility needs the split objects (training cells); until they exist the target file is provisional
  splits_ready <- length(samples) > 0 &&
    all(file.exists(file.path(SPLITS_DIR, samples, paste0(samples, "_seurat_obj_with_splits.rds"))))
  if (splits_ready) {
    # Detection and peak counts per sample, one column per sample
    elig <- bind_rows(lapply(samples, sample_eligibility)) %>% filter(Gene %in% genes$Gene)
    wide <- elig %>% select(Gene, Sample, Pct_detected, N_variable_peaks, Eligible) %>%
      pivot_wider(names_from = Sample, values_from = c(Pct_detected, N_variable_peaks, Eligible))
    genes <- genes %>% left_join(wide, by = "Gene")
    # Eligible in every tumour sample
    tumour_cols <- paste0("Eligible_", cfg$tumour)
    genes$Eligible_all_tumours <- Reduce(`&`, lapply(tumour_cols, function(cl) coalesce(genes[[cl]], FALSE)))
    genes <- genes %>% mutate(Target = Eligible_all_tumours & cumsum(Eligible_all_tumours) <= N_TARGETS)
  } else {
    # Samples not split yet: every HPA gene is a provisional target so the configs load; rerun after step 02
    genes <- genes %>% mutate(Eligible_all_tumours = NA, Target = TRUE)
    message(cancer, ": split objects missing, writing a PROVISIONAL target file with all ", nrow(genes), " HPA genes")
  }
  # Save the annotated table and the target list
  write_csv(genes, file.path(OUT_DIR, "tables", paste0(cancer, "_HPA_unfavourable_annotated.csv")))
  if (any(genes$Target %in% TRUE)) {
    writeLines(genes$Gene[genes$Target %in% TRUE], file.path(OUT_DIR, "targets", paste0(cancer, "_targets.txt")))
  }
  # Counts of each cancer
  summary_rows[[cancer]] <- tibble(
    Cancer = cancer, HPA_cancer = cfg$hpa, HPA_unfavourable = nrow(genes),
    Eligible_all_tumours = sum(genes$Eligible_all_tumours %in% TRUE), Targets = sum(genes$Target %in% TRUE),
    Targets_druggable = sum(genes$Target %in% TRUE & genes$Druggable),
    Targets_not_druggable = sum(genes$Target %in% TRUE & !genes$Druggable),
    Largest_target_p = if (any(genes$Target %in% TRUE)) max(genes$HPA_p[genes$Target %in% TRUE]) else NA,
    Status = ifelse(splits_ready, "final", "provisional (rerun after step 02)"))
}
# Save and print the summary
summary <- bind_rows(summary_rows)
write_csv(summary, file.path(OUT_DIR, "tables", "cancer_target_summary.csv"))
print(as.data.frame(summary))
