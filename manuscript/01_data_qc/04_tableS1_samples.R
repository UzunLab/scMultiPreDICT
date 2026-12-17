# Supplementary Table S1: samples and cell populations of the main analysis, the cross-sample and developmental-stage
# analyses and the cancer case studies.
#   Samples      source and accession, species, genome, cells before and after quality control, QC thresholds
#   Populations  cells, training/validation/test cells and target genes of each analyzed population
# Split cells: rows of one target gene's prediction files (RNA-only random forest). Target genes: genes with an RNA-only
# random forest test score; cross-sample rows also give the genes of the transfer trained on that population (Figure 5).
# Inputs: tables/qc/supp_table_qc_thresholds.csv (01_data_qc/01_qc_tables.R), TARGETS1000 and cancer model results, tables/main/fig5_source_data.csv
# Outputs: tables/supplementary/final/Supplementary_Table_S1_samples.csv, Supplementary_Table_S1_populations.csv
# Usage: Rscript 01_data_qc/04_tableS1_samples.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

# Results of the 1,000-target runs; output folder of the final supplementary tables
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
OUT_DIR <- file.path(FIG_ROOT, "tables", "supplementary", "final")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Samples: analysis, tissue, species, genome, source and accession
SAMPLES <- fread(text = "
Sample|Analysis|Tissue|Species|Genome|Source|Accession
E7.5_rep2|Main analysis|Mouse embryo (E7.5, replicate 2)|Mouse|mm10|Mouse embryo multiome time course|GEO GSE205117
MOUSE_BRAIN|Main analysis|Mouse brain|Mouse|mm10|10x Genomics public dataset (mouse brain, nuclei isolation comparison)|10x Genomics
PBMC_10K_D1|Main analysis|Human PBMC (donor 1)|Human|hg38|10x Genomics public dataset (10k PBMC Multiome, Chromium X)|10x Genomics
HUMAN_HEART_RV|Main analysis|Human heart right ventricle|Human|hg38|ENCODE (donor ENCDO411EVD)|ATAC ENCSR588PEE; RNA ENCSR060ZXZ
HUMAN_LUNG|Main analysis|Human lung|Human|hg38|ENCODE (donor ENCDO528BHB)|ATAC ENCSR083HFN; RNA ENCSR225OII
E7.5_rep1|Cross-sample|Mouse embryo (E7.5, replicate 1)|Mouse|mm10|Mouse embryo multiome time course|GEO GSE205117
PBMC_10K_D2|Cross-sample|Human PBMC (donor 2)|Human|hg38|10x Genomics public dataset (PBMC, granulocytes removed by sorting)|10x Genomics
E8.0_rep1|Developmental stages|Mouse embryo (E8.0, replicate 1)|Mouse|mm10|Mouse embryo multiome time course|GEO GSE205117
E8.5_rep1|Developmental stages|Mouse embryo (E8.5, replicate 1)|Mouse|mm10|Mouse embryo multiome time course|GEO GSE205117
E8.75_rep1|Developmental stages|Mouse embryo (E8.75, replicate 1)|Mouse|mm10|Mouse embryo multiome time course|GEO GSE205117
Squamous_Carcinoma_CA5|Cancer|Sinonasal SCC tumor CA5|Human|hg38|Sinonasal squamous cell carcinoma and normal mucosa|GEO GSE277797
Squamous_Carcinoma_CA8|Cancer|Sinonasal SCC tumor CA8|Human|hg38|Sinonasal squamous cell carcinoma and normal mucosa|GEO GSE277797
Squamous_Carcinoma_HC1|Cancer|Sinonasal normal mucosa HC1|Human|hg38|Sinonasal squamous cell carcinoma and normal mucosa|GEO GSE277797
Squamous_Carcinoma_HC2|Cancer|Sinonasal normal mucosa HC2|Human|hg38|Sinonasal squamous cell carcinoma and normal mucosa|GEO GSE277797
LUAD_T255|Cancer|Lung adenocarcinoma tumor T255|Human|hg38|Lung adenocarcinoma, two tumors in one multiome library|GEO GSE304587
LUAD_T264|Cancer|Lung adenocarcinoma tumor T264|Human|hg38|Lung adenocarcinoma, two tumors in one multiome library|GEO GSE304587
", sep = "|")

# QC thresholds and cell numbers of each sample (01_data_qc/01_qc_tables.R)
th <- fread(file.path(FIG_ROOT, "tables", "qc", "supp_table_qc_thresholds.csv"))
samples <- merge(SAMPLES[, Order := .I], th[, !c("Label", "Group", "Source")], by = "Sample", all.x = TRUE, sort = FALSE)
if (samples[, any(is.na(Cells_after_QC))]) stop("Sample without QC thresholds: ", paste(samples[is.na(Cells_after_QC), Sample], collapse = ", "))
setorder(samples, Order)
# Samples sheet: description, cell numbers and QC thresholds with display column names
samples_out <- samples[, .(Analysis, Sample, Tissue, Species, Genome, Source, Accession,
                           `Cells before QC` = Cells_before_QC, `Cells after QC` = Cells_after_QC,
                           `RNA counts min` = RNA_counts_min, `RNA counts max` = RNA_counts_max,
                           `Genes detected min` = RNA_genes_min, `Genes detected max` = RNA_genes_max,
                           `Mitochondrial % max` = Percent_mt_max, `ATAC counts min` = ATAC_counts_min,
                           `ATAC counts max` = ATAC_counts_max, `TSS enrichment min` = TSS_min,
                           `Nucleosome signal max` = Nucleosome_max, `ATAC counts measure` = fifelse(is.na(Note) | Note == "", "Counts in the peaks of the input matrix", Note))]

# Populations of the 1,000-target runs: main analysis (INTERNAL_CONTEXTS), cross-sample and developmental stages
# Display names of the cell-type suffixes outside INTERNAL_CONTEXTS
CT_NAMES <- c(All = "Whole tissue", Bcell = "B cells", Mono = "Monocytes", NK = "NK cells", Tcells = "T cells",
              FMH = "Forebrain/midbrain/hindbrain", NMP = "Neuromesodermal progenitors")
# Sample of a dataset: the longest sample name it starts with
sample_of <- function(ds) vapply(ds, function(d) { s <- SAMPLES$Sample[startsWith(d, SAMPLES$Sample)]; if (length(s)) s[which.max(nchar(s))] else NA_character_ }, "")
# Population of a dataset: the suffix after its sample, renamed or with underscores as spaces
pop_label <- function(ds, sample) {
  ct <- sub("^_", "", substring(ds, nchar(sample) + 1))
  ct[ct == ""] <- "All"
  ifelse(ct %in% names(CT_NAMES), CT_NAMES[ct], gsub("_", " ", ct))
}
# Populations with RNA-only model results (BMMC not part of the manuscript), with their sample and display name; main-analysis
# cell types take their label from INTERNAL_CONTEXTS
t1000_ds <- list.dirs(file.path(T1000, "scRNA_only/results/models/LINEAR_AND_TREE_BASED"), full.names = FALSE, recursive = FALSE)
pops <- data.table(Dataset = t1000_ds[!grepl("^BMMC", t1000_ds)])
pops[, Sample := sample_of(Dataset)]
pops <- pops[!is.na(Sample)]
pops[, Population := pop_label(Dataset, Sample)]
pops[, Population := fifelse(Dataset %in% INTERNAL_CONTEXTS$Dataset & Population != "Whole tissue",
                             as.character(INTERNAL_CONTEXTS$Label[match(Dataset, INTERNAL_CONTEXTS$Dataset)]), Population)]

# Cells per split: rows of the first target gene's prediction files
split_cells <- function(gene_dir) {
  n <- vapply(c("train", "val", "test"), function(s) {
    f <- file.path(gene_dir, paste0("predictions_", s, ".csv")); if (file.exists(f)) nrow(fread(f)) else NA_integer_ }, integer(1))
  data.table(Train = n[["train"]], Validation = n[["val"]], Test = n[["test"]])
}
# Cells per split of the 1,000-target populations: split step summary (shared by the three feature sets)
split_summary <- function(ds) {
  s <- fread(file.path(T1000, "scRNA_scATAC/data/processed/splits", ds, "split_summary.csv"))
  data.table(Train = s[split == "train", n_cells], Validation = s[split == "validation", n_cells], Test = s[split == "test", n_cells])
}
# Train, validation and test cells of each population
pops <- pops[, split_summary(Dataset), by = .(Dataset, Sample, Population)]
# Check against the rows of one RNA-only prediction file set, where the population has its own run
pred <- pops[, {
  dir <- Sys.glob(file.path(T1000, "scRNA_only/results/models/LINEAR_AND_TREE_BASED", Dataset, arm_subpath("rna")))[1]
  g <- if (is.na(dir)) NA_character_ else list.dirs(dir, recursive = FALSE)[1]
  if (is.na(g)) data.table(Train = NA_integer_, Validation = NA_integer_, Test = NA_integer_) else split_cells(g)
}, by = Dataset]
chk_split <- merge(pops[, .(Dataset, Train, Validation, Test)], pred, by = "Dataset", suffixes = c("", "_pred"))[!is.na(Train_pred)]
message("Split summary equals prediction rows in ", chk_split[, sum(Train == Train_pred & Validation == Validation_pred & Test == Test_pred)],
        " of ", nrow(chk_split), " populations with predictions")
# Target genes: genes with an RNA-only random forest test score
tg <- as.data.table(load_test_metrics("rna", root = T1000, datasets = pops$Dataset))[
  Model == "RandomForest", .(`Target genes` = uniqueN(Gene)), by = Dataset]
pops <- merge(pops, tg, by = "Dataset", all.x = TRUE)

# Genes of each cross-sample transfer, by the population it was trained on (Figure 5, random forest, RNA only)
f5 <- fread(file.path(FIG_ROOT, "tables", "main", "fig5_source_data.csv"))
cross <- f5[Model == "RandomForest" & Predictors == "RNA only" & Split == "Within sample", .(`Target genes (transfer)` = uniqueN(Gene)), by = .(Dataset = Train)]
pops <- merge(pops, cross, by = "Dataset", all.x = TRUE)

# Cancer samples: one population each; splits from one RNA-only prediction file set, target genes = selected genes
# (HPA unfavorable, detected in >= 10% of cells, >= 1 variable peak within 25 kb), as Supplementary Figure S29 (05_cancer/03_fig8_cancer.R)
# Result folders of the cancer runs (first 100 targets and remaining targets), the model subfolder, and the target-table
# prefix of each cancer
CANCER_ROOTS <- c(RESULTS_ROOT, file.path(RESULTS_ROOT, "CANCER_REST_TARGETS_2026-11-07"))
CANCER_SUB <- "pca/k20/all_expr_det10pct/rf100_seed123/Cancer_targets"
CANCER <- c(Squamous_Carcinoma = "Sinonasal_SCC", LUAD = "LUAD")
# Number of selected target genes of a cancer sample (detected in >= 10% of cells and >= 1 variable peak)
selected_genes <- function(s) {
  a <- fread(file.path(RESULTS_ROOT, "CANCER_TARGETS_2026-10-20", "tables",
                       paste0(CANCER[[names(CANCER)[startsWith(s, names(CANCER))]]], "_HPA_unfavourable_annotated.csv")))
  pct <- a[[paste0("Pct_detected_", s)]]; peaks <- a[[paste0("N_variable_peaks_", s)]]
  sum(!is.na(pct) & pct >= 10 & !is.na(peaks) & peaks >= 1)
}
# One row per cancer sample: split cells from its first model folder that exists, and its selected target genes
cancer <- rbindlist(lapply(SAMPLES[Analysis == "Cancer", Sample], function(s) {
  dirs <- file.path(CANCER_ROOTS, "scRNA_only/results/models/LINEAR_AND_TREE_BASED", s, CANCER_SUB)
  dirs <- dirs[dir.exists(dirs)]
  cbind(data.table(Dataset = s, Sample = s, Population = "Whole sample"),
        split_cells(list.dirs(dirs[1], recursive = FALSE)[1]), data.table(`Target genes` = selected_genes(s)))
}))
pops <- rbind(pops, cancer, fill = TRUE)

# Order: analysis and sample as the sample sheet, whole tissue first, then cell types alphabetically
pops <- merge(pops, samples[, .(Sample, Analysis, Order)], by = "Sample")
pops[, Level := fifelse(Population %in% c("Whole tissue", "Whole sample"), "Whole tissue", "Cell type")]
pops[, Cells := Train + Validation + Test]
setorder(pops, Order, -Level, Population)
pops_out <- pops[, .(Analysis, Sample, Population, Level, Cells, Train, Validation, Test, `Target genes`, `Target genes (transfer)`)]

# Checks: whole-tissue cells equal cells after QC; 29 main-analysis populations
chk <- merge(pops[Level == "Whole tissue", .(Sample, Cells)], samples[, .(Sample, Cells_after_QC)], by = "Sample")
print(chk[, .(Sample, Cells, Cells_after_QC, Match = Cells == Cells_after_QC)])
message("Main-analysis populations: ", pops[Analysis == "Main analysis", .N])

# The two sheets of Table S1, also printed to the log
fwrite(samples_out, file.path(OUT_DIR, "Supplementary_Table_S1_samples.csv"))
fwrite(pops_out, file.path(OUT_DIR, "Supplementary_Table_S1_populations.csv"))
print(samples_out[, 1:9]); print(pops_out, nrows = 200)
message("Done")
