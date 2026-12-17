# Whole-tissue target genes of the target redesign: the union of the target genes selected for its cell types
# (target_genes_hvg_1000.txt from 02b), written as the HVG_GENE_FILE of the tissue configs.
# Outputs: <processed>/target_genes/<tissue>/target_genes_union_celltypes.txt and union_celltypes_summary.csv
# Usage: Rscript 05_union_targets.R

# Folder variables (scmp_path) from dataset_preparation/paths.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "dataset_preparation", "paths.R"))
# Target folder and number of targets per cell type
TARGET_DIR <- file.path(scmp_path("SCMP_RESULTS_ROOT"), "TARGETS1000_2026-10-22/scRNA_scATAC/data/processed/target_genes")
N_TARGETS <- 1000
# Whole tissue and its cell types
TISSUES <- list(
  E7.5_rep2 = c("E7.5_rep2_ExE_ectoderm", "E7.5_rep2_Rostral_neurectoderm", "E7.5_rep2_ExE_endoderm",
                "E7.5_rep2_Nascent_mesoderm", "E7.5_rep2_Mesenchyme"),
  PBMC_10K_D1_All = c("PBMC_10K_D1_Tcells", "PBMC_10K_D1_Mono", "PBMC_10K_D1_NK", "PBMC_10K_D1_Bcell"),
  MOUSE_BRAIN_All = c("MOUSE_BRAIN_Neurons", "MOUSE_BRAIN_Oligodendrocytes", "MOUSE_BRAIN_Astrocytes",
                      "MOUSE_BRAIN_Endothelial", "MOUSE_BRAIN_Microglia"),
  BMMC_s4d1_All = c("BMMC_s4d1_NK", "BMMC_s4d1_CD8pos_T", "BMMC_s4d1_Transitional_B", "BMMC_s4d1_CD14pos_Mono",
                    "BMMC_s4d1_Naive_CD20pos_B"))

for (tissue in names(TISSUES)) {
  # Target genes of each cell type
  files <- file.path(TARGET_DIR, TISSUES[[tissue]], paste0("target_genes_hvg_", N_TARGETS, ".txt"))
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) stop("Target files missing for ", tissue, ":\n", paste(missing, collapse = "\n"))
  # Union of the cell types' targets, saved in the tissue's folder
  targets <- setNames(lapply(files, readLines), TISSUES[[tissue]])
  union_genes <- sort(unique(unlist(targets)))
  out_dir <- file.path(TARGET_DIR, tissue)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(union_genes, file.path(out_dir, "target_genes_union_celltypes.txt"))
  # Targets per cell type, genes shared with no other cell type, and the union size
  summary <- data.frame(context = c(names(targets), tissue),
                        targets = c(lengths(targets), length(union_genes)),
                        unique_to_cell_type = c(sapply(names(targets), function(ct) length(setdiff(targets[[ct]], unlist(targets[names(targets) != ct])))), NA))
  write.csv(summary, file.path(out_dir, "union_celltypes_summary.csv"), row.names = FALSE)
  cat(sprintf("%s: %d union targets from %d cell types\n", tissue, length(union_genes), length(targets)))
}
