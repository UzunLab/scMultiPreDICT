# Gene lists of the first ATAC-only SHAP runs, one list per main-analysis population: the N_TOP genes with the highest
# ATAC-only random forest test Spearman (at least MIN_SPEARMAN), and N_RANDOM genes drawn at random from the other
# targets as a contrast group. Its table labels these genes in 02_shap_collect.R (SHAP group).
# Outputs: tables/targets1000_preliminary/shap_genes/<context>.txt (gene list for submit_shap.sh --gene-file)
#          tables/targets1000_preliminary/targets1000_O_shap_gene_selection.csv (gene, group, ATAC-only Spearman)
# Existing lists are kept unchanged (SHAP already ran on them); only contexts without a list get a new one.
# Usage: Rscript 04_feature_importance/03_shap_gene_selection.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))

# Results folder; table and gene-list output folders
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TABLE_DIR <- file.path(FIG_ROOT, "tables", "targets1000_preliminary")
GENE_DIR <- file.path(TABLE_DIR, "shap_genes")
# Top and random genes per population, Spearman threshold for the top group, random seed
N_TOP <- 50
N_RANDOM <- 50
MIN_SPEARMAN <- 0.1
SEED <- 2025
dir.create(GENE_DIR, recursive = TRUE, showWarnings = FALSE)

# Main-analysis populations
contexts <- INTERNAL_CONTEXTS %>% dplyr::select(Dataset, Label, Tissue, Level)
# ATAC-only random forest test Spearman of every target gene
atac <- load_test_metrics("atac", root = T1000_ROOT, datasets = contexts$Dataset) %>%
  filter(Model == "RandomForest", !is.na(Spearman))

selection <- bind_rows(lapply(contexts$Dataset, function(ds) {
  # Population's genes, best first
  m <- atac %>% filter(Dataset == ds) %>% arrange(desc(Spearman))
  # Best ATAC-predicted genes above the threshold
  top <- m %>% filter(Spearman >= MIN_SPEARMAN) %>% slice_head(n = N_TOP) %>% mutate(Group = "Top ATAC")
  # Random contrast genes from the remaining targets
  set.seed(SEED)
  rest <- m %>% filter(!Gene %in% top$Gene)
  random <- rest[sample(nrow(rest), min(N_RANDOM, nrow(rest))), ] %>% mutate(Group = "Random")
  # Both groups; the population's gene-list file
  out <- bind_rows(top, random)
  gene_file <- file.path(GENE_DIR, paste0(ds, ".txt"))
  if (file.exists(gene_file)) {
    # Existing list: its genes, grouped by the rule above
    kept <- readLines(gene_file)
    return(m %>% filter(Gene %in% kept) %>% mutate(Group = ifelse(Gene %in% top$Gene, "Top ATAC", "Random")))
  }
  # No list yet: write the new one (nothing for a population without results)
  if (nrow(m) == 0) return(NULL)
  writeLines(out$Gene, gene_file)
  message("New list: ", ds)
  out
})) %>% left_join(contexts, by = "Dataset") %>% select(Dataset, Label, Tissue, Level, Gene, Group, Spearman)
# Selection table saved
save_table(selection, "targets1000_O_shap_gene_selection")

# Genes per group and the ATAC-only Spearman range of the top group, per context
print(as.data.frame(selection %>% group_by(Level, Label, Group) %>%
  summarise(n = n(), min_rho = round(min(Spearman), 3), median_rho = round(median(Spearman), 3), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Group, values_from = c(n, min_rho, median_rho))))
