# Supplementary Figure S21 (Hallmark and Reactome panels): MSigDB Hallmark and Reactome over-representation of the recurring top RNA predictors (RNA-only random forest SHAP),
# with the design of the GO analysis (04_feature_importance/08_go_frequent_predictors.R): per internal population, its frequent predictors
# (100 most frequent among the targets' top 20, ties kept) against its predictor pool as background (clusterProfiler
# enricher, Benjamini-Hochberg); gene sets of MIN_GS-MAX_GS genes in the pool. Mouse populations use msigdbr's mouse
# ortholog gene sets. Two predictor versions as in 04_feature_importance/08_go_frequent_predictors.R (all predictors; without RP and MT genes).
# Figure per collection (all predictors): grid as in 04_feature_importance/10_figS_go_grid.R (columns populations grouped by tissue, rows the TOP_SETS sets with
# the lowest FDR of each population, sets sharing more than MAX_JACCARD of their enriched genes with a kept set dropped;
# colour = fold enrichment, size = -log10 FDR; grey columns: populations not analysed).
# Inputs: tables/shap/go_frequent_predictors/internal_frequent_predictors.csv (04_feature_importance/08_go_frequent_predictors.R); one
#         shap_values_raw.rds per population (its predictor pool)
# Outputs: tables/shap/msigdb_frequent_predictors/internal_<hallmark|reactome>_terms.csv (every tested set);
#          supplementary Figure_6/figS_<hallmark|reactome>_frequent_predictors_internal_grid.pdf/png (or FIG_OUT)
# Usage: Rscript 04_feature_importance/09_msigdb_frequent_predictors.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(clusterProfiler); library(msigdbr) })

# FDR threshold, gene-set size range, sets shown per population, overlap limit, label wrap width, base font size (pt)
FDR_MAX <- 0.05
MIN_GS <- 10
MAX_GS <- 500
TOP_SETS <- 3
MAX_JACCARD <- 0.5
WRAP <- 45
BASE <- 8
# Results folder; table and figure output folders
T1000 <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
TAB <- file.path(FIG_ROOT, "tables", "shap", "msigdb_frequent_predictors")
FIG <- Sys.getenv("FIG_OUT", unset = supp_dir(6))
dir.create(TAB, recursive = TRUE, showWarnings = FALSE); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
MOUSE <- c("E7.5_rep2", "MOUSE_BRAIN")
# msigdbr collection and subcollection of each figure, with its title label
COLLECTIONS <- list(hallmark = list(collection = "H", subcollection = NULL, label = "MSigDB Hallmark"),
                    reactome = list(collection = "C2", subcollection = "CP:REACTOME", label = "Reactome pathways"))
# Caption text for the targets; ribosomal protein or mitochondrial gene test
TARGET_NOTE <- "all targets"
is_rp_mt <- function(g) grepl("^(RPL|RPS|RPLP)[0-9]|^MT-", toupper(g))

# Frequent predictors of 08_go_frequent_predictors.R
sel <- fread(file.path(FIG_ROOT, "tables", "shap", "go_frequent_predictors", "internal_frequent_predictors.csv"))
# Populations in figure order (tissue, whole tissue first) with their column label
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level = as.character(Level), Label = as.character(Label))]
pops[, Tissue := factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS))]
pops <- pops[order(Tissue, Level != "Tissue", Label)]
pops[, Column := factor(ifelse(Level == "Tissue", "Whole tissue", Label), levels = unique(ifelse(Level == "Tissue", "Whole tissue", Label)))]
# Populations with frequent predictors; predictor pool of a population (features of its first SHAP file)
contexts <- pops[Context %in% sel$Context, Context]
pool_of <- function(ctx) {
  f <- Sys.glob(file.path(T1000, "scRNA_only/results/shap_analysis", ctx, "pca/k20/hvg1000/RandomForest/HVG/*/shap_values_raw.rds"))[1]
  unique(readRDS(f)$feature_names)
}
pools <- setNames(lapply(contexts, pool_of), contexts)
# Numeric value of a "k/n" ratio string
ratio <- function(x) vapply(strsplit(x, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]), 0)

for (key in names(COLLECTIONS)) {
  cl <- COLLECTIONS[[key]]
  # Gene sets as term-to-gene tables, human and mouse
  t2g <- lapply(c(human = "Homo sapiens", mouse = "Mus musculus"), function(sp) {
    m <- if (is.null(cl$subcollection)) msigdbr(species = sp, collection = cl$collection) else
      msigdbr(species = sp, collection = cl$collection, subcollection = cl$subcollection)
    unique(as.data.table(m)[, .(gs_name, gene_symbol)])
  })
  res <- list()
  for (ctx in contexts) {
    # Species of the population
    sp <- if (any(startsWith(ctx, MOUSE))) "mouse" else "human"
    for (version in c("All predictors", "Without RP and MT genes")) {
      # Background and tested genes of this version; over-representation, every set kept (cut-offs 1)
      universe <- if (version == "All predictors") pools[[ctx]] else pools[[ctx]][!is_rp_mt(pools[[ctx]])]
      genes <- intersect(sel[Context == ctx & Version == version, Predictor], universe)
      e <- enricher(genes, TERM2GENE = t2g[[sp]], universe = universe, pvalueCutoff = 1, qvalueCutoff = 1,
                    minGSSize = MIN_GS, maxGSSize = MAX_GS)
      if (is.null(e) || !nrow(e@result)) next
      res[[paste(ctx, version)]] <- as.data.table(e@result)[, `:=`(Context = ctx, Version = version)]
    }
  }
  # Fold enrichment and a readable set name; table saved; count of populations with a significant set in the log
  res <- rbindlist(res)[, Fold := ratio(GeneRatio) / ratio(BgRatio)]
  res[, Set := gsub("_", " ", sub("^(HALLMARK|REACTOME)_", "", ID))]
  fwrite(res, file.path(TAB, sprintf("internal_%s_terms.csv", key)))
  message(cl$label, ": ", res[p.adjust < FDR_MAX, uniqueN(Context)], " population-versions with a set at FDR < ", FDR_MAX)

  # Figure: all predictors (the version without RP and MT genes is in the table only)
  for (version in "All predictors") {
    sig <- res[Version == version & p.adjust < FDR_MAX]
    if (!nrow(sig)) next
    # Rows: each population's TOP_SETS sets with the lowest FDR, redundant sets (gene overlap) dropped
    cand <- sig[order(p.adjust), head(.SD, TOP_SETS), by = Context]
    # Enriched genes of each candidate set (all populations), best FDR first; a set kept unless it overlaps a kept one
    genes_of <- sig[Set %in% cand$Set, .(Genes = list(unique(unlist(strsplit(geneID, "/")))), Best = min(p.adjust)), by = Set][order(Best)]
    kept <- character(0)
    for (i in seq_len(nrow(genes_of))) {
      g <- genes_of$Genes[[i]]
      jac <- vapply(kept, function(k) { h <- genes_of$Genes[[match(k, genes_of$Set)]]; length(intersect(g, h)) / length(union(g, h)) }, 0)
      if (!length(jac) || max(jac) <= MAX_JACCARD) kept <- c(kept, genes_of$Set[i])
    }
    # Row order: by population, then FDR; dots for every population where a shown set is significant
    rows <- unique(cand[order(match(Context, pops$Context), p.adjust)][Set %in% kept, Set])
    d <- merge(sig[Set %in% rows], pops, by = "Context")
    d[, Term := factor(stringr::str_wrap(tolower(Set), WRAP), levels = rev(stringr::str_wrap(tolower(rows), WRAP)))]
    # Populations without an enriched set: rows without a value, so every population keeps its column in its tissue
    blank <- pops[!Context %in% d$Context, .(Context, Tissue, Term = factor(levels(d$Term)[1], levels = levels(d$Term)))]
    d <- rbind(d[, .(Context, Tissue, Term, Fold, p.adjust)], blank[, `:=`(Fold = NA_real_, p.adjust = NA_real_)])
    d[, Key := factor(Context, levels = pops$Context)]
    # Populations not analysed: grey column
    pending <- pops[!Context %in% contexts, .(Key = factor(Context, levels = pops$Context), Tissue,
                                              Term = factor(levels(d$Term)[1], levels = levels(d$Term)))]
    # Dot grid: colour = fold enrichment, size = -log10 FDR, one facet per tissue
    g <- ggplot(d, aes(Key, Term)) +
      geom_tile(data = pending, aes(Key, Term), height = Inf, width = 0.9, fill = "grey90", inherit.aes = FALSE) +
      geom_point(aes(colour = Fold, size = -log10(p.adjust)), na.rm = TRUE) +
      scale_x_discrete(labels = setNames(as.character(pops$Column), pops$Context)) +
      scale_size_continuous(range = c(1.2, 4.5), name = expression(-log[10]~FDR)) +
      scale_colour_gradient(low = "#fdcc8a", high = "#b30000", name = "Fold\nenrichment") +
      facet_grid(. ~ Tissue, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = NULL, title = sprintf("%s of recurring top predictors (%s)", cl$label, tolower(version)),
           caption = sprintf(paste0("100 most frequent predictors among the targets' top 20 (RNA only, %s); background: the population's predictors.\n",
                                    "Redundant sets filtered by gene overlap. Empty columns: no enriched set (FDR < %.2f); grey columns: not analysed (SHAP not yet complete)."),
                             TARGET_NOTE, FDR_MAX)) +
      theme_template(BASE) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
            strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = BASE + 1), legend.position = "right")
    # Saved 230 mm wide; height grows with the number of rows
    save_panel_to(g, FIG, sprintf("figS_%s_frequent_predictors_internal_grid", key), 230, 50 + 6.5 * length(rows))
    message("  ", version, ": ", length(rows), " sets shown")
  }
}
message("Done")
