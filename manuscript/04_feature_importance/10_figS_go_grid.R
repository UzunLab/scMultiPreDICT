# Supplementary Figure S21 (GO panel): GO biological processes of the recurring top RNA predictors (04_feature_importance/08_go_frequent_predictors.R),
# internal populations, drawn from its saved tables (nothing is recomputed); all predictors:
#   columns  populations, grouped by tissue (whole tissue first, then its cell types); populations without an enriched
#            term are kept as empty columns
#   rows     the union of each population's TOP_TERMS simplified terms with the lowest FDR; across populations, a term
#            sharing more than MAX_JACCARD of its enriched genes with a term already kept (lower FDR first) is dropped
#   dots     every population in which the term is enriched (FDR < 0.05, all tested terms); colour = fold enrichment,
#            size = -log10 FDR
# Inputs: tables/shap/go_frequent_predictors/internal_go_terms.csv, internal_go_terms_simplified.csv
#         (04_feature_importance/08_go_frequent_predictors.R)
# Outputs: <out>/figS_go_frequent_predictors_internal_grid.pdf/png (out: FIG_OUT, default the Figure 6
#          supplementary folder)
# Usage: Rscript 04_feature_importance/10_figS_go_grid.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table) })

# Terms shown per population, FDR threshold, overlap limit, label wrap width, base font size (pt)
TOP_TERMS <- 3
FDR_MAX <- 0.05
MAX_JACCARD <- 0.5
WRAP <- 45
BASE <- 8
# GO tables (input), figure output folder, caption text for the targets
GO_DIR <- file.path(FIG_ROOT, "tables", "shap", "go_frequent_predictors")
OUT <- Sys.getenv("FIG_OUT", unset = supp_dir(6))
TARGET_NOTE <- "all targets"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Fold enrichment from clusterProfiler's GeneRatio and BgRatio ("k/n")
ratio <- function(x) vapply(strsplit(x, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]), 0)
# All tested terms with fold enrichment; simplified significant terms
go <- fread(file.path(GO_DIR, "internal_go_terms.csv"))[, Fold := ratio(GeneRatio) / ratio(BgRatio)]
simple <- fread(file.path(GO_DIR, "internal_go_terms_simplified.csv"))

# Populations in figure order: tissues mouse first, whole tissue before its cell types
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Context = Dataset, Tissue = as.character(Tissue), Level, Label = as.character(Label))]
pops[, Tissue := factor(Tissue, levels = names(INTERNAL_TISSUE_COLOURS))]
pops <- pops[order(Tissue, Level != "Tissue", Label)]
pops[, Column := factor(ifelse(Level == "Tissue", "Whole tissue", Label), levels = unique(ifelse(Level == "Tissue", "Whole tissue", Label)))]
pops[, Key := factor(Context, levels = Context)]

# Figure: all predictors (the version without RP and MT genes is in the tables only)
for (version in "All predictors") {
  # Rows: each population's TOP_TERMS simplified terms with the lowest FDR
  terms <- simple[Version == version][order(p.adjust), head(.SD, TOP_TERMS), by = Context]
  # Row order: by population, then FDR
  rows <- unique(terms[order(match(Context, pops$Context), p.adjust)]$Description)
  # Redundant terms across populations: genes of each term over the populations where it is enriched; terms taken by
  # lowest FDR, a term dropped when its genes overlap a kept term's by more than MAX_JACCARD
  genes_of <- go[Version == version & p.adjust < FDR_MAX & Description %in% rows,
                 .(Genes = list(unique(unlist(strsplit(geneID, "/")))), Best = min(p.adjust)), by = Description][order(Best)]
  kept <- character(0)
  for (i in seq_len(nrow(genes_of))) {
    # Jaccard overlap of this term's genes with each kept term; kept if none exceeds MAX_JACCARD
    g <- genes_of$Genes[[i]]
    jac <- vapply(kept, function(k) { h <- genes_of$Genes[[match(k, genes_of$Description)]]; length(intersect(g, h)) / length(union(g, h)) }, 0)
    if (!length(jac) || max(jac) <= MAX_JACCARD) kept <- c(kept, genes_of$Description[i])
  }
  # Shown terms; dots for every population where a shown term is significant; wrapped labels, first row on top
  rows <- rows[rows %in% kept]
  d <- go[Version == version & p.adjust < FDR_MAX & Description %in% rows]
  d <- merge(d, pops, by = "Context")
  d[, Term := factor(stringr::str_wrap(Description, WRAP), levels = rev(stringr::str_wrap(rows, WRAP)))]
  # Empty columns for populations without an enriched term: rows without a value, then one x order for all rows
  blank <- pops[!Context %in% d$Context, .(Context, Tissue, Term = factor(levels(d$Term)[1], levels = levels(d$Term)))]
  d <- rbind(d[, .(Context, Tissue, Term, Fold, p.adjust)], blank[, `:=`(Fold = NA_real_, p.adjust = NA_real_)])
  d[, Key := factor(Context, levels = pops$Context)]
  # Populations not analysed (SHAP not complete for all their targets): grey column
  pending <- pops[!Context %in% go$Context, .(Key = factor(Context, levels = pops$Context), Tissue,
                                              Term = factor(levels(d$Term)[1], levels = levels(d$Term)))]
  # Dot grid: colour = fold enrichment, size = -log10 FDR, one facet per tissue
  g <- ggplot(d, aes(Key, Term)) +
    geom_tile(data = pending, aes(Key, Term), height = Inf, width = 0.9, fill = "grey90", inherit.aes = FALSE) +
    geom_point(aes(colour = Fold, size = -log10(p.adjust)), na.rm = TRUE) +
    scale_x_discrete(labels = setNames(as.character(pops$Column), pops$Context)) +
    scale_size_continuous(range = c(1.2, 4.5), name = expression(-log[10]~FDR)) +
    scale_colour_gradient(low = "#fdcc8a", high = "#b30000", name = "Fold\nenrichment") +
    facet_grid(. ~ Tissue, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL,
         title = sprintf("GO biological processes of recurring top predictors (%s)", tolower(version)),
         caption = sprintf(paste0("100 most frequent predictors among the targets' top 20 (RNA only, %s); background: the population's predictors.\n",
                                  "Redundant terms filtered by gene overlap. Empty columns: no enriched term (FDR < %.2f); grey columns: not analysed (SHAP not yet complete)."),
                                  TARGET_NOTE, FDR_MAX)) +
    theme_template(BASE) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = BASE + 1),
          legend.position = "right")
  # Saved 230 mm wide; height grows with the number of rows
  save_panel_to(g, OUT, "figS_go_frequent_predictors_internal_grid", 230, 50 + 6.5 * length(rows))
  message(version, ": ", length(rows), " terms, ", uniqueN(d$Context[!is.na(d$Fold)]), " populations with enriched terms")
}
message("Done")
