# Model rankings per context (Figures 2 and 3): the box plots show each model's spread but can hide which model is best
# in each context. Per context, models are ranked by their median test Spearman over the context's genes (1 = best).
#   rank tiles    rows = contexts, columns = models (ordered by mean rank at that level), tile = rank (ties averaged);
#                 whole tissues and cell types as separate panels (cell types grouped by tissue); descriptive
#   rank summary  the ranks tested in 02_main_benchmark/19_stats_feature_sets.R: per sample, the ranks of its populations averaged and re-ranked (points), and
#                 the average over samples with its 95% bootstrap interval (diamond and bar, stats_model_ranking.csv);
#                 shaded band = within one Nemenyi critical difference of the best average rank; whole tissues and cell
#                 types side by side, models ordered by average rank within each level
# Arms: RNA only (Figure 2, fig2_source_data.csv from 02_main_benchmark/04_fig2_rna_only.R) and ATAC only with called peaks (Figure 3, fig3_source_data.csv
# from 02_main_benchmark/06_fig3_atac_only.R) for the tiles; the rank summary uses the per-gene test metrics as 02_main_benchmark/19_stats_feature_sets.R does (load_test_metrics) and stops if
# its average ranks differ from stats_model_ranking.csv.
# Outputs: figures/supplementary/Figure_2/figS_rna_model_rank_{tiles_tissues,tiles_celltypes,summary}.pdf/png,
#          figures/supplementary/Figure_3/figS_atac_model_rank_{tiles_tissues,tiles_celltypes,summary}.pdf/png;
#          tables/main/model_ranks.csv
# Usage: Rscript 02_main_benchmark/10_model_rankings.R   (after 02_main_benchmark/04_fig2_rna_only.R and 02_main_benchmark/06_fig3_atac_only.R)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages(library(data.table))

BASE <- 7
TABLE_DIR <- file.path(FIG_ROOT, "tables", "main")
LEVELS <- c(Tissue = "Whole tissues", `Cell type` = "Cell types")
title_theme <- theme(plot.title = element_text(face = "bold", size = BASE + 1))

# Median per context and model, and the rank of each model within its context
ranks_of <- function(file, arm, filter = NULL) {
  d <- fread(file.path(TABLE_DIR, file))
  if (!is.null(filter)) d <- d[eval(filter)]
  m <- d[is.finite(Spearman), .(Median = median(Spearman)), by = .(Dataset, Tissue, Level, Label, Model_label)]
  m[, `:=`(Rank = frank(-Median, ties.method = "average"), N_models = .N), by = Dataset][, Arm := arm]
  m[, Level := factor(LEVELS[Level], levels = LEVELS)]
  m[, Context := ifelse(Level == "Whole tissues", Tissue, Label)]
  m[]
}
ranks <- rbind(ranks_of("fig2_source_data.csv", "RNA only"),
               ranks_of("fig3_source_data.csv", "ATAC only (peaks)", quote(Approach == "Peaks")))
fwrite(ranks, file.path(TABLE_DIR, "model_ranks.csv"))
tissue_levels <- levels(INTERNAL_CONTEXTS$Tissue)

# Rank tiles of one arm and level
rank_tiles <- function(arm, level) {
  d <- ranks[Arm == arm & Level == level]
  order_m <- d[, .(Mean = mean(Rank)), by = Model_label][order(Mean), Model_label]
  d[, `:=`(Model_label = factor(Model_label, levels = order_m), Tissue = factor(Tissue, levels = tissue_levels))]
  d[, Context := factor(Context, levels = rev(unique(Context[order(Tissue, Context)])))]
  n <- max(d$N_models)
  p <- ggplot(d, aes(Model_label, Context, fill = Rank)) + geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = format(Rank, drop0trailing = TRUE), colour = Rank <= 3), size = 2, family = FONT) +
    scale_fill_gradient(low = "#3f007d", high = "#efedf5", limits = c(1, n), breaks = c(1, n), name = "Rank") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = sprintf("%s: model rank per %s", arm, ifelse(level == "Whole tissues", "whole tissue", "cell type"))) +
    theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 0), panel.border = element_blank(),
                                 axis.ticks = element_blank(), legend.position = "right") + title_theme
  if (level == "Cell types") p <- p + facet_grid(Tissue ~ ., scales = "free_y", space = "free_y", switch = "y") +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, size = BASE - 0.5))
  p
}

# Sample-level ranks as tested in 02_main_benchmark/19_stats_feature_sets.R: per population, models ranked by median test Spearman (ties averaged); per sample,
# the ranks of its populations averaged and re-ranked (whole tissues: one population per sample)
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
pops <- as.data.table(INTERNAL_CONTEXTS)[, .(Dataset, Sample = as.character(Parent), Level = as.character(Level))]
labels <- setNames(as.character(MODEL_INFO$Label), MODEL_INFO$Model)
sample_ranks <- function(a) {
  m <- as.data.table(load_test_metrics(a, root = T1000_ROOT, datasets = pops$Dataset))[is.finite(Spearman)]
  med <- merge(m[, .(Median = median(Spearman)), by = .(Dataset, Model)], pops, by = "Dataset")
  med[, {
    w <- dcast(.SD, Sample + Dataset ~ Model, value.var = "Median"); w <- w[complete.cases(w)]
    r <- t(apply(-as.matrix(w[, -(1:2)]), 1, rank, ties.method = "average"))
    rs <- t(apply(rowsum(r, w$Sample) / as.vector(table(w$Sample)[sort(unique(w$Sample))]), 1, rank, ties.method = "average"))
    data.table(Sample = rep(rownames(rs), ncol(rs)), Model = rep(colnames(rs), each = nrow(rs)), Rank = as.vector(rs))
  }, by = Level]
}
stats_rank <- fread(file.path(FIG_ROOT, "tables", "supplementary", "stats", "stats_model_ranking.csv"))

# Rank summary of one arm: sample-level ranks (points), their average with its bootstrap interval (diamond and bar) and
# the Nemenyi critical difference from 02_main_benchmark/19_stats_feature_sets.R, both levels
rank_summary <- function(arm, a) {
  d <- sample_ranks(a)
  s <- stats_rank[Set == sub(" \\(peaks\\)", "", arm)]
  # The averages drawn must be those tested in 02_main_benchmark/19_stats_feature_sets.R
  chk <- merge(d[, .(Mean = mean(Rank)), by = .(Level, Model)], s[, .(Level, Model, Average_rank)], by = c("Level", "Model"))
  if (nrow(chk) != nrow(s) || any(abs(chk$Mean - chk$Average_rank) > 1e-9)) stop("sample-level ranks differ from stats_model_ranking.csv for ", arm)
  s <- s[, .(Level = factor(LEVELS[Level], levels = LEVELS), Model_label = labels[Model], Mean = Average_rank,
             Lo = Rank_CI_low, Hi = Rank_CI_high, CD = Nemenyi_CD)][order(Level, Mean)]
  d[, `:=`(Level = factor(LEVELS[Level], levels = LEVELS), Model_label = labels[Model])]
  # Models ordered by average rank within each level (Key = level|model, labels show the model only)
  s[, Key := factor(paste(Level, Model_label, sep = "|"), levels = paste(Level, Model_label, sep = "|"))]
  d[, Key := factor(paste(Level, Model_label, sep = "|"), levels = levels(s$Key))]
  # Band from the best average rank to best + CD: models whose diamond lies inside are not distinguishable from the best
  band <- s[, .(Best = min(Mean), CD = CD[1]), by = Level]
  ggplot(d, aes(Key, Rank)) +
    geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = Best, ymax = Best + CD), inherit.aes = FALSE,
              fill = "#e7f1fb", colour = NA) +
    geom_point(position = position_jitter(width = 0.18, height = 0.08, seed = 1), size = 0.9, shape = 21, fill = "white",
               colour = INK_SECONDARY, stroke = 0.3) +
    geom_errorbar(data = s, aes(x = Key, ymin = Lo, ymax = Hi), inherit.aes = FALSE, width = 0, linewidth = 0.4, colour = INK) +
    geom_point(data = s, aes(y = Mean, fill = Model_label), shape = 23, size = 2.6, colour = INK, stroke = 0.3) +
    scale_fill_manual(values = MODEL_COLOURS, guide = "none") +
    scale_x_discrete(labels = function(k) sub("^[^|]*\\|", "", k)) +
    scale_y_reverse(breaks = seq_len(8), expand = expansion(add = c(0.3, 0.3))) +
    facet_wrap(~ Level, nrow = 1, scales = "free_x") +
    labs(x = NULL, y = "Rank in each sample (1 = best)") +
    theme_template(BASE) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# RNA only: supplementary to Figure 2; ATAC only: supplementary to Figure 3
for (a in list(list(arm = "RNA only", key = "rna", out = supp_dir(2), tag = "figS_rna"),
               list(arm = "ATAC only (peaks)", key = "atac", out = supp_dir(3), tag = "figS_atac"))) {
  out <- a$out
  save_panel_to(rank_tiles(a$arm, "Whole tissues"), out, paste0(a$tag, "_model_rank_tiles_tissues"), 110, 45)
  save_panel_to(rank_tiles(a$arm, "Cell types"), out, paste0(a$tag, "_model_rank_tiles_celltypes"), 120, 115)
  save_panel_to(rank_summary(a$arm, a$key), out, paste0(a$tag, "_model_rank_summary"), 150, 60)
}
print(ranks[, .(Mean_rank = round(mean(Rank), 2), Best_in = sum(Rank == 1)), by = .(Arm, Level, Model_label)][order(Arm, Level, Mean_rank)])
message("Done")
