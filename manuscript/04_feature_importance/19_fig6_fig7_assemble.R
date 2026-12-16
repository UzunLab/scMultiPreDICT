# Draft assembly of Figure 6 (RNA-only models) or Figure 7 (ATAC-only models): the saved panels (PNG) placed on one page
# with panel letters. Panels are drawn at their slot size, so each is placed at 100% (scale 1; a panel that does not
# fit is shrunk, keeping its aspect ratio, top-left aligned). Layout (mm, page PAGE_W wide), panels in reading order:
#   Figure 6  a shared predictors, whole tissues; b shared predictors, featured cell types; c regulator recovery
#             (AUROC / random, AUPRC / random); d known regulator-target pairs (right of c); GO processes of the
#             shared predictors in the supplement
#   Figure 7  a cCRE class by peak rank; b known motifs in the top peaks; c peak maps, whole tissues; d peak maps,
#             featured cell types
# Inputs: figures/main/Figure_6/fig6_*.png (04_feature_importance/17_fig6_panels.R, 04_feature_importance/10_figS_go_grid.R) or figures/main/Figure_7_ATAC/fig7_*.png (04_feature_importance/18_fig7_panels.R, 04_feature_importance/16_fig7_motifs.R), or $FIG6_IN
# Outputs: fig6_assembled_draft.pdf/png or fig7_assembled_draft.pdf/png next to the panels, or in $FIG6_OUT
# Usage: Rscript 04_feature_importance/19_fig6_fig7_assemble.R [6|7]

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(png); library(grid) })

FIGURE <- c(commandArgs(TRUE), "6")[1]
FIG6 <- Sys.getenv("FIG6_IN", unset = file.path(FIG_ROOT, "figures", "main", if (FIGURE == "6") "Figure_6" else "Figure_7_ATAC"))
FIG6_OUT <- Sys.getenv("FIG6_OUT", unset = FIG6)
dir.create(FIG6_OUT, recursive = TRUE, showWarnings = FALSE)
NAME <- paste0("fig", FIGURE, "_assembled_draft")
DPI_SAVED <- 600
PAGE_W <- 180
GAP <- 3
LETTER_SIZE <- 10
# Slots: panel letter, file, left x, top y, slot width and height (mm from the page's top-left corner)
slots <- if (FIGURE == "6") data.frame(
  letter = letters[1:4],
  file = c("fig6_shared_predictors_tissues", "fig6_shared_predictors_featured", "fig6_regulator_recovery",
           "fig6_known_regulator_pairs"),
  x = c(0, 0, 0, 100),
  y = c(0, 58, 111, 111),
  w = c(180, 180, 100, 80),
  h = c(55, 50, 120, 120), stringsAsFactors = FALSE) else data.frame(
  letter = letters[1:4],
  file = c("fig7_atac_peak_class", "fig7_motifs", "fig7_peak_maps_tissues", "fig7_peak_maps_featured"),
  x = c(0, 0, 0, 0),
  y = c(0, 53, 128, 183),
  w = c(180, 180, 180, 180),
  h = c(50, 72, 52, 62), stringsAsFactors = FALSE)
panel_png <- function(f) file.path(FIG6, paste0(f, ".png"))
# Margin around the panels so that the panel letters stay on the page
MARGIN <- 4
slots$x <- slots$x + MARGIN
slots$y <- slots$y + MARGIN
PAGE_W <- PAGE_W + MARGIN
PAGE_H <- max(slots$y + slots$h)

draw <- function() {
  grid.newpage()
  pushViewport(viewport(width = unit(PAGE_W, "mm"), height = unit(PAGE_H, "mm")))
  for (i in seq_len(nrow(slots))) {
    s <- slots[i, ]
    img <- readPNG(panel_png(s$file))
    # Fit inside the slot, keeping the aspect ratio
    asp <- dim(img)[1] / dim(img)[2]
    w <- min(s$w, s$h / asp); h <- w * asp
    grid.raster(img, x = unit(s$x, "mm"), y = unit(PAGE_H - s$y, "mm"), width = unit(w, "mm"), height = unit(h, "mm"),
                just = c("left", "top"), interpolate = TRUE)
    grid.text(s$letter, x = unit(s$x - 1, "mm"), y = unit(PAGE_H - s$y + 1, "mm"), just = c("left", "top"),
              gp = gpar(fontface = "bold", fontsize = LETTER_SIZE, fontfamily = FONT))
    slots$scale[i] <<- w / (dim(img)[2] / DPI_SAVED * 25.4)
  }
  popViewport()
}
slots$scale <- NA_real_
# Devices as in save_panel_to (figure_utils.R), which find Arial
cairo_pdf(file.path(FIG6_OUT, paste0(NAME, ".pdf")), width = PAGE_W / 25.4, height = PAGE_H / 25.4)
draw(); invisible(dev.off())
ragg::agg_png(file.path(FIG6_OUT, paste0(NAME, ".png")), width = PAGE_W, height = PAGE_H, units = "mm", res = 300, background = "white")
draw(); invisible(dev.off())
slots$saved_width_mm <- NA
for (i in seq_len(nrow(slots))) slots$saved_width_mm[i] <- round(dim(readPNG(panel_png(slots$file[i])))[2] / DPI_SAVED * 25.4)
print(transform(slots[, c("letter", "file", "w", "saved_width_mm", "scale")], scale = round(scale, 2)))
message("Page ", PAGE_W, " x ", PAGE_H, " mm. Done")
