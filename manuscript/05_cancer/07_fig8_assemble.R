# Figure 8 draft assembly: the saved Figure 8 panels (PNG) placed on one page with panel letters. Each panel is scaled
# to fit its slot (aspect ratio kept, top-left aligned); panels are drawn at their slot size (scale 1). Layout (mm, page
# PAGE_W wide), panels in reading order:
#   a design schematic (fig8a_schematic.png when present, otherwise an empty dashed box)
#   b predictability of the poor-prognosis genes per sample and arm
#   c 10 most shared predictors per sample, coloured by drug status (left)    d anti-cancer drug targets, tumour vs normal (right)
#   e top 10 predictors of four example genes (left)                         f known regulator-target pairs in the tumours (right)
# Inputs: figures/main/Figure_8/*.png (scripts 05_cancer/03_fig8_cancer.R, 04_feature_importance/06_tf_enrichment.R, 05_cancer/04_druggable_predictors.R, 05_cancer/05_tumor_specific_druggable.R)
# Outputs: figures/main/Figure_8/fig8_assembled_draft.pdf/png
# Usage: Rscript 05_cancer/07_fig8_assemble.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(png); library(grid) })

FIG8 <- file.path(FIG_ROOT, "figures", "main", "Figure_8")
DPI_SAVED <- 600
PAGE_W <- 180
GAP <- 3
LETTER_SIZE <- 10
# Slots: panel letter, file, left x, top y, slot width and height (mm from the page's top-left corner)
L_W <- 112; R_X <- L_W + GAP; R_W <- PAGE_W - R_X
slots <- data.frame(
  letter = letters[1:6],
  file = c("fig8a_schematic", "fig8b_arms_per_sample", "fig8_shared_druggable_predictors",
           "fig8_tumour_normal_drug_targets", "fig8_example_gene_predictors", "fig8_known_regulator_pairs_tumours"),
  x = c(0, 0, 0, R_X, 0, R_X),
  y = c(0, 33, 96, 96, 184, 184),
  w = c(PAGE_W, PAGE_W, L_W, R_W, L_W, R_W),
  h = c(30, 60, 85, 85, 75, 75), stringsAsFactors = FALSE)
# Margin around the panels so that the panel letters stay on the page
MARGIN <- 4
slots$x <- slots$x + MARGIN
slots$y <- slots$y + MARGIN
PAGE_W <- PAGE_W + MARGIN
PAGE_H <- max(slots$y + slots$h)
slots$scale <- NA_real_

draw <- function() {
  grid.newpage()
  pushViewport(viewport(width = unit(PAGE_W, "mm"), height = unit(PAGE_H, "mm")))
  for (i in seq_len(nrow(slots))) {
    s <- slots[i, ]
    f <- file.path(FIG8, paste0(s$file, ".png"))
    if (file.exists(f)) {
      img <- readPNG(f)
      # Fit inside the slot, keeping the aspect ratio
      asp <- dim(img)[1] / dim(img)[2]
      w <- min(s$w, s$h / asp); h <- w * asp
      grid.raster(img, x = unit(s$x, "mm"), y = unit(PAGE_H - s$y, "mm"), width = unit(w, "mm"), height = unit(h, "mm"),
                  just = c("left", "top"), interpolate = TRUE)
      slots$scale[i] <<- w / (dim(img)[2] / DPI_SAVED * 25.4)
    } else {
      # Missing panel (the schematic): dashed box with its name
      grid.rect(x = unit(s$x, "mm"), y = unit(PAGE_H - s$y, "mm"), width = unit(s$w, "mm"), height = unit(s$h, "mm"),
                just = c("left", "top"), gp = gpar(lty = 2, col = "grey60", fill = NA))
      grid.text("Design schematic", x = unit(s$x + s$w / 2, "mm"), y = unit(PAGE_H - s$y - s$h / 2, "mm"),
                gp = gpar(col = "grey50", fontsize = 8, fontfamily = FONT))
    }
    grid.text(s$letter, x = unit(s$x - 1, "mm"), y = unit(PAGE_H - s$y + 1, "mm"), just = c("left", "top"),
              gp = gpar(fontface = "bold", fontsize = LETTER_SIZE, fontfamily = FONT))
  }
  popViewport()
}
# Devices as in save_panel_to (figure_utils.R), which find Arial
cairo_pdf(file.path(FIG8, "fig8_assembled_draft.pdf"), width = PAGE_W / 25.4, height = PAGE_H / 25.4)
draw(); invisible(dev.off())
ragg::agg_png(file.path(FIG8, "fig8_assembled_draft.png"), width = PAGE_W, height = PAGE_H, units = "mm", res = 300, background = "white")
draw(); invisible(dev.off())
print(transform(slots[, c("letter", "file", "w", "h", "scale")], scale = round(scale, 2)))
message("Page ", PAGE_W, " x ", PAGE_H, " mm. Done")
