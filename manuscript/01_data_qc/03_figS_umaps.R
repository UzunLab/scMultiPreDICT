# Supplementary Figure S2: RNA UMAP of each main-analysis whole tissue (cells of its split object), with the modelled cell types
# coloured and labelled and all other cells in grey. UMAP per tissue: log-normalised RNA counts, 2,000 variable genes,
# 30 principal components, seed 42.
# Inputs: TARGETS1000_2026-10-22/scRNA_scATAC/data/processed/splits/<tissue>/<tissue>_seurat_obj_with_splits.rds
# Outputs: tables/qc/umap_internal_tissues.csv.gz (coordinates and cell types; reused when present);
#          figures/supplementary/Figure_1/figS_umap_internal.pdf/png
# Usage: Rscript 01_data_qc/03_figS_umaps.R

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "figure_utils.R"))
suppressPackageStartupMessages({ library(data.table); library(Seurat); library(ggrastr); library(ggrepel); library(patchwork) })

# Results of the 1,000-target runs (split objects) and the saved UMAP table
T1000_ROOT <- file.path(RESULTS_ROOT, "TARGETS1000_2026-10-22")
UMAP_TABLE <- file.path(FIG_ROOT, "tables", "qc", "umap_internal_tissues.csv.gz")
# Cell-type labels of each whole-tissue object for the modelled cell types, with the label shown (as INTERNAL_CONTEXTS)
MODELLED <- list(
  E7.5_rep2 = c(ExE_ectoderm = "ExE ectoderm", ExE_endoderm = "ExE endoderm", Mesenchyme = "Mesenchyme",
                Nascent_mesoderm = "Nascent mesoderm", Rostral_neurectoderm = "Rostral neurectoderm"),
  MOUSE_BRAIN_All = c(Astrocytes = "Astrocytes", `Endothelial cells` = "Endothelial cells", Microglia = "Microglia",
                      Neurons = "Neurons", Oligodendrocytes = "Oligodendrocytes"),
  PBMC_10K_D1_All = c(B_cell = "B cells", Monocyte = "Monocytes", NK_cell = "NK cells", T_cells = "T cells"),
  HUMAN_HEART_RV_All = c(Endothelial = "Endothelial cells", Fibroblasts = "Fibroblasts", Macrophages = "Macrophages",
                         Pericytes = "Pericytes", Ventricular_cardiomyocytes = "Ventricular cardiomyocytes"),
  HUMAN_LUNG_All = c(AT1 = "AT1 cells", AT2 = "AT2 cells", Endothelial = "Endothelial cells", Fibroblasts = "Fibroblasts",
                     Macrophages = "Macrophages"))
# Panel title of each tissue
TITLES <- c(E7.5_rep2 = "Mouse embryo", MOUSE_BRAIN_All = "Mouse brain", PBMC_10K_D1_All = "Human PBMC",
            HUMAN_HEART_RV_All = "Human heart", HUMAN_LUNG_All = "Human lung")
# Colours of the modelled cell types (Okabe-Ito, in the order of MODELLED); other cells
CT_COLOURS <- c("#0072b2", "#e69f00", "#009e73", "#cc79a7", "#d55e00")
OTHER <- "#d9d9d9"

# UMAP coordinates per tissue (computed once and saved)
if (!file.exists(UMAP_TABLE)) {
  um <- rbindlist(lapply(names(MODELLED), function(ds) {
    message("UMAP ", ds)
    # Split object of the tissue; RNA normalisation, 2,000 variable genes, 30 PCs and UMAP
    obj <- readRDS(file.path(T1000_ROOT, "scRNA_scATAC/data/processed/splits", ds, paste0(ds, "_seurat_obj_with_splits.rds")))
    DefaultAssay(obj) <- "RNA"
    obj <- NormalizeData(obj, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
      ScaleData(verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE) |> RunUMAP(dims = 1:30, seed.use = 42, verbose = FALSE)
    # UMAP coordinates and cell-type label of every cell; object freed before the next tissue
    e <- Embeddings(obj, "umap")
    out <- data.table(Dataset = ds, Cell = rownames(e), UMAP1 = e[, 1], UMAP2 = e[, 2], Celltype = as.character(obj$celltype[rownames(e)]))
    rm(obj); invisible(gc())
    out
  }))
  fwrite(um, UMAP_TABLE)
}
um <- fread(UMAP_TABLE)

# UMAP panel of one tissue
panel <- function(ds) {
  d <- um[Dataset == ds]
  m <- MODELLED[[ds]]
  # Modelled cell types by display label, all other cells "Other" (drawn first, underneath)
  d[, Group := factor(fifelse(Celltype %in% names(m), m[Celltype], "Other"), levels = c(unname(m), "Other"))]
  setorder(d, -Group)
  # Label position: the densest point of each cell type (2D kernel density mode), so split clusters are labelled on cells
  mode2d <- function(x, y) { k <- MASS::kde2d(x, y, n = 100); i <- which(k$z == max(k$z), arr.ind = TRUE)[1, ]; list(UMAP1 = k$x[i[1]], UMAP2 = k$y[i[2]]) }
  cent <- d[Group != "Other", mode2d(UMAP1, UMAP2), by = Group]
  # Points rasterised at 300 dpi, cell-type labels repelled from each other, title with the number of cells
  ggplot(d, aes(UMAP1, UMAP2, colour = Group)) +
    rasterise(geom_point(size = 0.1, stroke = 0, alpha = 0.7), dpi = 300) +
    geom_text_repel(data = cent, aes(label = Group), size = 7 / .pt, family = FONT, colour = INK, bg.colour = "white", bg.r = 0.15,
                    min.segment.length = 0, segment.size = 0.2, box.padding = 0.3, seed = 1) +
    scale_colour_manual(values = c(setNames(CT_COLOURS[seq_along(m)], unname(m)), Other = OTHER), guide = "none") +
    labs(title = sprintf("%s (%s cells)", TITLES[[ds]], format(nrow(d), big.mark = ","))) +
    theme_template(8) + theme(axis.text.x = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(),
                              axis.title = element_text(size = 7), plot.title = element_text(size = 8, hjust = 0.5, face = "plain"))
}
# Three panels on top, two centred below, lettered A-E
fig <- wrap_plots(lapply(names(MODELLED), panel), design = "AABBCC\n#DDEE#") + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 10, face = "bold", family = FONT))
save_panel_to(fig, supp_dir(1), "figS_umap_internal", 180, 120, dpi = 300)
# Cells and modelled cells per tissue in the log
print(um[, .(Cells = .N, Modelled = sum(Celltype %in% names(MODELLED[[Dataset[1]]]))), by = Dataset])
message("Done")
