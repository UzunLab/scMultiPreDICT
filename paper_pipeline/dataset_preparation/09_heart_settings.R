# Settings of the ENCODE heart right ventricle sample read by 10_heart_source.R: data folder, QC thresholds, reference atlas,
# atlas labels merged into cell types (LABEL_GROUPS) and canonical markers for the dot plot (MARKERS).
# nCount_ATAC counts Tn5 insertions in 5 kb tiles, about 2 per fragment.

# QC thresholds, the same as the ENCODE lung
QC_ENCODE <- list(min_features_rna = 500, max_features_rna = 9000, max_percent_mt = 5, min_count_rna = 1000, max_count_rna = 40000,
                  min_count_atac = 2000, max_count_atac = 200000, max_nucleosome = 1.5, min_tss = 2)

# Settings per tissue key: sample name, data and reference folders, QC thresholds, label groups and markers
TISSUE_SETTINGS <- list(
  heart_rv = list(
    name = "HUMAN_HEART_RV",
    data_dir = file.path(DATA_ROOT, "HUMAN_HEART_RV_ENCODE"),
    reference_dir = file.path(DATA_ROOT, "REFERENCES/HEART_LITVINUKOVA/subset_500_per_label"),
    qc = QC_ENCODE,
    label_groups = list(
      Ventricular_cardiomyocytes = paste0("vCM", 1:5),
      Atrial_cardiomyocytes = paste0("aCM", 1:4),
      Fibroblasts = paste0("FB", 1:7),
      Endothelial = c("EC1_cap", "EC2_cap", "EC3_cap", "EC4_immune", "EC5_art", "EC6_ven", "EC7_atria", "EC9_FB-like", "EC10_CMC-like"),
      Lymphatic_endothelial = "EC8_ln",
      Pericytes = c("PC1_vent", "PC2_atria", "PC3_str", "PC4_CMC-like"),
      Smooth_muscle = c("SMC1_basic", "SMC2_art"),
      Macrophages = c("LYVE1+MØ1", "LYVE1+MØ2", "LYVE1+MØ3", "DOCK4+MØ1", "DOCK4+MØ2", "MØ_mod", "MØ_AgP"),
      Monocytes = c("CD14+Mo", "CD16+Mo", "Mo_pi"),
      T_cells = c("CD4+T_cytox", "CD4+T_tem", "CD8+T_cytox", "CD8+T_tem"),
      NK_cells = c("NK", "NKT"),
      Neural = c("NC1", "NC2"),
      Adipocytes = paste0("Adip", 1:4),
      Mesothelial = "Meso"
    ),
    markers = list(
      Ventricular_cardiomyocytes = c("MYL2", "MB", "TTN", "RYR2"),
      Atrial_cardiomyocytes = c("NPPA", "MYL7"),
      Fibroblasts = c("DCN", "ABCA8", "COL1A2"),
      Endothelial = c("VWF", "EMCN", "PECAM1"),
      Lymphatic_endothelial = "CCL21",
      Pericytes = c("RGS5", "PDGFRB", "ABCC9"),
      Smooth_muscle = c("MYH11", "ACTA2"),
      Macrophages = c("F13A1", "MS4A6A", "CD163"),
      T_NK = c("CD3E", "IL7R", "NKG7"),
      Neural = c("NRXN1", "PLP1"),
      Adipocytes = c("ADIPOQ", "PLIN1"),
      Mesothelial = "MSLN",
      Mast_cells = c("TPSAB1", "KIT")
    )
  )
)
