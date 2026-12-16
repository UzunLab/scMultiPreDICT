# Dataset preparation

These scripts turned the public data into the per-population input objects of the manuscript: quality control of the
samples not processed by pipeline step 01, cell-type labels, the cells of each cell population, and the input objects
(peaks called with MACS2, fragments counted in those peaks, genes detected in at least 10% of cells). The objects they
produced are the `processed_objects/` of the Zenodo archive, so the models can be rerun without running these scripts.
They are kept as the record of how the inputs were made.

The scripts are the ones used for the manuscript, with lab paths replaced by the environment variables below and file
names numbered in run order (original names in the table below, as they appear in the run logs). Output folder names
(`DATASET_PREP_<date>`, `TARGETS1000_2026-10-22`) are those of the original runs.

## Scripts

| Script | Does | Original name |
|---|---|---|
| `source_objects/pbmc_donor2_preprocessing.R` | PBMC donor 2: QC, clustering, SingleR labels | `Step_030_Preprocessing_with_cell_annotations_and_clustering_PBMC_10K_D2_Tcells.R` |
| `source_objects/mouse_brain_preprocessing.R` (+ `.sbatch`) | Mouse brain: QC, clustering, SingleR labels | `preprocessing.R`, `step_031_Mouse_Brain.sbatch` |
| `01_embryo_labels.R` | Authors' cell-type labels of each embryo sample's QC cells | `01_prepare_manifest.R` |
| `02_pbmc_brain_labels.R` | Label files of PBMC donor 1 and the mouse brain from their source objects | `09_redesign_labels.R` |
| `03_main_manifest.R` | Manifest and cell lists of the embryo, PBMC and brain populations | `10_redesign_manifest.R` |
| `04_lung_matrix_export.py` | Lung RNA and ATAC matrices from h5ad to Matrix Market | `38_lung_export.py` |
| `05_lung_reference_export.py` | Human Lung Cell Atlas subset used as the SingleR reference | `40_hlca_reference_export.py` |
| `06_lung_source.R` (+ `.sbatch`) | Lung: QC, SingleR labels, cluster majority, manifest | `39_lung_source.R` / `.sbatch` |
| `07_heart_matrix_export.py` | Heart RNA and ATAC matrices from h5ad to Matrix Market | `44_encode_export.py` |
| `08_heart_reference_export.py` | Heart atlas subset used as the SingleR reference | `43_atlas_reference_export.py` |
| `09_heart_settings.R` | Heart QC thresholds, label groups and marker genes (read by 10) | `45_encode_tissue_settings.R` |
| `10_heart_source.R` (+ `.sbatch`) | Heart: QC, SingleR labels, cluster majority, manifest | `46_encode_source.R` / `.sbatch` |
| `11_timecourse_manifest.R` | Manifest of the developmental-stage populations | `30_timecourse_manifest.R` |
| `12_crosssample_inputs.sh` | PBMC donor 2 labels and the reference gene lists kept in the test samples | one-off commands, collected here |
| `13_crosssample_manifest.R` | Manifest of the cross-sample test populations | `33_crosssample_manifest.R` |
| `14_luad_qc_metrics.R` | Lung adenocarcinoma QC metrics | `07_luad_qc_metrics.R` |
| `15_luad_qc_filter.R` | Lung adenocarcinoma QC filter and manifest | `08_luad_qc_filter.R` |
| `build_input_object.R` (+ `run_build_inputs.sbatch`) | One input object per manifest row (peaks, counts, gene filter); run after any manifest script | `02_build_input_object.R` |

## Setup

| Variable | Contents |
|---|---|
| `SCMP_RESULTS_ROOT` | Preparation outputs (labels, cell lists, manifests) and the processed objects |
| `SCMP_DATA_ROOT` | Downloads: `mESC_GSE205117_ANNO/` (GEO cell metadata), `MOUSE_BRAIN/`, `HUMAN_LUNG_ADENOCARCINOMA_GSE304587/`, the ENCODE fragment copies and `REFERENCES/` (reference atlases) |
| `SCMP_SOURCE_ROOT` | Source objects of PBMC donors 1 and 2 and the mouse brain (written by the scripts in `source_objects/` and `../preprocessing/celltype_annotation_and_initial_qc/`) |
| `SCMP_RUNS_ROOT` | Pipeline run folder holding `scRNA_scATAC/configs/<sample>/config.R` |
| `SCMP_EMBRYO_RAW_DIR` | Raw 10x matrices of GSE205117, one folder per sample (`E7.5_rep2/GSM6205417_E7.5_rep2_GEX_matrix.mtx.gz`, ...) |
| `SCMP_PBMC_RAW_DIR` | 10x Genomics PBMC downloads (filtered matrix `.h5` and ATAC fragments) |
| `SCMP_ENCODE_RAW_DIR` | ENCODE multiome libraries (`ENCODE_multiome_10x_raw/lung_adult/...`, `ENCODE_heart/heart_rv_adult_ENCDO411EVD/`) with `screen/` matrices and fragment files |
| `SCMP_MACS2` | Optional. MACS2 executable; default `macs2` on `PATH` (the manuscript used MACS2 2.2.9.1) |

R 4.3 with Seurat, Signac, SingleR, celldex, GenomicRanges, EnsDb.Hsapiens.v86 / EnsDb.Mmusculus.v79 and the matching
BSgenome; Python 3 with anndata, scipy, pandas and numpy for the export scripts. Run R scripts with `Rscript` from any
folder; submit the `.sbatch` files from this folder.

## How each sample was prepared

| Sample | Cell-type labels | Scripts, in order |
|---|---|---|
| Mouse embryo E7.5 rep2 (main) | Authors' `celltype.predicted` (GEO GSE205117 cell metadata) | Pipeline steps 01–02 on the raw matrix (QC and split), `01_embryo_labels.R` (labels), `03_main_manifest.R`, `run_build_inputs.sbatch` |
| Human PBMC donor 1 (main) | SingleR, Human Primary Cell Atlas (`hpca.main`, celldex) | `../preprocessing/celltype_annotation_and_initial_qc/00_pbmc_preprocessing_and_tcell_subset.R` (QC and labels), `02_pbmc_brain_labels.R`, `03_main_manifest.R`, `run_build_inputs.sbatch` |
| Mouse brain (main) | SingleR, MouseRNAseqData (`mouse.main`, celldex) | `source_objects/mouse_brain_preprocessing.sbatch` (QC and labels), `02_pbmc_brain_labels.R`, `03_main_manifest.R`, `run_build_inputs.sbatch` |
| Human lung (main) | SingleR against a Human Lung Cell Atlas core subset (≤ 500 cells per finest label, nasal labels removed); each RNA cluster takes its majority label group (≥ 50%) | `05_lung_reference_export.py`, `06_lung_source.sbatch --metrics-only` then `06_lung_source.sbatch` (QC, labels, manifest; runs `04_lung_matrix_export.py`), `run_build_inputs.sbatch` |
| Human heart right ventricle (main) | SingleR against a Litviňuková et al. heart atlas subset (nuclei only, ≤ 500 cells per cell state); cluster majority as for the lung | `10_heart_source.sbatch heart_rv --metrics-only` then `10_heart_source.sbatch heart_rv` (runs `07_heart_matrix_export.py`, `08_heart_reference_export.py`; settings in `09_heart_settings.R`), `run_build_inputs.sbatch` |
| Mouse embryo E7.5 rep1, PBMC donor 2 (cross-sample) | Embryo: authors' labels (`01_embryo_labels.R`); PBMC donor 2: SingleR `hpca.main` | `source_objects/pbmc_donor2_preprocessing.R` (PBMC donor 2 QC and labels), `12_crosssample_inputs.sh` (donor 2 labels, reference gene lists), `13_crosssample_manifest.R`, `run_build_inputs.sbatch` |
| Mouse embryo E8.0, E8.5, E8.75 rep1 (developmental stages) | Authors' `celltype.predicted` | Pipeline steps 01–02, `01_embryo_labels.R`, `11_timecourse_manifest.R`, `run_build_inputs.sbatch` |
| Lung adenocarcinoma T255, T264 (cancer) | None (whole samples) | `14_luad_qc_metrics.R`, `15_luad_qc_filter.R`, `run_build_inputs.sbatch` |
| Sinonasal carcinoma CA5, CA8, HC1, HC2 (cancer) | None (whole samples) | `../preprocessing/converting_data_formats/` (h5 to Matrix Market), then pipeline step 01 |

Each manifest script writes a `.tsv`; pass it to `run_build_inputs.sbatch` with `--export=ALL,MANIFEST=<file>` and an
array of one task per row. `build_input_object.R` then builds one input object per row: whole tissues with cell
types get the union of a MACS2 call on all fragments and one call per labelled population with at least 100 cells, and
keep genes detected in at least 10% of the cells of at least one of their cell types; cell types use their sample's
whole-tissue peak set and genes detected in at least 10% of their own cells; samples without cell types (lung
adenocarcinoma) get one MACS2 call on all fragments and genes detected in at least 10% of their cells. Cell types need
at least 450 cells. QC thresholds of every sample are in Supplementary Table S1.

## Reference atlases (not in the repository)

Download these into `$SCMP_DATA_ROOT/REFERENCES/` before running the lung and heart scripts:

- `HLCA/hlca_core.h5ad`: Human Lung Cell Atlas core (Sikkema et al., 2023), CELLxGENE Discover.
- `HEART_LITVINUKOVA/litvinukova_adult_heart.h5ad`: adult human heart atlas (Litviňuková et al., 2020), CELLxGENE
  Discover.

The celldex references (Human Primary Cell Atlas, MouseRNAseqData) are downloaded by celldex when the scripts run.
