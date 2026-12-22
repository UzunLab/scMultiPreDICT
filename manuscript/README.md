# Manuscript figures and tables

These scripts make the figures, supplementary figures and tables of the scMultiPreDICT manuscript. They start from
the outputs of the pipeline runs (`paper_pipeline/`) and from public
resources. The target gene lists, per-gene metrics and processed objects are archived on Zenodo:
[10.5281/zenodo.25504399](https://doi.org/10.5281/zenodo.25504399).

## Setup

Set these environment variables before running any script. The R scripts read them through `paths.R`; the shell
and Python scripts read them directly (shell scripts through `paths.sh`).

| Variable | Contents |
|---|---|
| `SCMP_RESULTS_ROOT` | Pipeline outputs: processed objects, splits, models, per-gene metrics, SHAP results |
| `SCMP_DATA_ROOT` | Downloaded resources (`TF_RESOURCES/`, `CANCER_TARGET_RESOURCES/`) |
| `SCMP_RUNS_ROOT` | Run folders of the sensitivity analysis (`sensitivity_runs/targets1000/target_genes`) |
| `SCMP_SOURCE_ROOT` | Source objects and QC tables of the samples processed before the main runs (PBMC donor 1, mouse brain) |
| `SCMP_FIGURES_ROOT` | Optional. Where figures and tables are written; default `$SCMP_RESULTS_ROOT/MANUSCRIPT_FIGURES` |

```bash
export SCMP_RESULTS_ROOT=/path/to/results SCMP_DATA_ROOT=/path/to/data \
       SCMP_RUNS_ROOT=/path/to/runs SCMP_SOURCE_ROOT=/path/to/source
```

Software: R 4.3 with Bioconductor 3.18 and the packages each script loads: ggplot2, dplyr, tidyr, ragg,
data.table, patchwork, ggrepel, ggrastr, Seurat, SeuratObject, Signac, DESeq2, clusterProfiler, msigdbr,
org.Hs.eg.db, org.Mm.eg.db, nlme and openxlsx, among others. Python 3 (standard library only) is also needed, and
HOMER 4.10 for `04_feature_importance/14_homer_run.sbatch`.

Run each script from the `manuscript/` folder, for example `Rscript 02_main_benchmark/04_fig2_rna_only.R`. Every
script lists its inputs, outputs and usage in its header. `figure_utils.R` holds the shared paths, dataset
annotations, result loaders and figure style. Every figure script sources it; it is not run on its own.

## Run order

Run the folders in order, and the scripts inside each folder in numeric order (some numbers are skipped). Where a script
needs the output of another, its header names that script.

| Folder | Makes |
|---|---|
| `01_data_qc/` | QC tables (01; reads the pre-filter QC metrics in `tables/qc/prefilter/` from Zenodo), QC and UMAP supplementary figures (02, 03), Table S1 (04) |
| `02_main_benchmark/` | Target genes (01–03); Figures 2, 3 and 4 (04–07, 09); model rankings (10); sensitivity to k, HVGs and window (11); peaks per gene (12); whole-tissue vs cell-type models (13, 14); R² and RMSE (15); share above threshold (16); ATAC composition analysis (17, 18); statistics (19, 20); Tables S3 and S4 (21, 22) |
| `03_cross_sample/` | Figure 5: transfer to another sample (01) and embryo developmental stages (02) |
| `04_feature_importance/` | TF resource download (01); SHAP collection and gene sets (02, 03, 04b, 04c); shared predictors, TF enrichment, CollecTRI ROC (05–07); GO and MSigDB enrichment (08–11); ATAC peak tables and HOMER motifs (12–16); Figure 6 and 7 panels (17, 18); bootstrap intervals of the Figure 2 and 3 correlations and the CollecTRI AUROC (19); TF permutation check and known-regulator intervals (20) |
| `05_cancer/` | Drug annotation download (01); SCC pseudobulk DEGs (02); Figure 8 (03–06); Table S6 (08) |
| `06_compute_cost/` | Slurm and per-gene compute records (01, 02, Python); compute summary tables (03); Table S5 (04) |
| `07_supplementary/` | Final supplementary figure pages S1–S31 (01, from plot objects the scripts above save to the folder given in `SCMP_PLOT_RDS`; see its header), the supplementary tables workbook (02), and a Zenodo test-prediction export (03) |

Table S2 (model settings) is the hand-made file `07_supplementary/Table_S2_model_settings.csv`. The workbook
script reads it.

Run `04_feature_importance/14_homer_run.sbatch` with `sbatch`, one array task per population and background. Its
header gives the usage. Slurm writes its logs to the submission folder.
