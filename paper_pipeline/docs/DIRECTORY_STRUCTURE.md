# Output folders

Each config writes to two folders: `BASE_OUTPUT_DIR` (objects, metacells, features) and `BASE_RESULTS_DIR` (models).
Below each step's folder, the path names the parameters of the run (set at the end of `R/config_template.R`), so runs
with different settings never write to the same place. The split and target genes (steps 1–2) are shared by all runs
of a population.

## `BASE_OUTPUT_DIR`

```
seurat_obj/<population>/                         step 1: QC-filtered object
splits/<population>/                             step 2: object with the train/validation/test split, cell_data_splits.csv
target_genes/<population>/                       step 2: target gene lists
metacells/<population>/<method>/k<K>/            step 3: smoothed train, validation and test data
features_extracted/<population>/<method>/k<K>/w<W>kb_hvg<H>/<gene set>/
                                                 step 4: predictors of each target gene (gene_specific_features.rds)
features_extracted_pytorch/...                   the same predictors exported for the MLP and ResNet
```

## `BASE_RESULTS_DIR`

```
models/<MODEL>/<population>/<method>/k<K>/w<W>kb_hvg<H>/<model settings>/<ATAC features>/<gene set>/<gene>/
models/CROSS_DATASET/<MODEL>/<train>_to_<test>/...   cross-sample transfer
shap_analysis/<population>/<method>/k<K>/w<W>kb_hvg<H>/
```

| Level | Values |
|---|---|
| `<MODEL>` | `LINEAR_AND_TREE_BASED` (OLS, Ridge, Lasso, Elastic Net, Random Forest), `XGBOOST`, `MLP`, `RESNET` |
| `<method>` | `pca_lsi` (combined), `pca` (RNA-only), `lsi` (ATAC-only) |
| `k<K>` | metacell neighbors (`K_NEIGHBORS`; 20 in the main runs) |
| `w<W>kb_hvg<H>` | TSS window in kb and number of predictor HVGs (`GENE_WINDOW_KB`, `N_HVG_FEATURES`; 250 and 1,000); `hvg<H>` in the RNA-only arm, `w<W>kb` in the ATAC-only arm |
| `<model settings>` | e.g. `rf100_seed123`, `xgb_nrounds500_depth6_eta0.05_...`, `h256_l3_drop0.1_..._seed123` |
| `<ATAC features>` | `peak_approach`, `bins_500bp_genomewide` or `peak_consensus` |
| `<gene set>` | `HVG` (the manuscript targets) or `Random_genes` |

Each gene folder holds:

| File | Contents |
|---|---|
| `metrics.csv` | Spearman, R² and RMSE of each model on the train, validation and test cells, with the numbers of predictors |
| `predictions_{train,val,test}.csv` | Observed and predicted expression of each cell |
| `model_resource_usage.csv` | Run time and memory of each model |
| `coefficients_*.csv`, `rf_importance.csv`, `xgb_importance.csv` | Coefficients and importances (linear, tree and XGBoost models) |
| `analysis_metadata.csv` | Numbers of cells and predictors, settings |

Example, Random Forest and linear models of PBMC donor 1 B cells (combined arm):
`models/LINEAR_AND_TREE_BASED/PBMC_10K_D1_Bcell/pca_lsi/k20/w250kb_hvg1000/rf100_seed123/peak_approach/HVG/<gene>/`.
