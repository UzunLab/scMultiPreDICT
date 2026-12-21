# Run scripts of the manuscript

These are the scripts that set up and submitted the manuscript runs, after the input objects were built in
[`../dataset_preparation/`](../dataset_preparation/README.md). They call the arm pipelines in `../combined/`,
`../rna_only/` and `../atac_only/`. You do not need them to check the results: the per-gene metrics and predictions
are in the Zenodo archive. They record exactly how each run was made.

Scripts are grouped by analysis. Inside a folder, numbered scripts run in that order; unnumbered scripts are run on
their own. Each script's header gives its usage. Some scripts also list BMMC populations, which are not in the
manuscript.

## Setup

The scripts read these environment variables in place of the lab's paths.

| Variable | Contents |
|---|---|
| `SCMP_REPO` | The `paper_pipeline/` folder of this repository |
| `SCMP_RUNS_ROOT` | Run folder: configs (`TARGETS1000/<arm>/configs/<population>/config.R`), submission settings and logs; copy `sensitivity_runs/` into it |
| `SCMP_RESULTS_ROOT` | Pipeline outputs and the outputs of `../dataset_preparation/` |
| `SCMP_DATA_ROOT` | Downloads: ENCODE fragment files, `CANCER_TARGET_RESOURCES/` |
| `SCMP_EMBRYO_RAW_DIR` | Raw 10x matrices of the mouse embryo samples (GEO GSE205117), one folder per sample |
| `SCMP_EMBRYO_FRAGMENTS_DIR` | Sorted and indexed ATAC fragment files of the embryo samples (`<sample>.sorted.tsv.gz`) |
| `SCMP_R_ENV` | Conda environment with R 4.3 and the pipeline packages |
| `SCMP_PYTORCH_PYTHON` | Python of the PyTorch environment (MLP and ResNet) |
| `SCMP_SNAPSHOT_ROOT` | Only for `cross_sample/mlp_xgb_atac_arms.sh` (see that row below) |

Pass `--output` to `sbatch` for the Slurm log location.

## Configs

Each run config is a copy of its arm's template (`../<arm>/R/config_template.R`) with the population's paths and QC
thresholds (Supplementary Table S1) filled in. The manuscript runs changed these template defaults:

| Setting | Template | Manuscript runs | Arms |
|---|---|---|---|
| `N_HVG_GENES` | 100 | 1000 | all |
| `MODEL_GENE_SET` | `"both"` | `Sys.getenv("SCMP_MODEL_GENE_SET", "HVG")` | all |
| `RF_N_TREES` | 500 | 100 | all |
| `SAVE_TRAINED_MODELS` | `TRUE` | `toupper(Sys.getenv("SCMP_SAVE_TRAINED_MODELS", "FALSE")) == "TRUE"` | all |
| `HVG_GENE_FILE` | `""` | `Sys.getenv("SCMP_HVG_GENE_FILE", "")` | all |
| `MIN_PEAKS_PER_GENE` | 5 | 1 | combined |
| `K_NEIGHBORS` | 20 | `as.integer(Sys.getenv("SCMP_K_NEIGHBORS", "20"))` | all |
| `GENE_WINDOW_KB` | 250 | `as.numeric(Sys.getenv("SCMP_GENE_WINDOW_KB", "250"))` | combined, ATAC-only |
| `N_HVG_FEATURES` | 1000 | `as.integer(Sys.getenv("SCMP_N_HVG_FEATURES", "1000"))` | combined, RNA-only |

The `Sys.getenv()` forms keep the manuscript value as the default and let the sensitivity and SHAP scripts change it
per job. All other settings are the template defaults (seeds 123 and 42, 70/20/10 split, PCA/LSI, smoothing of each
modality on its own neighbor graph, `HVG_WINDOW_KB` 25).

## Main runs (Figures 2–4)

| Order | Script | Does |
|---|---|---|
| 1 | `main_runs/01_make_configs.sh` | Configs of the three arms for each sample in the manifest |
| 2 | `main_runs/02_redesign_configs.sh` | Configs of the 1,000-target design: 1,000 targets per cell type with >= 1 peak within 25 kb of the TSS |
| 3 | `main_runs/03_redesign_settings.sh` | Submission settings of the three arms |
| 4 | `main_runs/04_submit_pipeline.sh splits` | Combined step 2: data split and cell-type targets |
| 5 | `main_runs/05_union_targets.R` | Whole-tissue targets: the union of its cell types' targets |
| 6 | `main_runs/04_submit_pipeline.sh models` | Model steps of the three arms, with XGBoost, MLP and ResNet |

## Heart, lung and developmental stages

Each `*_setup.sh` has one phase per step (configs, splits, union targets, models); its `*_chain` script runs the
phases in order.

| Script | Does |
|---|---|
| `sample_groups/heart_setup.sh`, `heart_chain.sbatch` | Human heart right ventricle: input objects, configs, splits, targets, peak and bin models |
| `sample_groups/lung_setup.sh`, `lung_chain.sbatch` | Human lung: as for the heart |
| `sample_groups/timecourse_setup.sh`, `timecourse_chain.sh` | Embryo E8.0, E8.5 and E8.75 (replicate 1): configs, splits, targets, models |

## Genomic bins (Figure 3)

| Script | Does |
|---|---|
| `bins_runs/make_bin_overlay_configs.R` | Bin configs: each population's config switched to 500 bp genome-wide bins |
| `bins_runs/submit_bin_new_models.sh` | XGBoost, MLP and ResNet on the bin features |

The bin linear and Random Forest models were submitted with `../<arm>/submit_datasets_bins_dense.sh`.

## Cross-sample transfer (Figure 5)

| Order | Script | Does |
|---|---|---|
| 1 | `cross_sample/setup.sh` | Test samples (embryo E7.5 replicate 1, PBMC donor 2) modelled on their reference's targets; transfer in both directions on consensus peaks. `chain.sh` runs its phases in order (splits, then forward transfer, then reverse transfer and RNA-only baselines); `chain_after_metacells.sh` reruns `chain.sh` from the transfer once the metacells are done; `reverse_after_tissue.sh` submits the reverse transfer after the whole-tissue forward pairs, the tissues with more memory |
| 2 | `cross_sample/submit_atac_consensus_features.sh` (runs `atac_consensus_features.sbatch`) | ATAC-only consensus-peak features of both samples of each pair |
| 3 | `cross_sample/mlp_xgb_rna.sh`, `mlp_chunked_tissue.sh` | Cross-sample XGBoost and MLP on RNA predictors; whole tissues in gene chunks |
| 3 | `cross_sample/mlp_xgb_atac_arms.sh` | Cross-sample XGBoost and MLP on ATAC-only and RNA + ATAC predictors. It reads the consensus-peak features as they were on 2026-11-11 (`SCMP_SNAPSHOT_ROOT`), the files the linear and Random Forest transfer used |

## Cancer targets (Figure 8)

| Order | Script | Does |
|---|---|---|
| 1 | `cancer_targets/01_download_external_data.sh` | Downloads Human Protein Atlas v23 and DGIdb, with date, URL and MD5 |
| 2 | `cancer_targets/02_build_cancer_target_lists.R` | Poor-prognosis targets (HPA unfavorable genes in >= 10% of cells with >= 1 variable peak within 25 kb in every tumor), the first 100 by p-value, druggability |
| 3 | `cancer_targets/03_rest_targets.py` | The remaining eligible poor-prognosis genes of each sample |
| 4 | `cancer_targets/04_rest_setup.sh` | Configs, settings and model runs of the remaining targets |

## Sensitivity (k, predictor HVGs, TSS window)

| Script | Does |
|---|---|
| `sensitivity_runs/targets1000/submit_sensitivity.sh` | Submits the parameter grid as arrays (`run_sensitivity_cpu.sbatch`, `run_sensitivity_gpu.sbatch`) |
| `sensitivity_runs/targets1000/target_genes/` | The 100 targets of each population used for these runs |

## SHAP (Figures 6 and 7)

| Script | Does |
|---|---|
| `shap/submit_shap_rna_all.sh` | RNA-only Random Forest SHAP on all targets of every population (gene lists from `../../manuscript/04_feature_importance/04b_shap_gene_sets_all_targets.R`) |
| `shap/submit_shap_atac_all.sh` | ATAC-only Random Forest SHAP on all targets of every population (gene lists from `../../manuscript/04_feature_importance/04c_shap_gene_sets_atac_all_targets.R`) |
| `shap/cancer_first100_shap.sh` | Random Forest SHAP for the first 100 cancer targets |

## Repairs of finished runs

A few runs were completed by repair jobs rather than full reruns; the repair scripts are not included.

- **ATAC-only models.** Genes with a single peak, and genes where one model failed, were missing from the first
  ATAC-only linear and tree runs and were refitted. Both fixes are now in `../atac_only/R/05_linear_tree_models.R`, so
  a rerun includes these genes; the current code reproduced the stored results (35 of 35 model fits identical).
- **Full disk.** Three runs stopped before writing their summary file, which was rebuilt from the per-gene metrics.
  Two ATAC-only bin runs (mouse brain and PBMC donor 1 whole tissues) missed some prediction files; those genes were
  refitted with the same data, seed and settings, and their metrics matched the stored ones.
