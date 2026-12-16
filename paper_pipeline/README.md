# scMultiPreDICT: manuscript pipeline

This folder is the code that produced the results of the scMultiPreDICT manuscript. It is kept to reproduce those results.

To analyze new data, use the R package in [`../package/`](../package/) or the Nextflow pipeline in [`../nextflow/`](../nextflow/).

The figure and table scripts are in [`../manuscript/`](../manuscript/), and the data sources in [`../DATA_SOURCES.md`](../DATA_SOURCES.md).

![scMultiPreDICT framework](../assets/scMultiPreDICT_framework.png)

## Folders

| Folder | Contents |
|---|---|
| [`preprocessing/`](preprocessing/) | Format conversion (10x `.h5` to Matrix Market), fragment-file sorting and indexing, PBMC donor 1 QC and cell-type labels |
| [`dataset_preparation/`](dataset_preparation/README.md) | Cell-type labels, cell populations and input objects of every manuscript sample |
| [`combined/`](combined/) | RNA + ATAC arm: QC (step 1), data split and target genes (step 2), then metacells, features and models |
| [`rna_only/`](rna_only/) | RNA-only arm; reads the split and target genes of the combined arm |
| [`atac_only/`](atac_only/) | ATAC-only arm; reads the split and target genes of the combined arm |
| [`shared/`](shared/) | Code used by all three arms: XGBoost and PyTorch model jobs, cross-sample MLP, gene annotation, resource logging |
| [`run_scripts/`](run_scripts/README.md) | The scripts that set up and submitted every manuscript run, and the config settings those runs used |
| [`docs/`](docs/DIRECTORY_STRUCTURE.md) | Layout of the output folders |

## How a manuscript run works

1. **Input objects.** Each sample is quality-controlled, labelled and split into cell populations
   (`preprocessing/`, `dataset_preparation/`).
2. **Configs.** Each population gets one config per arm, copied from that arm's `R/config_template.R`. The settings
   the manuscript changed from the templates are listed in [`run_scripts/README.md`](run_scripts/README.md#configs).
3. **Split and target genes.** Combined step 2 splits the cells into training, validation and test sets (70/20/10)
   and selects the target genes. The RNA-only and ATAC-only arms read this split and these targets, so every arm
   models the same cells and genes.
4. **Models.** Each arm builds metacells, extracts each target gene's predictors and fits OLS, Ridge, Lasso, Elastic
   Net and Random Forest. XGBoost, MLP and ResNet run on the same predictors.
5. **Further analyses.** Genome-wide 500 bp bins (in place of peaks), cross-sample transfer, sensitivity runs and SHAP.

The exact order of every run is in [`run_scripts/`](run_scripts/README.md).

## Steps of each arm

| Combined | RNA-only | ATAC-only | Script (in `<arm>/R/`) | Does |
|---|---|---|---|---|
| 1 | | | `01_quality_control.R` | RNA and ATAC cell QC |
| 2 | | | `02_data_splitting.R` (calls `02b_select_target_genes.R`) | Train/validation/test split; target genes |
| 3 | 1 | 1 | `03_metacell_creation*.R` | k-nearest-neighbor smoothing within each split (RNA on PCA, ATAC on LSI) |
| 4 | 2 | 2 | `04_feature_extraction*.R` | Predictors of each target gene: 1,000 HVGs and/or ATAC peaks within 250 kb of the TSS |
| 5 | 3 | 3 | `05_linear_tree_models.R` | OLS, Ridge, Lasso, Elastic Net, Random Forest |
| | | | `10_xgboost_model.R` | XGBoost |
| | | | `11_export_features_for_pytorch.R` + `python/{mlp_model,resnet_model}.py` | PyTorch MLP and ResNet |
| | | | `07`–`09_*shap*.R` | Random forest SHAP and its summaries |

**Step 6 (`06_neural_network.R`, TensorFlow/Keras) was not used in the manuscript.** The manuscript runs stopped at
step 5 (combined) or step 3 (RNA-only, ATAC-only); the neural-network results are the PyTorch MLP and ResNet. The
Keras code, its cross-sample version (`combined/R/06a_cross_dataset_neural_network.R`) and
`requirements-tensorflow-legacy.txt` are kept as they were.

Feature variants:

| Variant | Entry points |
|---|---|
| ATAC peaks (default) | `<arm>/submit_datasets.sh`, `<arm>/run_pipeline.R` |
| Genome-wide 500 bp bins (combined, ATAC-only) | `<arm>/submit_datasets_bins_dense.sh`, `<arm>/run_pipeline_bins_dense.R` |
| Consensus peaks of two samples (cross-sample; combined, ATAC-only) | `<arm>/submit_cross_dataset_peak_consensus.sh`, `<arm>/run_pipeline_peak_consensus.R` |

## Installation

R 4.3 with Bioconductor 3.18 (the manuscript used the conda environment recorded in `r_requirements.txt`), and
Python with PyTorch for the MLP and ResNet:

```bash
# Optional: a clean conda environment; the shell tools prevent Rscript launcher errors on some clusters
conda create -n scmp -y -c conda-forge -c bioconda --strict-channel-priority \
  r-base=4.3 python=3.10 sed coreutils grep gawk findutils zlib libxml2 libcurl openssl
conda activate scmp

Rscript install_packages.R --species=mouse      # or --species=human
pip install -r requirements-pytorch.txt
PYTHON_BIN=/path/to/python Rscript test_installation.R
```

## Running

Each arm is submitted to Slurm with its `submit_datasets.sh`. It submits one job per step and chains them with
`--dependency=afterok`, so the steps of a population run one after another and populations run in parallel. XGBoost
and the PyTorch export start after feature extraction; MLP and ResNet start after the export, on the GPU partition.

**Setup (once per arm)**

1. Copy the arm's `submit_settings.template.sh` and fill in the partitions (`PARTITION`, `GPU_PARTITION`), conda
   environments (`CONDA_ENV_R`, `CONDA_ENV_PYTHON`), `LOG_BASE_DIR` and `CONFIGS_DIR`.
2. Put one config per population at `CONFIGS_DIR/<population>/config.R`. The RNA-only and ATAC-only configs point
   `COMBINED_PIPELINE_DIR` to the combined arm's `BASE_OUTPUT_DIR`.
3. Optional: `export SCMP_HVG_GENE_FILE=/path/to/targets.txt` to model a given list of target genes (one per line) in
   place of the configured list.

**Run order**

```text
COMBINED   step 2 ──► step 3 ──► step 4 ──► step 5
              │                    └──► XGBoost, export ──► MLP, ResNet
              ├──► RNA-only   step 1 ──► step 2 ──► step 3 (+ XGBoost, MLP, ResNet)
              └──► ATAC-only  step 1 ──► step 2 ──► step 3 (+ XGBoost, MLP, ResNet)
```

```bash
# 1. Combined arm: split and target genes (step 2), metacells, features and models (steps 3-5), XGBoost, MLP, ResNet
bash combined/submit_datasets.sh --settings combined_settings.sh --datasets POP1,POP2 \
     --start-step 2 --stop-step 5 --new-models xgboost,mlp,resnet

# 2. When combined step 2 has completed (sacct -j <step 2 job id>), the RNA-only and ATAC-only arms; they read its split
bash rna_only/submit_datasets.sh  --settings rna_settings.sh  --datasets POP1,POP2 \
     --start-step 1 --stop-step 3 --new-models xgboost,mlp,resnet
bash atac_only/submit_datasets.sh --settings atac_settings.sh --datasets POP1,POP2 \
     --start-step 1 --stop-step 3 --new-models xgboost,mlp,resnet
```

Add `--dry-run` to any command to print the `sbatch` calls without submitting. Logs are written to
`LOG_BASE_DIR/<population>/` (XGBoost, MLP and ResNet in `new_models/`). A model step finishes with exit code 0 even
when some genes fail, so check each log for failed genes and that every target gene has a `metrics.csv`.

If a step fails, the jobs after it stay pending (`squeue -u $USER` shows `DependencyNeverSatisfied`). Cancel them with
`scancel <job id>`, fix the cause, and resubmit from the failed step, for example `--start-step 4`.

Other entry points (each script's header lists its options):

| Task | Script |
|---|---|
| XGBoost, MLP or ResNet on existing features | `submit_new_models.sh --arm <arm> --models xgboost,mlp,resnet --datasets POP1` |
| Cross-sample transfer, RNA predictors | `<arm>/submit_cross_datasets.sh --pairs A:B --model-mode refit` |
| Cross-sample transfer, ATAC predictors | `combined/` or `atac_only/submit_cross_dataset_peak_consensus.sh` (consensus peaks of both samples) |
| Cross-sample XGBoost and MLP | `combined/R/05b_cross_dataset_xgboost.R`, `shared/python/mlp_cross_dataset.py` |
| Random forest SHAP | `<arm>/submit_shap.sh --backend random_forest --gene-set HVG --datasets POP1` |

Outputs are written to `BASE_OUTPUT_DIR` (objects, metacells, features) and `BASE_RESULTS_DIR` (models, metrics,
predictions) of each config, in folders named by the run parameters; see
[`docs/DIRECTORY_STRUCTURE.md`](docs/DIRECTORY_STRUCTURE.md).

## License

MIT; see [`../LICENSE`](../LICENSE).
