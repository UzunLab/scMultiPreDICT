# scMultiPreDICT

scMultiPreDICT predicts the expression of each target gene in paired single-cell RNA and ATAC data (10x Multiome). It fits a separate regression model for each target gene using one of three feature sets:

- **RNA-only**: expression of other highly variable genes;
- **ATAC-only**: chromatin accessibility within 250 kb of the target gene's transcription start site, represented as called peaks or 500-bp genomic bins;
- **RNA + ATAC**: both feature types.

The package fits OLS, Ridge, Lasso, Elastic Net, Random Forest and XGBoost models. Counts are smoothed separately for RNA and ATAC within the training, validation and test splits, then models are scored using Spearman correlation, R² and RMSE on held-out cells. The manuscript's MLP and ResNet models are native PyTorch scripts that use files exported by the package; see [MLP and ResNet](#mlp-and-resnet-python).

## Before you begin

You need paired RNA and ATAC measurements for the same cells, a genome sequence and gene annotation for the study species, and cell labels if you wish to analyse individual cell populations. The package does not perform cell-type annotation. Choose QC thresholds that are appropriate for the study rather than applying universal thresholds.

`read_multiome()` reads one 10x Multiome sample (Cell Ranger ARC output):

| File | Contents |
|---|---|
| `filtered_feature_bc_matrix/matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz` | RNA (Gene Expression) and ATAC (Peaks) counts of the same cells |
| `atac_fragments.tsv.gz` and `atac_fragments.tsv.gz.tbi` | ATAC fragments, sorted, bgzip-compressed and tabix-indexed |

A Seurat object with `RNA` and `ATAC` assays, the ATAC assay linked to its fragment file, can be used in place of these files.

## Installation

The package needs R 4.3 or later; the manuscript used R 4.3 with Bioconductor 3.18. Install into a clean R library:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install()
remotes::install_github("UzunLab/scMultiPreDICT", subdir = "package", build_vignettes = FALSE)
```

For a source installation:

```bash
git clone https://github.com/UzunLab/scMultiPreDICT.git
cd scMultiPreDICT/package
R -e 'install.packages(c("BiocManager", "remotes")); BiocManager::install(); remotes::install_local(".", build_vignettes = FALSE)'
```

`renv.lock` is an archival record of the manuscript R environment. It is not a self-contained installation environment; use the installation route above for a new analysis.

`call_peaks()` requires [MACS2](https://pypi.org/project/MACS2/) (the manuscript used version 2.2.9.1). `count_bins()` requires `Rsamtools`. Install optional genome resources for the appropriate species, for example:

```r
install.packages("BiocManager")
BiocManager::install(c("Rsamtools", "BSgenome.Hsapiens.UCSC.hg38", "EnsDb.Hsapiens.v86"))
# Mouse example:
# BiocManager::install(c("BSgenome.Mmusculus.UCSC.mm10", "EnsDb.Mmusculus.v79"))
```

## Quick start

```r
library(scMultiPreDICT)

# Toy data: paired RNA and ATAC data with a train/validation/test split
obj <- simulate_multiome()

cfg <- scmp_config()
cfg$targets$n_hvg <- 10
cfg$targets$n_variable_genes <- 50
cfg$metacells$k <- 5
cfg$features$n_variable_genes <- 50
cfg$features$n_hvg_predictors <- 20

targets <- select_targets(obj, cfg)$targets
res <- run_scmultipredict(obj, targets, config = cfg)
head(res$metrics)
write_results(res, "results")
```

The source [`scMultiPreDICT` vignette](vignettes/scMultiPreDICT.Rmd) describes the full workflow, including a real 10x sample. After installing with `build_vignettes = TRUE` in a configured R environment, view it with `vignette("scMultiPreDICT")`.

## Functions

| Step | Function |
|---|---|
| Read a 10x Multiome sample | `read_multiome()` |
| Cell quality control | `run_qc()` |
| Call peaks with MACS2 | `call_peaks()` |
| Build a whole-tissue or user-defined cell population | `build_population()` |
| Split cells into training, validation and test sets | `split_cells()` |
| Choose target genes | `select_targets()`, `union_targets()` |
| Count genomic bins | `count_bins()` |
| Smooth counts into metacells | `build_metacells()` |
| Construct target-specific predictor matrices | `prepare_features()`, `gene_features()` |
| Fit, predict and score models | `fit_models()`, `predict_models()`, `evaluate()` |
| Run many targets | `run_scmultipredict()` |
| Save results | `write_results()` |
| Export inputs for Python neural networks | `export_for_python()` |
| Read or change settings | `scmp_config()` |
| Simulated example data | `simulate_multiome()` |

Use `?run_scmultipredict` for function-level help.

## Settings

`scmp_config()` returns the settings used in the manuscript. The default configuration is stored at:

```r
system.file("extdata", "default_config.yaml", package = "scMultiPreDICT")
```

RNA target candidates and RNA predictors are identified using training cells only. By default, the first 1,000 eligible variable RNA genes are selected as targets; eligible targets require at least one variable ATAC peak within 25 kb of the transcription start site. RNA predictors are the first 1,000 variable genes after excluding the target gene. ATAC peaks or bins are selected within 250 kb of the target transcription start site.

Override only the settings that need to change in a YAML file:

```yaml
metacells:
  k: 30
features:
  gene_window_kb: 100
```

Read this with `scmp_config("my_sample.yaml")`. `write_results()` saves the settings used with the output.

## MLP and ResNet (Python)

The MLP and ResNet scripts are in `paper_pipeline/{combined,rna_only,atac_only}/python/`. The three copies run the same code, so any of them can be used for every feature set. Install their dependencies in a dedicated Python environment:

```bash
python -m venv scmp-pytorch
source scmp-pytorch/bin/activate
pip install -r paper_pipeline/requirements-pytorch.txt
```

Export each feature set from R:

```r
mc <- build_metacells(obj, cfg)
for (fs in c("rna", "atac", "rna_atac")) {
  plan <- prepare_features(obj, mc, targets, fs, cfg)
  export_for_python(plan, mc, file.path("python_input", fs))
}
```

Then run the matching script for each feature set. For example:

```bash
python paper_pipeline/combined/python/mlp_model.py   --input-dir python_input/rna_atac --output-dir results/MLP/rna_atac
python paper_pipeline/combined/python/resnet_model.py   --input-dir python_input/rna_atac --output-dir results/ResNet/rna_atac
```

Each output folder contains `all_genes_combined_metrics.csv` and per-gene predictions and model files.

## Common problems

- **The fragment file has no index.** Sort, compress and index it:

  ```bash
  sort -k1,1 -k2,2n atac_fragments.tsv | bgzip > atac_fragments.tsv.gz
  tabix -p bed atac_fragments.tsv.gz
  ```

- **Target genes are not found.** Gene names must match the object's RNA features, including case (mouse `Sox2`, human `SOX2`).
- **Package version conflicts on a cluster.** A personal R library (`~/R/...`) can be mixed with the environment's library. Use only the environment's library:

  ```bash
  export R_LIBS_USER="$CONDA_PREFIX/lib/R/library" R_LIBS_SITE=""
  ```

## Reproducibility

With the recorded seeds, package versions and thread counts (`rf_threads` and `xgb_threads`), Random Forest and XGBoost results can be reproduced from the same inputs. `renv.lock` records the R package versions of the manuscript analyses.

## License

MIT; see the repository-level [`LICENSE`](../LICENSE).
