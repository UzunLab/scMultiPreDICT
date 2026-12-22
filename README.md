# scMultiPreDICT

**Single-cell Multimodal Predictor of gene expression via Integrated Chromatin and Transcriptome**

[![R-CMD-check](https://github.com/UzunLab/scMultiPreDICT/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/UzunLab/scMultiPreDICT/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

scMultiPreDICT predicts each target gene's expression from RNA and chromatin-accessibility measurements of the same
cell, using paired single-cell RNA-seq and ATAC-seq data. It compares three feature sets gene
by gene and population by population, to measure how much predictive information each modality carries.

![scMultiPreDICT framework](assets/scMultiPreDICT_framework.png)

| Feature set | Predictors of a target gene |
|---|---|
| **RNA-only** | Expression of up to 1,000 highly variable genes, excluding the target gene |
| **ATAC-only** | Chromatin accessibility within 250 kb of the gene's transcription start site, as called peaks or 500-bp bins |
| **RNA + ATAC** | Both RNA and ATAC predictors |

These comparisons describe prediction performance; they do not establish direct or causal regulatory effects.

## Start here

| If you want to… | Start with… |
|---|---|
| Run scMultiPreDICT on one paired RNA–ATAC sample | the [quick start](#quick-start) and the [package guide](package/README.md) |
| Run many samples or cell populations on a Slurm cluster | the [Nextflow guide](nextflow/README.md) |
| Reproduce the manuscript analyses | the [manuscript guide](manuscript/README.md) and the [Zenodo archive](#data-and-reproducibility) |
| Understand the pipeline that produced the manuscript results | the [paper-pipeline guide](paper_pipeline/README.md) |
| Find the public data used in the manuscript | [DATA_SOURCES.md](DATA_SOURCES.md) |

## Installation

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install()
remotes::install_github("UzunLab/scMultiPreDICT", subdir = "package", build_vignettes = FALSE)
```

The package needs R 4.3 or later; the manuscript used R 4.3 with Bioconductor 3.18. Peak calling needs
[MACS2](https://pypi.org/project/MACS2/) (the manuscript used 2.2.9.1), and every analysis needs a genome and gene
annotation for the species, for example `BSgenome.Hsapiens.UCSC.hg38` and `EnsDb.Hsapiens.v86`. See the
[package guide](package/README.md#installation) for these and the optional Python models.

## Quick start

Check the installation with simulated data (about a minute):

```r
library(scMultiPreDICT)
obj <- simulate_multiome()
cfg <- scmp_config()
cfg$targets$n_hvg <- 10; cfg$targets$n_variable_genes <- 50
cfg$features$n_variable_genes <- 50; cfg$features$n_hvg_predictors <- 20; cfg$metacells$k <- 5
res <- run_scmultipredict(obj, select_targets(obj, cfg)$targets, config = cfg)
head(res$metrics)
```

A 10x Multiome sample, with the manuscript settings (`annotation` and `genome` for the species, and cell-type labels
in `sample$cell_type`):

```r
sample <- read_multiome("filtered_feature_bc_matrix", "atac_fragments.tsv.gz", annotation, genome)
sample <- run_qc(sample, min_features_rna = 200, max_percent_mt = 20,
                 min_count_atac = 1000, max_nucleosome_signal = 2, min_tss_enrichment = 1)
peaks  <- call_peaks(sample, groups = sample$cell_type, genome = "hg38")
pop    <- build_population(sample, peaks, cells = colnames(sample)[sample$cell_type == "CD4 T"])
pop$data_split <- split_cells(colnames(pop))$data_split
res <- run_scmultipredict(pop, select_targets(pop)$targets, n_cores = 8)
write_results(res, "results/CD4_T")
```

The QC thresholds are examples; choose them from each sample's metric distributions. The
[vignette](package/vignettes/scMultiPreDICT.Rmd) explains each step.

## How it works

1. **Split.** Cells of a whole tissue or a cell population are split into training (70%), validation (20%) and test
   (10%) sets.
2. **Metacells.** Within each split, RNA and ATAC counts are smoothed separately over k-nearest neighbors (RNA PCA,
   ATAC LSI), so test cells never enter the training data.
3. **Models.** For each target gene and feature set, OLS, Ridge, Lasso, Elastic Net, Random Forest and XGBoost are
   fitted; PyTorch MLP and ResNet models run on the same exported inputs.
4. **Evaluation.** Spearman correlation, R² and RMSE between predicted and observed expression in held-out cells.

Target genes, predictors and every other setting default to the manuscript's values and can be changed; see
[Settings](package/README.md#settings).

## Output

For every target gene, feature set, model and split, `run_scmultipredict()` returns the metrics (Spearman correlation,
R², RMSE, numbers of cells and predictors) and, optionally, the observed and predicted expression of each cell.
`write_results()` saves them with the settings used:

| File | Contents |
|---|---|
| `metrics.csv` | One row per target gene, feature set, model and split |
| `predictions.csv.gz` | Observed and predicted expression of each cell (if predictions were kept) |
| `failed.csv` | Target genes that stopped with an error, with the error message (only if any failed) |
| `rna_predictors_<feature set>.txt` | RNA predictor genes (RNA-only and RNA + ATAC) |
| `atac_features_<feature set>.csv` | ATAC peaks or bins of each target gene (ATAC-only and RNA + ATAC) |
| `config.yaml` | Every setting used |

## Repository layout

```text
scMultiPreDICT/
├── package/                 R package for new paired RNA–ATAC data
│   ├── R/                   Package functions
│   ├── tests/               Unit tests
│   ├── vignettes/           Worked example
│   └── inst/extdata/        Default settings (default_config.yaml)
├── nextflow/                Nextflow pipeline: the package on many samples and populations (Slurm)
│   ├── main.nf              Pipeline steps
│   ├── nextflow.config      Parameters and profiles
│   ├── run_nextflow.sbatch  Launcher
│   ├── bin/                 R script of each pipeline step
│   ├── envs/                Conda environment
│   └── assets/              Example samplesheets and QC settings
├── paper_pipeline/          Pipeline code that produced the manuscript results
│   ├── preprocessing/       Format conversion, fragment indexing, PBMC donor 1 QC
│   ├── dataset_preparation/ Cell-type labels, populations and input objects of each sample
│   ├── combined/            RNA + ATAC arm (QC, split and target genes, then models)
│   ├── rna_only/            RNA-only arm
│   ├── atac_only/           ATAC-only arm
│   ├── shared/              XGBoost and PyTorch model jobs, cross-sample MLP, gene annotation
│   └── run_scripts/         Scripts that submitted every manuscript run
├── manuscript/              Figure and table scripts, one folder per analysis
│   ├── 01_data_qc/ … 06_compute_cost/
│   └── 07_supplementary/    Supplementary figure pages and tables
├── assets/                  Framework figure
├── DATA_SOURCES.md          Accessions and links of all public data
├── CITATION.cff             Citation metadata
└── LICENSE
```

Each of `package/`, `nextflow/`, `paper_pipeline/` and `manuscript/` has its own README.

## Data and reproducibility

The main analysis covers 29 cell populations: 5 whole tissues (mouse embryo E7.5, mouse brain, human PBMC, heart and
lung) and 24 cell types within them. Further samples are used for cross-sample transfer (mouse embryo, human PBMC),
developmental stages (mouse embryo E8.0–E8.75) and cancer (sinonasal normal mucosa, sinonasal squamous cell carcinoma
and lung adenocarcinoma).

The public data the manuscript starts from are listed in [DATA_SOURCES.md](DATA_SOURCES.md). The target gene lists,
per-gene metrics, predictions and processed objects of the manuscript are archived on Zenodo:
[10.5281/zenodo.25504399](https://doi.org/10.5281/zenodo.25504399). The archive version matches this release
(v1.0.0).

## Citation

Please cite the software using [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button). An earlier
version of the manuscript is available as a preprint: [10.64898/2026.04.08.717080](https://doi.org/10.64898/2026.04.08.717080).

## Questions and issues

Please open an [issue](https://github.com/UzunLab/scMultiPreDICT/issues).

## License

MIT; see [`LICENSE`](LICENSE).
