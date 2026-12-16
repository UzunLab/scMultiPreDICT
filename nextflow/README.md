# scMultiPreDICT Nextflow pipeline

Runs scMultiPreDICT on many samples and cell populations at once, as separate cluster jobs. Each step calls one
function of the scMultiPreDICT R package (`../package`), so results are the same as running the package by hand.

```
raw mode:        QC -> CALL_PEAKS -> POPULATIONS -> SELECT_TARGETS / UNION_TARGETS -> METACELLS -> FIT -> MERGE -> SUMMARY
processed mode:  PREPARE ----------------------> SELECT_TARGETS ------------------> METACELLS -> FIT -> MERGE -> SUMMARY
```

| Step | Package function | Runs once per |
|---|---|---|
| QC | `read_multiome()`, `run_qc()` | sample |
| CALL_PEAKS | `call_peaks()` (MACS2; all fragments + each cell type with >= 100 cells) | sample |
| POPULATIONS | `build_population()`, `split_cells()` (whole tissue `<sample>_All` + each listed cell type) | sample |
| PREPARE | `split_cells()` if the object has no `data_split` | population |
| SELECT_TARGETS | `select_targets()`; whole tissue: `union_targets()` of its cell types | population |
| METACELLS | `count_bins()` (bins only), `build_metacells()` | population and ATAC representation |
| FIT | `run_scmultipredict()` on a chunk of target genes | population, representation and chunk |
| MERGE / SUMMARY | joins the chunks; median test Spearman per population | population / run |
| COMPARE | per-gene metrics vs a reference table (reproduction runs) | population |

## Quick start

These steps assume a Linux cluster with Slurm and conda (Miniconda or Miniforge). Run every command that does real
work through Slurm (`sbatch` or `srun`), not on the login node.

### 1. Get the code

```bash
git clone https://github.com/UzunLab/scMultiPreDICT.git
cd scMultiPreDICT/nextflow
```

The pipeline installs the R package from `../package` by itself; you do not need to install it first.

### 2. Install Nextflow

```bash
conda create -n nextflow -c conda-forge -c bioconda nextflow
```

This also installs Java. `run_nextflow.sbatch` activates this environment (named `nextflow`; to use another name,
set `NXF_CONDA_ENV=<name>` before `sbatch`).

### 3. Adapt the cluster settings (once)

- `run_nextflow.sbatch`: set `#SBATCH --partition` to a partition of your cluster.
- `nextflow.config`, profile `slurm`: set `process.queue` to the partition for the pipeline's jobs, and the memory
  and time of the `small`, `medium`, `large` and `fit` labels if your nodes are smaller.

### 4. Run the test

```bash
sbatch --cpus-per-task=4 --mem=24G --time=02:00:00 run_nextflow.sbatch -profile test,conda
```

The first run builds the conda environment of `envs/scmultipredict.yml` (R, Seurat, Signac, MACS2; this can take
30-60 minutes and is reused afterwards). The test then simulates a small population and runs every step on the
current node in about 10 minutes. It worked if `scmp_nextflow_<jobid>.log` ends with `Succeeded` and
`results_test/summary/median_test_spearman.csv` lists 18 rows (3 feature sets x 6 models).

### 5. Prepare your samples

For each 10x Multiome sample you need the Cell Ranger ARC output:

- `filtered_feature_bc_matrix/` (with `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`)
- `atac_fragments.tsv.gz` and its index `atac_fragments.tsv.gz.tbi`

Optional, to also model each cell type:

- A labels file, tab-separated, with a header `barcode` and `celltype` and one row per cell (cells without a
  label can be left out or labelled `unlabelled`).

Choose QC thresholds for each sample from its QC distributions (genes, counts, mitochondrial %, ATAC counts,
nucleosome signal, TSS enrichment) and write them to a YAML file; `assets/qc_pbmc_example.yaml` has the values
used for the 10x PBMC sample. A threshold left out is not applied.

### 6. Write the samplesheet

A CSV file with one row per sample (columns in [Raw mode](#raw-mode---mode-raw-the-default-one-row-per-sample)
below), for example:

```
sample,genome,matrix_dir,fragments,labels,cell_types,qc
PBMC_10K,hg38,/data/pbmc/filtered_feature_bc_matrix,/data/pbmc/atac_fragments.tsv.gz,/data/pbmc/labels.tsv,B_cell=Bcell;Monocyte=Mono,/data/pbmc/qc.yaml
```

Use absolute paths. This sample gives three populations: `PBMC_10K_All` (whole tissue), `PBMC_10K_Bcell` and
`PBMC_10K_Mono`.

### 7. Try a few genes, then run everything

```bash
# Trial: first 20 target genes of each population
sbatch run_nextflow.sbatch -profile slurm,conda --input samplesheet.csv --outdir results --max_targets 20
# Full run. Preparation steps are reused when their inputs and settings are unchanged.
sbatch run_nextflow.sbatch -profile slurm,conda --input samplesheet.csv --outdir results -resume
```

Add `--bins` to also run 500-bp genome-wide bins. Follow the run in `scmp_nextflow_<jobid>.log`; the results are in
`results/` (see [Output](#output)).

### If something fails

- The log names the failed step and its work folder (`work/xx/yyyy...`). In that folder, `.command.err` has the
  error and `.command.sh` the exact command; you can rerun it with `bash .command.run` to test a fix.
- Fix the cause, then resubmit the same command with `-resume`.
- Steps killed for memory or time are retried once with twice the resources. If they fail again, raise the label's
  memory/time in `nextflow.config`, or `--fit_memory` / `--fit_time` for the model jobs.
- `object 'xxx' is not exported by 'namespace:...'`: two versions of an R package were mixed. The pipeline uses only
  the conda environment's R library; check that `--conda_env` points to a complete environment.
- The conda environment build fails while loading a package from `~/R/...`: a personal R library was used.
  `run_nextflow.sbatch` sets `R_LIBS_USER=NULL R_LIBS_SITE=NULL` to prevent this; if you launch Nextflow another way,
  set them yourself, or give an existing environment with `--conda_env`.
- After a successful run, `work/` can be deleted to free disk space (but `-resume` then starts over).

## Software

- Nextflow >= 23.04 and Java 17+.
- Conda (`-profile conda`): Nextflow builds `envs/scmultipredict.yml` once. To use an environment you already have,
  give its folder: `--conda_env /path/to/envs/myenv`.
- MACS2 for raw mode (included in the conda environment; or `--macs2 /path/to/macs2`).

### Raw mode (`--mode raw`, the default): one row per sample

| Column | Content |
|---|---|
| `sample` | Sample name (prefix of the population names) |
| `genome` | `hg38` or `mm10` |
| `matrix_dir` | Cell Ranger ARC `filtered_feature_bc_matrix` folder |
| `fragments` | ATAC fragment file (`.tsv.gz` with its `.tbi` index) |
| `labels` | Optional: cell-type label table (columns `barcode`, `celltype`) |
| `cell_types` | Optional: cell types to model, separated by `;`; `label=name` sets the population name |
| `qc` | Optional: YAML of QC thresholds (see `assets/qc_pbmc_example.yaml`) |

See `assets/samplesheet_raw_example.csv`.

### Processed mode (`--mode processed`): one row per population

| Column | Content |
|---|---|
| `population` | Population name |
| `genome` | `hg38` or `mm10` |
| `object` | Seurat object (`.rds`) with `RNA` and `ATAC` assays; its `data_split` column is used if present |
| `targets` | Optional: target genes (one per line); otherwise chosen with `select_targets()` |
| `fragments` | Optional: ATAC fragment file to attach (needed for `--bins` when the object has none, e.g. the Zenodo objects) |

## Main options

| Option | Default | Meaning |
|---|---|---|
| `--config` | paper settings | Package settings YAML (k, windows, seeds, model settings) |
| `--bins` | `false` | Also run 500-bp genome-wide bins (needs the fragment file) |
| `--feature_sets` | `rna,atac,rna_atac` | Feature sets with peaks |
| `--bin_feature_sets` | `atac` | Feature sets with bins |
| `--chunk_size` | `100` | Target genes per model job |
| `--max_targets` | `0` (all) | Only the first N targets of each population, for trial runs |
| `--fit_cpus` | `4` | Genes fitted in parallel per model job |
| `--keep_predictions` | `false` | Save each cell's predictions |

## Profiles

| Profile | Use |
|---|---|
| `slurm` | Each step as a Slurm job (partition `compute`; edit `nextflow.config` for other clusters) |
| `conda` | Software from conda |
| `test` | Simulated population, runs on the current machine in about 10 minutes |
| `reproduce` | Reruns paper populations from their Zenodo objects (`assets/reproduce_samplesheet.csv`; first replace its `/path/to/` entries with the downloaded Zenodo objects and fragment files) with peaks and bins; add `--compare_to per_gene_metrics_main_analysis.csv.gz` to compare every gene with the paper |

## Output

```
results/
  qc/<sample>_qc_metrics.csv           cells kept and their QC metrics
  peaks/<sample>_peaks.rds             peak set of each sample
  populations/<sample>/populations.tsv populations built
  targets/<population>_targets.txt     target genes (and selection details)
  results/<population>/<peaks|bins>/   metrics.csv, failed.csv, predictors, config.yaml (predictions.csv.gz)
  summary/                             all_metrics.csv.gz, median_test_spearman.csv
  comparison/                          reproduction runs: per-gene differences and a summary
  pipeline_info/                       run report, timeline and trace
```

The MLP and ResNet models run separately from the exported features (see the package vignette).
