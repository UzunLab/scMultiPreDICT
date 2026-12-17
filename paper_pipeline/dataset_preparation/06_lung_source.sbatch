#!/bin/bash
# Lung source step: fragments copied to the project's data folder (first run only), matrices exported
# (04_lung_matrix_export.py, first run only), then 06_lung_source.R with the arguments given to this script.
# Submit from this folder. Needs SCMP_ENCODE_RAW_DIR, SCMP_DATA_ROOT and SCMP_RESULTS_ROOT (README.md), an R environment
# with Seurat, Signac and SingleR on PATH, and PYTHON set to a Python with anndata, scipy and pandas (default: python).
# Usage: sbatch 06_lung_source.sbatch --metrics-only   (QC metrics and distributions)
#        sbatch 06_lung_source.sbatch                  (QC filter, labels, source object and manifest)
#SBATCH --job-name=lung_source
#SBATCH -p compute
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=lung_source_%j.log

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Submit folder, source library, own data folder, preparation folder and Python
P="$SLURM_SUBMIT_DIR"
SOURCE="${SCMP_ENCODE_RAW_DIR:?Set SCMP_ENCODE_RAW_DIR}/ENCODE_multiome_10x_raw/lung_adult/ENCDO528BHB_ENCBS709MGO"
DATA="${SCMP_DATA_ROOT:?Set SCMP_DATA_ROOT}/HUMAN_LUNG_ENCODE"
PREP="${SCMP_RESULTS_ROOT:?Set SCMP_RESULTS_ROOT}/DATASET_PREP_2026-11-06"
PY="${PYTHON:-python}"
export LC_ALL=C.UTF-8 LANG=C.UTF-8

# Own copy of the fragments and index, with checksums compared to the source files
if [ ! -f "$DATA/fragments_atac_barcodes.tsv.gz.tbi" ]; then
  mkdir -p "$DATA"
  cp "$SOURCE/fragments_atac_barcodes.tsv.gz" "$SOURCE/fragments_atac_barcodes.tsv.gz.tbi" "$DATA/"
  ( cd "$SOURCE" && md5sum fragments_atac_barcodes.tsv.gz fragments_atac_barcodes.tsv.gz.tbi ) > "$DATA/md5_source.txt"
  ( cd "$DATA" && md5sum -c md5_source.txt )
fi

# Matrix Market exports
if [ ! -f "$PREP/lung/atac_tiles/barcodes.tsv.gz" ]; then
  "$PY" "$P/04_lung_matrix_export.py"
fi

# Run the R step with this script's arguments
Rscript "$P/06_lung_source.R" "$@"
