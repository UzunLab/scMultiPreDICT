#!/bin/bash
# Heart right ventricle source step: fragments and index copied to the project's data folder, matrices exported and
# atlas subset made (each on the first run only), then 10_heart_source.R with the arguments given to this script.
# Submit from this folder. Needs SCMP_ENCODE_RAW_DIR, SCMP_DATA_ROOT and SCMP_RESULTS_ROOT (README.md), an R environment
# with Seurat, Signac and SingleR on PATH, and PYTHON set to a Python with anndata, scipy and pandas (default: python).
# Usage: sbatch -J heart_rv_source 10_heart_source.sbatch heart_rv --metrics-only   (QC metrics and distributions)
#        sbatch -J heart_rv_source 10_heart_source.sbatch heart_rv                  (QC filter, labels, source object, manifest)
#SBATCH -p compute
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.log

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Submit folder, raw ENCODE folder, data root, preparation folder and Python
P="$SLURM_SUBMIT_DIR"
HUMAN="${SCMP_ENCODE_RAW_DIR:?Set SCMP_ENCODE_RAW_DIR}"
ROOT="${SCMP_DATA_ROOT:?Set SCMP_DATA_ROOT}"
PREP="${SCMP_RESULTS_ROOT:?Set SCMP_RESULTS_ROOT}/DATASET_PREP_2026-11-06"
PY="${PYTHON:-python}"
export LC_ALL=C.UTF-8 LANG=C.UTF-8

# Tissue key from the first argument
TISSUE=$1
# Source library, own data folder and atlas folder of the tissue
case "$TISSUE" in
  heart_rv) SOURCE=$HUMAN/ENCODE_heart/heart_rv_adult_ENCDO411EVD;  DATA=$ROOT/HUMAN_HEART_RV_ENCODE; ATLAS=HEART_LITVINUKOVA ;;
  *) echo "Unknown tissue: $TISSUE" >&2; exit 1 ;;
esac

# Own copy of the fragments and index, with checksums compared to the source files
if [ ! -f "$DATA/md5_source.txt" ]; then
  mkdir -p "$DATA"
  cp "$SOURCE/fragments_atac_barcodes.tsv.gz" "$SOURCE/fragments_atac_barcodes.tsv.gz.tbi" "$DATA/"
  ( cd "$SOURCE" && md5sum fragments_atac_barcodes.tsv.gz fragments_atac_barcodes.tsv.gz.tbi ) > "$DATA/md5_source.tmp"
  ( cd "$DATA" && md5sum -c md5_source.tmp )
  mv "$DATA/md5_source.tmp" "$DATA/md5_source.txt"
fi

# Matrix Market exports
if [ ! -f "$PREP/$TISSUE/atac_tiles/barcodes.tsv.gz" ]; then
  "$PY" "$P/07_heart_matrix_export.py" "$SOURCE/screen" "$PREP/$TISSUE"
fi

# Atlas subset
if [ ! -f "$ROOT/REFERENCES/$ATLAS/subset_500_per_label/labels.tsv" ]; then
  "$PY" "$P/08_heart_reference_export.py" "$TISSUE"
fi

# Run the R step with this script's arguments
Rscript "$P/10_heart_source.R" "$@"
