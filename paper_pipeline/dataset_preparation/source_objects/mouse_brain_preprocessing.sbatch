#!/bin/bash
#SBATCH --job-name=qc_preprocess_Mouse_Brain
#SBATCH -p compute
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.log
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=128G

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Submit from this folder. Needs SCMP_DATA_ROOT and SCMP_SOURCE_ROOT (../README.md) and an R environment with Seurat,
# Signac and SingleR on PATH; MACS2_PATH defaults to macs2 on PATH. Suggested order:
#   sbatch --export=ALL,RUN_MODE=qc_only mouse_brain_preprocessing.sbatch
#   sbatch --export=ALL,RUN_MODE=annotate_only mouse_brain_preprocessing.sbatch
#   sbatch --export=ALL,RUN_MODE=full,CELL_LABEL=largest mouse_brain_preprocessing.sbatch
#   sbatch --export=ALL,RUN_MODE=qc_only,QC_MIN_COUNT_RNA=1500,QC_MAX_COUNT_ATAC=22000,QC_MIN_TSS_ENRICHMENT=4 mouse_brain_preprocessing.sbatch

# Output root and the folder of the R script
PROJECT_ROOT="${SCMP_SOURCE_ROOT:?Set SCMP_SOURCE_ROOT}"
SCRIPT_DIR="$SLURM_SUBMIT_DIR"

# Settings passed to the R script; each can be overridden with --export
SAMPLE_NAME="${SAMPLE_NAME:-MOUSE_BRAIN}"
RUN_MODE="${RUN_MODE:-full}"
MTX_FILE="${MTX_FILE:-${SCMP_DATA_ROOT:?Set SCMP_DATA_ROOT}/MOUSE_BRAIN/filtered_feature_bc_matrix/matrix.mtx.gz}"
FEATURES_FILE="${FEATURES_FILE:-${SCMP_DATA_ROOT:?Set SCMP_DATA_ROOT}/MOUSE_BRAIN/filtered_feature_bc_matrix/features.tsv.gz}"
BARCODES_FILE="${BARCODES_FILE:-${SCMP_DATA_ROOT:?Set SCMP_DATA_ROOT}/MOUSE_BRAIN/filtered_feature_bc_matrix/barcodes.tsv.gz}"
FRAGMENT_PATH="${FRAGMENT_PATH:-${SCMP_DATA_ROOT:?Set SCMP_DATA_ROOT}/MOUSE_BRAIN/M_Brain_Chromium_Nuc_Isolation_vs_SaltyEZ_vs_ComplexTissueDP_atac_fragments.tsv.gz}"
MACS2_PATH="${MACS2_PATH:-macs2}"
PEAK_CALLING_GENOME_SIZE="${PEAK_CALLING_GENOME_SIZE:-1.87e9}"
ANNOTATION_REFERENCE="${ANNOTATION_REFERENCE:-mouse_rnaseq}"
QC_PLOTS_DIR="${QC_PLOTS_DIR:-$PROJECT_ROOT/Mouse_Brain/data/processed/qc_plots}"
SEURAT_DIR="${SEURAT_DIR:-$PROJECT_ROOT/Mouse_Brain/data/processed/seurat_obj}"
PEAKS_DIR="${PEAKS_DIR:-$PROJECT_ROOT/Mouse_Brain/data/processed/peaks_cells_output}"
BARCODE_DIR="${BARCODE_DIR:-$PROJECT_ROOT/Mouse_Brain/data/processed/celltype_specific_barcodes}"
ANNOTATION_RDS="${ANNOTATION_RDS:-$SEURAT_DIR/Mouse_Brain_With_Cell_Annotations_Multiome_processed.rds}"
QC_FILTERED_RDS="${QC_FILTERED_RDS:-$SEURAT_DIR/${SAMPLE_NAME}_qc_filtered_multiome.rds}"
SELECTED_CELLTYPE_FILE="${SELECTED_CELLTYPE_FILE:-$SEURAT_DIR/${SAMPLE_NAME}_selected_celltype.txt}"
CELL_LABEL="${CELL_LABEL:-largest}"
CELLTYPE_COLUMN="${CELLTYPE_COLUMN:-reference.main}"
N_VARIABLE_FEATURES="${N_VARIABLE_FEATURES:-3000}"
N_PCS="${N_PCS:-30}"
CLUSTER_DIMS="${CLUSTER_DIMS:-10}"
CLUSTER_RESOLUTION="${CLUSTER_RESOLUTION:-0.5}"
GENE_FRAC_THRESHOLD="${GENE_FRAC_THRESHOLD:-0.10}"
QC_MIN_COUNT_RNA="${QC_MIN_COUNT_RNA:-1000}"
QC_MAX_COUNT_RNA="${QC_MAX_COUNT_RNA:-25000}"
QC_MIN_FEATURES_RNA="${QC_MIN_FEATURES_RNA:-500}"
QC_MAX_FEATURES_RNA="${QC_MAX_FEATURES_RNA:-5000}"
QC_MAX_PERCENT_MT="${QC_MAX_PERCENT_MT:-10}"
QC_MIN_COUNT_ATAC="${QC_MIN_COUNT_ATAC:-500}"
QC_MAX_COUNT_ATAC="${QC_MAX_COUNT_ATAC:-24000}"
QC_MIN_FEATURES_ATAC="${QC_MIN_FEATURES_ATAC:-500}"
QC_MAX_FEATURES_ATAC="${QC_MAX_FEATURES_ATAC:-7500}"
QC_MIN_TSS_ENRICHMENT="${QC_MIN_TSS_ENRICHMENT:-3}"
QC_MAX_NUCLEOSOME_SIGNAL="${QC_MAX_NUCLEOSOME_SIGNAL:-1.0}"

# Print the job details
echo "============================================"
echo "Job Information"
echo "============================================"
echo "Job ID: $SLURM_JOB_ID"
echo "Job Name: $SLURM_JOB_NAME"
echo "CPUs: 8"
echo "Memory: 128G"
echo "Run Mode: $RUN_MODE"
echo "Sample Name: $SAMPLE_NAME"
echo "Cell Label Mode: $CELL_LABEL"
echo "Annotation Reference: $ANNOTATION_REFERENCE"
echo "Peak Genome Size: $PEAK_CALLING_GENOME_SIZE"
echo "Start Time: $(date)"
echo "============================================"

# Run the preprocessing with these settings
Rscript "$SCRIPT_DIR/mouse_brain_preprocessing.R" \
  --sample-name="$SAMPLE_NAME" \
  --run-mode="$RUN_MODE" \
  --mtx-file="$MTX_FILE" \
  --features-file="$FEATURES_FILE" \
  --barcodes-file="$BARCODES_FILE" \
  --fragment-path="$FRAGMENT_PATH" \
  --macs2-path="$MACS2_PATH" \
  --peak-calling-genome-size="$PEAK_CALLING_GENOME_SIZE" \
  --annotation-reference="$ANNOTATION_REFERENCE" \
  --qc-plots-dir="$QC_PLOTS_DIR" \
  --seurat-dir="$SEURAT_DIR" \
  --peaks-dir="$PEAKS_DIR" \
  --barcode-dir="$BARCODE_DIR" \
  --annotation-rds="$ANNOTATION_RDS" \
  --qc-filtered-rds="$QC_FILTERED_RDS" \
  --selected-celltype-file="$SELECTED_CELLTYPE_FILE" \
  --cell-label="$CELL_LABEL" \
  --celltype-column="$CELLTYPE_COLUMN" \
  --n-variable-features="$N_VARIABLE_FEATURES" \
  --n-pcs="$N_PCS" \
  --cluster-dims="$CLUSTER_DIMS" \
  --cluster-resolution="$CLUSTER_RESOLUTION" \
  --gene-frac-threshold="$GENE_FRAC_THRESHOLD" \
  --qc-min-count-rna="$QC_MIN_COUNT_RNA" \
  --qc-max-count-rna="$QC_MAX_COUNT_RNA" \
  --qc-min-features-rna="$QC_MIN_FEATURES_RNA" \
  --qc-max-features-rna="$QC_MAX_FEATURES_RNA" \
  --qc-max-percent-mt="$QC_MAX_PERCENT_MT" \
  --qc-min-count-atac="$QC_MIN_COUNT_ATAC" \
  --qc-max-count-atac="$QC_MAX_COUNT_ATAC" \
  --qc-min-features-atac="$QC_MIN_FEATURES_ATAC" \
  --qc-max-features-atac="$QC_MAX_FEATURES_ATAC" \
  --qc-min-tss-enrichment="$QC_MIN_TSS_ENRICHMENT" \
  --qc-max-nucleosome-signal="$QC_MAX_NUCLEOSOME_SIGNAL"

echo ""
echo "Job completed at $(date)"
echo "Exit code: $?"
