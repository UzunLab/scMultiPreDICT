#!/bin/bash
# Submits atac_consensus_features.sbatch for both samples of each cross-sample pair, cell types and whole tissues
# (Figure 5, ATAC only).
# A sample is submitted only if its ATAC-only smoothing is complete (four smoothed_*/train_transforms files, no
# metacell_<sample> job queued or running), its RNA-only metacells (the target) exist, and its peak_consensus feature
# folder does not exist yet (no overwrite).
# Dry run by default; pass --submit to submit.
# Usage: bash submit_atac_consensus_features.sh [--submit]

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Submit only with --submit
SUBMIT=false; [[ ${1:-} == --submit ]] && SUBMIT=true
# Scripts folder, results folder, consensus BED folder and log folder
HERE=${SCMP_REPO}/run_scripts/cross_sample
T=${SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22
BED_ROOT=$T/scRNA_scATAC/data/processed/consensus_peaks
LOG_DIR=$T/scATAC_only/logs/peak_consensus_features
# Reference:test sample pairs
PAIRS="E7.5_rep2_ExE_ectoderm:E7.5_rep1_ExE_ectoderm E7.5_rep2_ExE_endoderm:E7.5_rep1_ExE_endoderm
E7.5_rep2_Mesenchyme:E7.5_rep1_Mesenchyme E7.5_rep2_Nascent_mesoderm:E7.5_rep1_Nascent_mesoderm
E7.5_rep2_Rostral_neurectoderm:E7.5_rep1_Rostral_neurectoderm PBMC_10K_D1_Bcell:PBMC_10K_D2_Bcell
PBMC_10K_D1_Mono:PBMC_10K_D2_Mono PBMC_10K_D1_NK:PBMC_10K_D2_NK PBMC_10K_D1_Tcells:PBMC_10K_D2_Tcells
E7.5_rep2:E7.5_rep1 PBMC_10K_D1_All:PBMC_10K_D2_All"

# Create the log folder on a live run
$SUBMIT && mkdir -p "$LOG_DIR"
for PAIR in $PAIRS; do
  # Samples and consensus BED of the pair
  A=${PAIR%%:*}; B=${PAIR##*:}
  BED=$BED_ROOT/${A}_vs_${B}/consensus_peaks.bed.gz
  for S in $A $B; do
    # Smoothing and output folders of the sample
    MC=$T/scATAC_only/data/processed/metacells/$S/lsi/k20
    OUT=$T/scATAC_only/data/processed/features_extracted/$S/lsi/k20/w250kb/peak_consensus
    # Checks: BED present, smoothing complete, output not present
    if [[ ! -f $BED ]]; then echo "SKIP $S: BED missing ($BED)"; continue; fi
    if [[ -e $OUT ]]; then echo "SKIP $S: output already exists ($OUT)"; continue; fi
    if squeue -u "$USER" -h -o "%j" | grep -qx "metacell_$S"; then echo "WAIT $S: metacell job still queued or running"; continue; fi
    MISSING=$(for f in smoothed_train smoothed_validation smoothed_test train_transforms; do [[ -f $MC/$f.rds ]] || echo -n "$f "; done)
    if [[ -n $MISSING ]]; then echo "WAIT $S: smoothing files missing: $MISSING"; continue; fi
    # Target (y): RNA-only metacells (PCA smoothing) of the same sample
    RNA_MC=$T/scRNA_only/data/processed/metacells/$S/pca/k20
    MISSING=$(for f in smoothed_train smoothed_validation smoothed_test; do [[ -f $RNA_MC/$f.rds ]] || echo -n "$f "; done)
    if [[ -n $MISSING ]]; then echo "WAIT $S: RNA-only metacell files missing: $MISSING"; continue; fi
    # Whole tissues: more memory and time than the script default (RNA + ATAC consensus step peaked at ~250 GB)
    RES=(); case $S in E7.5_rep1|E7.5_rep2|PBMC_10K_D1_All|PBMC_10K_D2_All) RES=(--mem=256G --time=2-00:00:00);; esac
    # sbatch command; submit with --submit, else print it
    CMD=(sbatch --job-name="atac_consensus_feat_$S" --output="$LOG_DIR/${S}_%j.log" --error="$LOG_DIR/${S}_%j.err" "${RES[@]}"
         "$HERE/atac_consensus_features.sbatch" "$S" "$BED")
    if $SUBMIT; then echo "SUBMIT $S: $("${CMD[@]}")"; else echo "READY $S (dry run): ${CMD[*]}"; fi
  done
done
