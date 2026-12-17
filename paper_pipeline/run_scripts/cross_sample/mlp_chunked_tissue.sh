#!/bin/bash
# ============================================================================
# Whole-tissue cross-sample MLP (RNA-only), in gene chunks, on CPU
# ============================================================================
# Runs scMultiPreDICT-core/shared/R/cross_mlp_chunked.R for one sample pair.
# Usage: [CHUNKS=1] [CHUNK_SIZE=100] [MEM=600G] [TIME=24:00:00] bash mlp_chunked_tissue.sh A B [--submit]
# Without --submit, prints the sbatch command only.
# ============================================================================
# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Sample pair, optional --submit, chunking and resources
A=$1; B=$2; SUBMIT=${3:-}
CHUNKS=${CHUNKS:-}; CHUNK_SIZE=${CHUNK_SIZE:-100}; MEM=${MEM:-600G}; TIME=${TIME:-24:00:00}
# Code checkout, RNA-only results, figures folder, R and Python environments; Rscript with the R library
C=${SCMP_REPO}
R=${SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22/scRNA_only
FIG=${SCMP_RESULTS_ROOT}/MANUSCRIPT_FIGURES
E=${SCMP_R_ENV}
RS="LC_ALL=C.UTF-8 LANG=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE= $E/bin/Rscript"
PY=${SCMP_PYTORCH_PYTHON}
# Log folder
LOG=$R/logs/cross_mlp_xgb; mkdir -p "$LOG"
# Chunk selection: empty = all chunks
CH=${CHUNKS:+--chunks $CHUNKS}

# Cross-sample MLP command
CMD="$RS $C/shared/R/cross_mlp_chunked.R --a $A --b $B \
  --features-root $R/data/processed/features_extracted --params pca/k20/hvg1000 \
  --cross-root $R/results/models/CROSS_DATASET --sub pca/rna_only/mode_refit/HVG --feature-arm rna_only \
  --export-root $R/data/processed/cross_mlp_chunks --mlp-module rna_only/python/mlp_model.py --python $PY \
  --audit-log $FIG/audit/deleted_paths_2026-11-13_cross_mlp_exports.txt --chunk-size $CHUNK_SIZE $CH --use-cpu"
# CPU, as the cell-type cross MLP runs; dense partition for the memory of two whole-tissue feature files
SB=(-p dense -c 8 --mem=$MEM -t $TIME -J cross_mlp_chunk_${A}_${B}
    -o "$LOG/mlp_chunked_${A}_${B}_%j.log" -e "$LOG/mlp_chunked_${A}_${B}_%j.err")
# Submit with --submit, else print the command
if [ "$SUBMIT" = --submit ]; then sbatch --parsable "${SB[@]}" --wrap="$CMD"; else echo "[dry] sbatch ${SB[*]} --wrap=\"$CMD\""; fi
