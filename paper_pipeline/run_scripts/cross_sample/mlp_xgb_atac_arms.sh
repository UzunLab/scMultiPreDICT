#!/bin/bash
# ============================================================================
# Cross-sample XGBoost and MLP (refit mode) for the ATAC-only and RNA + ATAC arms, one sample pair, both directions
# ============================================================================
# Features: the consensus-peak features of each arm in the GPFS snapshot of 2026-11-11 (read in place, not copied);
# the same files the random forest and linear cross runs of Figure 5 used:
#   atac      scATAC_only/.../features_extracted/<s>/lsi/k20/w250kb/peak_consensus  (ATAC-only LSI smoothing, y = RNA-only metacells)
#   combined  scRNA_scATAC/.../features_extracted/<s>/pca_lsi/k20/w250kb_hvg1000/peak_consensus
# XGBoost   combined/R/05b_cross_dataset_xgboost.R, one job per direction
# MLP       shared/R/cross_mlp_chunked.R, one job for both directions: exports CHUNK_SIZE genes at a time with the arm's
#           export functions, runs shared/python/mlp_cross_dataset.py on CPU, checks every gene and the shared predictors
#           against the random forest, then deletes the chunk's CSVs (audit log)
# Other sample: its test split. A transfer whose output folder exists is skipped (never overwritten).
# MODELS: models to run (default "xgb mlp").
# Usage: [MODELS="xgb"] [XPART=dense XMEM=500G XTIME=36:00:00] [MPART=dense MEM=500G TIME=48:00:00] [CHUNK_SIZE=100]
#        bash mlp_xgb_atac_arms.sh <atac|combined> <sample A> <sample B> [--submit]   (dry run without --submit)
# ============================================================================
# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Arm, sample pair, optional --submit and models to run
ARM=${1:?atac or combined}; A=${2:?sample A}; B=${3:?sample B}; SUBMIT=${4:-}
MODELS=${MODELS:-xgb mlp}
has() { [[ " $MODELS " == *" $1 "* ]]; }
# Code checkout, results and snapshot folders, figures folder, and the R and Python environments
C=${SCMP_REPO}
T=${SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22
SNAP=${SCMP_SNAPSHOT_ROOT}/TARGETS1000_2026-10-22
FIG=${SCMP_RESULTS_ROOT}/MANUSCRIPT_FIGURES
E=${SCMP_R_ENV}
RS="LC_ALL=C.UTF-8 LANG=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE= $E/bin/Rscript"
PY=${SCMP_PYTORCH_PYTHON}

# Arm folder, feature path below the sample, results path below the transfer (random forest; XGBoost and MLP), code arm
case $ARM in
  atac)     AD=scATAC_only;  PARAMS=lsi/k20/w250kb/peak_consensus
            RF_SUB=lsi/peak_consensus/mode_refit/HVG; SUB=$RF_SUB; CODE=atac_only;;
  combined) AD=scRNA_scATAC; PARAMS=pca_lsi/k20/w250kb_hvg1000/peak_consensus
            RF_SUB=pca_lsi/k20/w250kb_hvg1000/rf100_seed123/peak_consensus/peak_consensus/HVG
            SUB=pca_lsi/k20/w250kb_hvg1000/mode_refit/peak_consensus/peak_consensus/HVG; CODE=combined;;
  *) echo "arm must be atac or combined" >&2; exit 1;;
esac
# Snapshot feature folder, cross-sample results folder and log folder (created on a live run)
FEAT=$SNAP/$AD/data/processed/features_extracted
CROSS=$T/$AD/results/models/CROSS_DATASET
LOG=$T/$AD/logs/cross_mlp_xgb; [ "$SUBMIT" = --submit ] && mkdir -p "$LOG"

# Both feature files must be in the snapshot, and both random forest runs must exist (the MLP check reads them)
for s in "$A" "$B"; do [ -f "$FEAT/$s/$PARAMS/HVG/gene_specific_features.rds" ] || { echo "Missing in snapshot: $FEAT/$s/$PARAMS" >&2; exit 1; }; done
for p in "${A}_to_$B" "${B}_to_$A"; do [ -f "$CROSS/LINEAR_AND_TREE_BASED/$p/$RF_SUB/all_genes_cross_dataset_metrics.csv" ] || { echo "Missing random forest run: $p" >&2; exit 1; }; done

# Memory from the larger feature file of the pair (GB); partition dense above the 384 GB compute nodes
size_gb() { du -s --apparent-size -BG "$FEAT/$1/$PARAMS/HVG/gene_specific_features.rds" | cut -f1 | tr -d G; }
sa=$(size_gb "$A"); sb=$(size_gb "$B"); big=$(( sa > sb ? sa : sb ))
part() { [ "${1%G}" -gt 370 ] && echo dense || echo compute; }
XMEM=${XMEM:-$(( big * 3 + 16 ))G}; XPART=${XPART:-$(part $XMEM)}; XTIME=${XTIME:-12:00:00}
MEM=${MEM:-$(( big * 3 + 32 ))G}; MPART=${MPART:-$(part $MEM)}; TIME=${TIME:-24:00:00}; CHUNK_SIZE=${CHUNK_SIZE:-100}
echo "$ARM | $A <-> $B | features ${sa}G / ${sb}G (snapshot 2026-11-11)"
echo "XGBoost: $XMEM, $XPART, $XTIME | MLP: $MEM, $MPART, $TIME, chunks of $CHUNK_SIZE genes"

# Submit with --submit, else print the command and return a placeholder ID
run() { if [ "$SUBMIT" = --submit ]; then sbatch --parsable "$@"; else echo "[dry] sbatch $*" >&2; echo DRY; fi; }

# XGBoost, one job per direction
for dir in "$A $B" "$B $A"; do
  set -- $dir; S=$1; U=$2; PAIR=${S}_to_${U}
  # XGBoost unless left out or already done
  xo=$CROSS/XGBOOST/$PAIR/$SUB
  if ! has xgb; then :; elif [ -e "$xo" ]; then echo "XGBoost $PAIR: output exists, skipped"; else
    j=$(run -p $XPART -J cross_xgb_${ARM}_$PAIR -c 8 --mem=$XMEM -t $XTIME -o "$LOG/xgb_${PAIR}_%j.log" -e "$LOG/xgb_${PAIR}_%j.err" \
          --wrap="$RS $C/combined/R/05b_cross_dataset_xgboost.R --train-features $FEAT/$S/$PARAMS --test-features $FEAT/$U/$PARAMS \
                  --train-dataset $S --test-dataset $U --feature-arm peak_consensus --output-dir $xo --gene-set HVG --external-splits test --cores 8")
    echo "XGBoost $PAIR: $j"
  fi
done

# MLP, both directions in one job (chunks with results are skipped by the R script)
if has mlp; then
  # Skip when both directions already have results
  if [ -e "$CROSS/MLP/${A}_to_$B/$SUB/all_genes_cross_dataset_metrics.csv" ] && [ -e "$CROSS/MLP/${B}_to_$A/$SUB/all_genes_cross_dataset_metrics.csv" ]; then
    echo "MLP $A <-> $B: combined tables exist, skipped"
  else
    # Chunked MLP command for both directions
    CMD="$RS $C/shared/R/cross_mlp_chunked.R --a $A --b $B --features-root $FEAT --params $PARAMS \
      --cross-root $CROSS --sub $SUB --rf-sub $RF_SUB --feature-arm peak_consensus \
      --export-root $T/$AD/data/processed/cross_mlp_chunks --mlp-module $CODE/python/mlp_model.py --python $PY \
      --audit-log $FIG/audit/deleted_paths_2026-11-16_cross_mlp_exports_atac_arms.txt --chunk-size $CHUNK_SIZE --use-cpu"
    j=$(run -p $MPART -J cross_mlp_${ARM}_${A}_${B} -c 8 --mem=$MEM -t $TIME \
          -o "$LOG/mlp_${A}_${B}_%j.log" -e "$LOG/mlp_${A}_${B}_%j.err" --wrap="$CMD")
    echo "MLP $A <-> $B: $j"
  fi
fi
