#!/bin/bash
# Cross-sample MLP and XGBoost (refit mode), RNA-only arm, one sample pair in both directions (A -> B and B -> A):
#   XGBoost   combined/R/05b_cross_dataset_xgboost.R on the step-2 features of both samples
#   MLP       PyTorch exports of both samples (rna_only/R/11_export_features_for_pytorch.R, skipped when present),
#             then shared/python/mlp_cross_dataset.py with the internal MLP settings (rna_submit_settings.sh MLP_ARGS)
# Other sample: its test split (as the linear and tree cross runs of Figure 5). A transfer whose output folder exists
# is skipped (never overwritten). AFTER: job id(s) the jobs wait for (e.g. the feature extraction).
# The exports are not deleted here (after the MLP results are checked, with audit logging).
# MODELS: models to run (default "xgb mlp"; "xgb" leaves out the exports and the MLP).
# Usage: [AFTER=<jobid[:jobid]>] [MODELS="xgb"] [XPART=dense XMEM=700G XTIME=36:00:00] bash mlp_xgb_rna.sh <sample A> <sample B> [--submit]
#        (dry run without --submit)

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Sample pair, optional --submit and models to run
A=${1:?sample A}; B=${2:?sample B}; SUBMIT=${3:-}
MODELS=${MODELS:-xgb mlp}
has() { [[ " $MODELS " == *" $1 "* ]]; }
# Code checkout, configs, RNA-only results and their feature, export, cross-sample and log folders
C=${SCMP_REPO}
CFG=${SCMP_RUNS_ROOT}/TARGETS1000/scRNA_only/configs
R=${SCMP_RESULTS_ROOT}/TARGETS1000_2026-10-22/scRNA_only
FEAT=$R/data/processed/features_extracted
EXP=$R/data/processed/features_extracted_pytorch
CROSS=$R/results/models/CROSS_DATASET
LOG=$R/logs/cross_mlp_xgb; mkdir -p "$LOG"
PARAMS=pca/k20/hvg1000
SUB=pca/rna_only/mode_refit/HVG
# R and Python environments, MLP settings and optional dependency
E=${SCMP_R_ENV}
RS="LC_ALL=C.UTF-8 LANG=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE= $E/bin/Rscript"
PY=${SCMP_PYTORCH_PYTHON}
MLP_ARGS="--hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123"
DEP=${AFTER:+--dependency=afterok:$AFTER}

# Memory from the larger feature file of the pair (GB); exports and MLP read one gene at a time
size_gb() { du -s --apparent-size -BG "$FEAT/$1/$PARAMS/HVG/gene_specific_features.rds" 2>/dev/null | cut -f1 | tr -d G || echo 0; }
sa=$(size_gb "$A"); sb=$(size_gb "$B"); big=$(( sa > sb ? sa : sb )); [ "$big" -gt 0 ] || big=8
XMEM=${XMEM:-$(( big * 3 + 16 ))G}
# XGBoost partition and time (whole tissues: XPART=dense, larger XMEM and XTIME)
XPART=${XPART:-compute}; XTIME=${XTIME:-12:00:00}
echo "$A <-> $B | features ${sa}G / ${sb}G | XGBoost memory $XMEM, partition $XPART, time $XTIME"

# Submit with --submit, else print the command and return a placeholder ID
run() { if [ "$SUBMIT" = --submit ]; then sbatch --parsable "$@"; else echo "[dry] sbatch $*" >&2; echo DRY; fi; }

# Exports of both samples (skipped when present)
EXPJ=()
for s in "$A" "$B"; do
  has mlp || break
  if [ -d "$EXP/$s/$PARAMS/HVG" ]; then echo "export $s: present"; continue; fi
  j=$(run -p compute -J export_$s -c 4 --mem=$(( big * 2 + 16 ))G -t 08:00:00 $DEP -o "$LOG/export_${s}_%j.log" -e "$LOG/export_${s}_%j.err" \
        --wrap="export SCMULTIPREDICT_CONFIG=$CFG/$s/config.R SCMULTIPREDICT_GENE_SET=HVG; $RS $C/rna_only/R/11_export_features_for_pytorch.R")
  echo "export $s: $j"; EXPJ+=("$j")
done
# MLP jobs wait for the exports, else for AFTER
MDEP=$DEP
if [ ${#EXPJ[@]} -gt 0 ]; then MDEP="--dependency=afterok:$(IFS=:; echo "${EXPJ[*]}")"; fi

# Both directions
for dir in "$A $B" "$B $A"; do
  set -- $dir; S=$1; T=$2; PAIR=${S}_to_${T}
  # XGBoost unless left out or already done
  xo=$CROSS/XGBOOST/$PAIR/$SUB
  if ! has xgb; then :; elif [ -e "$xo" ]; then echo "XGBoost $PAIR: output exists, skipped"; else
    j=$(run -p $XPART -J cross_xgb_$PAIR -c 8 --mem=$XMEM -t $XTIME $DEP -o "$LOG/xgb_${PAIR}_%j.log" -e "$LOG/xgb_${PAIR}_%j.err" \
          --wrap="$RS $C/combined/R/05b_cross_dataset_xgboost.R --train-features $FEAT/$S/$PARAMS --test-features $FEAT/$T/$PARAMS \
                  --train-dataset $S --test-dataset $T --feature-arm rna_only --output-dir $xo --gene-set HVG --external-splits test --cores 8")
    echo "XGBoost $PAIR: $j"
  fi
  # MLP unless left out or already done
  mo=$CROSS/MLP/$PAIR/$SUB
  if ! has mlp; then :; elif [ -e "$mo" ]; then echo "MLP $PAIR: output exists, skipped"; else
    j=$(run -p compute -J cross_mlp_$PAIR -c 8 --mem=32G -t 12:00:00 $MDEP -o "$LOG/mlp_${PAIR}_%j.log" -e "$LOG/mlp_${PAIR}_%j.err" \
          --wrap="$PY -u $C/shared/python/mlp_cross_dataset.py --mlp-module $C/rna_only/python/mlp_model.py \
                  --source-dir $EXP/$S/$PARAMS/HVG --external-dir $EXP/$T/$PARAMS/HVG --output-dir $mo \
                  --train-dataset $S --test-dataset $T --feature-arm rna_only --gene-set HVG --external-splits test $MLP_ARGS --use-cpu")
    echo "MLP $PAIR: $j"
  fi
done
