#!/bin/bash
# Builds ATAC-only consensus-peak features for one sample (cross-sample Figure 5, ATAC only): the ATAC-only config
# (LSI smoothing) with the pair's consensus BED from the RNA + ATAC run, so both arms use the same peaks.
# Runs step 1 of atac_only/run_pipeline_peak_consensus.R (feature extraction only, no models).
# Output: <ATAC-only features>/<sample>/lsi/k20/w250kb/peak_consensus
# Usage: sbatch atac_consensus_features.sbatch <sample> <consensus BED>   (submitted by submit_atac_consensus_features.sh)
#SBATCH -p compute
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Sample, consensus BED, code checkout, ATAC-only config and R environment
SAMPLE=$1
BED=$2
CORE=${SCMP_REPO}
CONFIG=${SCMP_RUNS_ROOT}/TARGETS1000/scATAC_only/configs/$SAMPLE/config.R
E=${SCMP_R_ENV}

# Inputs must exist before anything runs
[[ -f $CONFIG ]] || { echo "Config not found: $CONFIG" >&2; exit 1; }
[[ -f $BED ]] || { echo "Consensus BED not found: $BED" >&2; exit 1; }

# Print the inputs, then run step 1 with the R library
echo "Sample: $SAMPLE"; echo "Config: $CONFIG"; echo "BED:    $BED"
export SCMP_REPO=$CORE
LC_ALL=C.UTF-8 LANG=C.UTF-8 R_LIBS=$E/lib/R/library R_LIBS_USER=$E/lib/R/library R_LIBS_SITE="" \
  $E/bin/Rscript $CORE/atac_only/run_pipeline_peak_consensus.R --config "$CONFIG" --consensus-bed "$BED" --steps 1
