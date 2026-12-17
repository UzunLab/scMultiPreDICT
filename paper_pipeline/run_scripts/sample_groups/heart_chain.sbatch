#!/bin/bash
# Runs the heart setup in order after the input objects (heart_setup.sh): whole-tissue split -> cell-type splits and
# targets -> union targets -> disk check -> peak models and bin models -> XGBoost, MLP and ResNet on the bin features.
# Each phase waits until no heart job is queued and stops if a heart job since the chain started did not complete.
# The disk check stops the chain if the fileset would pass its soft limit; rerun after freeing space with: --from-models
# --from-bin-models waits for the peak and bin jobs already queued, then submits the last phase.
# Usage: sbatch --dependency=afterok:<input-object job> heart_chain.sbatch [--from-models|--from-bin-models]
#SBATCH --job-name=heart_chain
#SBATCH -p compute
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH --time=12-00:00:00

set -euo pipefail
# This job's Slurm settings kept out of the jobs it submits
for VAR in $(env | grep -oE '^SLURM[A-Z_]*'); do unset "$VAR"; done
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Setup script, job-name pattern and start time
SETUP=${SCMP_REPO}/run_scripts/sample_groups/heart_setup.sh
PATTERN=HUMAN_HEART_RV
START=$(date +%Y-%m-%dT%H:%M:%S)
# Space the heart runs are expected to write, and the fileset soft limit (GB)
NEED_GB=1500
SOFT_LIMIT_GB=29696

# Waits until no heart job is queued, then stops if any heart job since START failed
wait_jobs() {
  sleep 120
  while [ -n "$(squeue -u "$USER" -h -o %j | grep "$PATTERN" || true)" ]; do sleep 120; done
  local bad
  bad=$(sacct -u "$USER" -S "$START" -X -n -P --format=JobID,JobName,State | grep "$PATTERN" \
        | grep -vE '\|(COMPLETED|RUNNING|PENDING)$' || true)
  [ -n "$bad" ] && { echo "Failed jobs after $1:"; echo "$bad"; exit 1; }
  echo "$(date): $1 done"
}

# Splits and targets, unless resuming
if [ "${1:-}" != "--from-models" ] && [ "${1:-}" != "--from-bin-models" ]; then
  bash "$SETUP" tissue
  wait_jobs "tissue split"
  bash "$SETUP" celltypes
  wait_jobs "cell-type splits and targets"
  bash "$SETUP" union
fi

# Disk check, then the peak and bin models, unless resuming at the bin models
if [ "${1:-}" != "--from-bin-models" ]; then
  # Stops if the expected output would take the fileset past its soft limit
  USED_GB=$(/usr/lpp/mmfs/bin/mmlsquota -j uzunlab --block-size G gpfs | awk '$2 == "FILESET" {print $3}')
  echo "$(date): fileset used ${USED_GB} GB, expected output ${NEED_GB} GB, soft limit ${SOFT_LIMIT_GB} GB"
  [ $((USED_GB + NEED_GB)) -le "$SOFT_LIMIT_GB" ] || { echo "Not enough space: free more, then rerun with --from-models"; exit 1; }

  bash "$SETUP" models
  bash "$SETUP" bins
fi
wait_jobs "peak models and bin models"
# New models on the bin features
bash "$SETUP" bin_models
wait_jobs "XGBoost, MLP and ResNet on the bin features"
echo "$(date): all heart runs finished"
