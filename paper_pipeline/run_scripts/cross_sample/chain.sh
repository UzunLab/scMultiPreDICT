#!/bin/bash
# Runs the cross-sample setup in order after the input-object builds of dataset_preparation/13_crosssample_manifest.R:
# combined step 2 of the test tissues -> of the test cell types -> forward transfer on consensus peaks ->
# reverse transfer and RNA-only baselines (setup.sh).
# Each phase waits until no job of the test samples is left in the queue and stops if one of them did not complete.
# Usage: SCMP_REPO=<paper_pipeline folder> PATTERN='E7\.5_rep1' [FROM=pairs] bash chain.sh   (in the background)
#        FROM=pairs resumes at the forward transfer when the splits are already done

# Stop on errors, unset variables and failed pipes; SCMP_REPO and PATTERN must be set
set -euo pipefail
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
: "${PATTERN:?Set PATTERN to a regex matching the test samples job names}"
# Scripts folder, job-name pattern and start time
P=${SCMP_REPO}/run_scripts/cross_sample
JOBS="$PATTERN|build_crosssample"
START=$(date +%Y-%m-%dT%H:%M:%S)

# Waits until no test-sample job is queued, then stops if any test-sample job since START failed
wait_jobs() {
  sleep 60
  while squeue -u "$USER" -h -o %j | grep -qE "$JOBS"; do sleep 120; done
  local bad
  bad=$(sacct -u "$USER" -S "$START" -X -n -P --format=JobID,JobName,State | grep -E "$JOBS" \
        | grep -vE '\|(COMPLETED|RUNNING|PENDING)$' || true)
  [ -n "$bad" ] && { echo "Failed jobs after $1:"; echo "$bad"; exit 1; }
  echo "$(date): $1 done"
}

# Splits of the test tissues, then of the test cell types, unless resuming at the pairs
if [ "${FROM:-}" != "pairs" ]; then
  wait_jobs "input objects"
  bash "$P/setup.sh" tissue
  wait_jobs "tissue splits"
  bash "$P/setup.sh" celltypes
  wait_jobs "cell-type splits"
fi
# Forward transfer on consensus peaks, then reverse transfer and RNA-only baselines
bash "$P/setup.sh" pairs
wait_jobs "consensus features and forward transfer"
bash "$P/setup.sh" reverse
wait_jobs "reverse transfer and RNA-only baselines"
echo "$(date): cross-sample transfer finished"
