#!/bin/bash
# Runs the embryo time-course setup in order after the input-object builds of dataset_preparation/11_timecourse_manifest.R:
# combined step 2 of the whole tissues -> of the cell types -> union targets -> all models (timecourse_setup.sh).
# Each phase waits until no time-course job is left in the queue and stops if one of them did not complete.
# Usage: SCMP_REPO=<paper_pipeline folder> bash timecourse_chain.sh   (run in the background; log in DATASET_PREP_2026-11-03/logs)

# Stop on errors, unset variables and failed pipes; SCMP_REPO must be set
set -euo pipefail
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Scripts folder, job-name pattern and start time
P=${SCMP_REPO}/run_scripts/sample_groups
PATTERN='E8\.0_rep1|E8\.5_rep1|E8\.75_rep1|build_timecourse'
START=$(date +%Y-%m-%dT%H:%M:%S)

# Waits until no time-course job is queued, then stops if any time-course job since START failed
wait_jobs() {
  sleep 60
  while squeue -u "$USER" -h -o %j | grep -qE "$PATTERN"; do sleep 60; done
  local bad
  bad=$(sacct -u "$USER" -S "$START" -X -n -P --format=JobID,JobName,State | grep -E "$PATTERN" \
        | grep -vE '\|(COMPLETED|RUNNING|PENDING)$' || true)
  [ -n "$bad" ] && { echo "Failed jobs after $1:"; echo "$bad"; exit 1; }
  echo "$(date): $1 done"
}

# Splits of the whole tissues, then of the cell types, then the union targets and all models
wait_jobs "input objects"
bash "$P/timecourse_setup.sh" tissue
wait_jobs "tissue splits"
bash "$P/timecourse_setup.sh" celltypes
wait_jobs "cell-type splits and targets"
bash "$P/timecourse_setup.sh" union
bash "$P/timecourse_setup.sh" models
echo "$(date): all time-course models submitted"
