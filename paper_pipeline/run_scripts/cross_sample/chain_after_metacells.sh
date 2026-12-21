#!/bin/bash
# Waits for the metacell jobs (combined step 3) of the cross-sample test contexts, then reruns
# chain.sh from the pairs for E7.5 rep1, PBMC D2 and BMMC s4d8. Stops if a metacell job did not complete.
# Usage: bash chain_after_metacells.sh <comma-separated metacell job ids>   (in the background)

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Metacell job IDs, scripts folder and log folder
JOBS="${1:?Give the metacell job ids}"
P=${SCMP_REPO}/run_scripts/cross_sample
LOGS=${SCMP_RESULTS_ROOT}/DATASET_PREP_2026-11-04/logs
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"

# Waits until no metacell job is queued, then stops if any of them did not complete
while [ -n "$(squeue -h -j "$JOBS" 2>/dev/null)" ]; do sleep 120; done
bad=$(sacct -j "$JOBS" -X -n -P --format=JobID,JobName,State | grep -v '|COMPLETED$' || true)
[ -n "$bad" ] && { echo "Metacell jobs not completed:"; echo "$bad"; exit 1; }
echo "$(date): metacells done"

# One chain per test sample, from the pairs
for s in "E7\.5_rep1:E7.5_rep1" "PBMC_10K_D2:PBMC_D2" "BMMC_s4d8:BMMC_s4d8"; do
  PATTERN=${s%%:*} ONLY=${s%%:*} FROM=pairs nohup bash "$P/chain.sh" > "$LOGS/chain_${s##*:}_resume2.log" 2>&1 &
  echo "started chain ${s##*:} (pid $!)"
done
