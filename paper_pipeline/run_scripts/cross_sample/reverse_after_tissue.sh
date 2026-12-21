#!/bin/bash
# Waits for the tissue forward pairs (BMMC on the compute partition; E7.5 and PBMC on the memory partition, which they need for
# more than 256 GB of memory), then submits the reverse transfer and RNA-only baselines of the cross-sample pairs:
#   cell-type pairs: setup.sh reverse (compute partition, default settings)
#   tissue pairs:    the same two submissions on the memory partition, 900 GB, 8 workers
# Stops if a forward job did not complete.
# Usage: bash reverse_after_tissue.sh <comma-separated forward job ids>   (in the background)
# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Forward job IDs and the memory-partition settings
JOBS="${1:?Give the forward job ids}"
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
MEMORY_SETTINGS=${SCMP_RUNS_ROOT}/TARGETS1000/scRNA_scATAC/jobs/settings/combined_submit_settings_memory.sh
# Wait until no forward job is queued, then stop if any did not complete
while [ -n "$(squeue -h -j "$JOBS" 2>/dev/null)" ]; do sleep 120; done
bad=$(sacct -j "$JOBS" -X -n -P --format=JobID,JobName,State | grep -v '|COMPLETED$' || true)
[ -n "$bad" ] && { echo "Forward jobs not completed:"; echo "$bad"; exit 1; }
echo "$(date): tissue forward pairs done"

# Cell-type pairs (test contexts other than the three whole tissues)
ONLY='_(ExE_ectoderm|ExE_endoderm|Rostral_neurectoderm|Nascent_mesoderm|Mesenchyme|Tcells|Mono|NK|Bcell|CD8pos_T|Naive_CD20pos_B)$' \
  bash ${SCMP_REPO}/run_scripts/cross_sample/setup.sh reverse

# Tissue pairs: as phase "reverse" of setup.sh, on the memory partition
FORWARD="E7.5_rep2:E7.5_rep1,PBMC_10K_D1_All:PBMC_10K_D2_All,BMMC_s4d1_All:BMMC_s4d8_All"
BACKWARD="E7.5_rep1:E7.5_rep2,PBMC_10K_D2_All:PBMC_10K_D1_All,BMMC_s4d8_All:BMMC_s4d1_All"
COMMON=(--settings "$MEMORY_SETTINGS" --gene-set HVG --models linear --model-mode refit --feature-arm peak_consensus --run-label peak_consensus)
# Reverse transfer, then the RNA-only baselines of both directions, with 8 CPUs and 900 GB per job
cd "$SCMP_REPO"
export CROSS_LINEAR_CPUS=8 CROSS_LINEAR_MEM=900G
bash combined/submit_cross_datasets.sh "${COMMON[@]}" --pairs "$BACKWARD"
bash combined/submit_cross_datasets.sh "${COMMON[@]}" --pairs "$FORWARD,$BACKWARD" --predictors rna
echo "$(date): reverse transfer and RNA-only baselines submitted"
