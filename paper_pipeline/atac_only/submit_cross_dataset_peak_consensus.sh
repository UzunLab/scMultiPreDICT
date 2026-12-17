#!/usr/bin/env bash
# ============================================================================
# Submit ATAC-only Peak-Consensus Cross-Dataset Transfer
# ============================================================================
# User-facing entrypoint for the full ATAC-only consensus-peak workflow.
#
# Full mode:
#   1. submits a Slurm prep job
#   2. prep job builds a pair-specific consensus peak BED
#   3. prep job runs the ATAC-only peak_consensus pipeline for both datasets
#   4. prep job submits the final cross-dataset transfer jobs
#
# Cross-only mode:
#   Skip prep/training and submit only the final ATAC-only cross-dataset jobs
#   against an already-prepared peak_consensus feature arm.
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script and the repository root
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Print the usage
show_help() {
  cat <<'EOF'
Submit the ATAC-only peak-consensus cross-dataset workflow to Slurm.

Usage:
  bash atac_only/submit_cross_dataset_peak_consensus.sh [options]

Required arguments:
  --settings PATH         ATAC-only submit settings file
  --pairs A:B             dataset pair, e.g. E7.5_rep1:E7.5_rep2

Required for full mode:
  --seurat-a PATH         split Seurat object for dataset A
  --seurat-b PATH         split Seurat object for dataset B
  --consensus-dir PATH    directory where consensus_peaks.bed.gz will be written

Optional arguments:
  --config-a PATH         override config.R for dataset A
  --config-b PATH         override config.R for dataset B
  --gene-set VALUE        HVG, Random_genes, both, or config (default: HVG)
  --models VALUE          linear, nn, or linear,nn (default: linear,nn)
  --model-mode MODE       pretrained or refit (default: pretrained)
  --external-splits VAL   test, all, or comma-separated train,validation,test
                          (default: test)
  --run-label VALUE       output label for the cross-dataset run
                          (default: peak_consensus)
  --cross-only            skip prep/training and submit only cross-dataset jobs
  --dry-run               print commands without submitting
  --slurm-account VALUE   override Slurm account for the prep batch job
  --slurm-partition VAL   override Slurm partition for the prep batch job
  --slurm-time VALUE      override prep batch walltime
  --slurm-cpus N          override prep batch CPUs
  --slurm-mem VALUE       override prep batch memory
  --help                  show this message

Notes:
  - Base dataset configs do not need to be rewritten for consensus peaks.
  - The prep job uses atac_only/run_pipeline_peak_consensus.R to create a
    temporary overlay config pointing at the pair-specific consensus BED.
  - In pretrained mode, the prep job trains source models on peak_consensus
    before submitting the final transfer jobs.
  - In refit mode, the prep job only needs to build peak_consensus features.
EOF
}

# Defaults of the options
SETTINGS=""
PAIR=""
CONFIG_A=""
CONFIG_B=""
SEURAT_A=""
SEURAT_B=""
CONSENSUS_DIR=""
GENE_SET="HVG"
MODELS="linear,nn"
MODEL_MODE="pretrained"
EXTERNAL_SPLITS="test"
RUN_LABEL="peak_consensus"
CROSS_ONLY=0
DRY_RUN=0
SLURM_ACCOUNT_ARG=""
SLURM_PARTITION_ARG=""
SLURM_TIME_ARG=""
SLURM_CPUS_ARG=""
SLURM_MEM_ARG=""

# Read each option and its value
while [[ $# -gt 0 ]]; do
  case "$1" in
    --settings)
      SETTINGS="${2:-}"
      shift 2
      ;;
    --pairs)
      PAIR="${2:-}"
      shift 2
      ;;
    --config-a)
      CONFIG_A="${2:-}"
      shift 2
      ;;
    --config-b)
      CONFIG_B="${2:-}"
      shift 2
      ;;
    --seurat-a)
      SEURAT_A="${2:-}"
      shift 2
      ;;
    --seurat-b)
      SEURAT_B="${2:-}"
      shift 2
      ;;
    --consensus-dir)
      CONSENSUS_DIR="${2:-}"
      shift 2
      ;;
    --gene-set)
      GENE_SET="${2:-}"
      shift 2
      ;;
    --models)
      MODELS="${2:-}"
      shift 2
      ;;
    --model-mode)
      MODEL_MODE="${2:-}"
      shift 2
      ;;
    --external-splits)
      EXTERNAL_SPLITS="${2:-}"
      shift 2
      ;;
    --run-label)
      RUN_LABEL="${2:-}"
      shift 2
      ;;
    --cross-only)
      CROSS_ONLY=1
      shift
      ;;
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    --slurm-account)
      SLURM_ACCOUNT_ARG="${2:-}"
      shift 2
      ;;
    --slurm-partition)
      SLURM_PARTITION_ARG="${2:-}"
      shift 2
      ;;
    --slurm-time)
      SLURM_TIME_ARG="${2:-}"
      shift 2
      ;;
    --slurm-cpus)
      SLURM_CPUS_ARG="${2:-}"
      shift 2
      ;;
    --slurm-mem)
      SLURM_MEM_ARG="${2:-}"
      shift 2
      ;;
    --help|-h)
      show_help
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      show_help
      exit 1
      ;;
  esac
done

# Stop if a required option is empty
require_arg() {
  local value="$1"
  local name="$2"
  if [[ -z "${value}" ]]; then
    echo "Missing required argument: ${name}" >&2
    exit 1
  fi
}

# Stop if a file is missing
require_file() {
  local path="$1"
  local label="$2"
  if [[ ! -f "${path}" ]]; then
    echo "${label} not found: ${path}" >&2
    exit 1
  fi
}

# Print a command with each argument shell-quoted
print_cmd() {
  printf '+'
  for arg in "$@"; do
    printf ' %q' "${arg}"
  done
  printf '\n'
}

# Config path of a sample under CONFIGS_DIR; stop if it is missing
config_for_dataset() {
  local dataset="$1"
  local cfg="${CONFIGS_DIR}/${dataset}/config.R"
  if [[ ! -f "${cfg}" ]]; then
    echo "Config not found for dataset '${dataset}': ${cfg}" >&2
    exit 1
  fi
  printf '%s' "${cfg}"
}

# Stop if the settings or pair are missing
require_arg "${SETTINGS}" "--settings"
require_arg "${PAIR}" "--pairs"
require_file "${SETTINGS}" "Settings file"

# Pair must be A:B
if [[ "${PAIR}" != *:* ]]; then
  echo "--pairs must look like A:B" >&2
  exit 1
fi

# Sample names of the pair
DATASET_A="${PAIR%%:*}"
DATASET_B="${PAIR##*:}"

# Load the settings
# shellcheck disable=SC1090
source "${SETTINGS}"

# Stop if CONFIGS_DIR is unset
if [[ -z "${CONFIGS_DIR:-}" ]]; then
  echo "CONFIGS_DIR is not set in settings file: ${SETTINGS}" >&2
  exit 1
fi

# Configs of both samples: the options, else the configs under CONFIGS_DIR
CONFIG_A="${CONFIG_A:-$(config_for_dataset "${DATASET_A}")}"
CONFIG_B="${CONFIG_B:-$(config_for_dataset "${DATASET_B}")}"

require_file "${CONFIG_A}" "Config A"
require_file "${CONFIG_B}" "Config B"

# Full mode also needs both Seurat objects and the consensus folder
if [[ "${CROSS_ONLY}" -eq 0 ]]; then
  require_arg "${SEURAT_A}" "--seurat-a"
  require_arg "${SEURAT_B}" "--seurat-b"
  require_arg "${CONSENSUS_DIR}" "--consensus-dir"
  require_file "${SEURAT_A}" "Seurat A"
  require_file "${SEURAT_B}" "Seurat B"
fi

# Log folder of the prep job, with the run label when set
LOG_BASE="${LOG_BASE_DIR:-logs}"
PREP_LOG_DIR="${LOG_BASE}/peak_consensus_pipeline_atac_only/${DATASET_A}_to_${DATASET_B}"
if [[ -n "${RUN_LABEL}" ]]; then
  PREP_LOG_DIR="${PREP_LOG_DIR}/${RUN_LABEL}"
fi

# Prep job account and partition from the options, the Slurm environment or the settings; time, CPUs and memory from the options, the CONSENSUS_PIPELINE_* or step settings, else defaults
ACCOUNT_VALUE="${SLURM_ACCOUNT_ARG:-${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-${ACCOUNT:-}}}}"
PARTITION_VALUE="${SLURM_PARTITION_ARG:-${SBATCH_PARTITION:-${PARTITION:-}}}"
TIME_VALUE="${SLURM_TIME_ARG:-${CONSENSUS_PIPELINE_TIME:-${STEP_4_TIME:-24:00:00}}}"
CPUS_VALUE="${SLURM_CPUS_ARG:-${CONSENSUS_PIPELINE_CPUS:-${STEP_3_CPUS:-8}}}"
MEM_VALUE="${SLURM_MEM_ARG:-${CONSENSUS_PIPELINE_MEM:-${STEP_4_MEM:-64G}}}"

# Print the plan
echo "ATAC-only peak-consensus cross-dataset workflow"
echo "  Pair:            ${DATASET_A} -> ${DATASET_B}"
echo "  Settings:        ${SETTINGS}"
echo "  Config A:        ${CONFIG_A}"
echo "  Config B:        ${CONFIG_B}"
echo "  Consensus dir:   ${CONSENSUS_DIR:-<not used in cross-only mode>}"
echo "  Gene set:        ${GENE_SET}"
echo "  Models:          ${MODELS}"
echo "  Model mode:      ${MODEL_MODE}"
echo "  External splits: ${EXTERNAL_SPLITS}"
echo "  Run label:       ${RUN_LABEL}"
echo "  Cross only:      ${CROSS_ONLY}"
echo "  Prep logs:       ${PREP_LOG_DIR}"
echo "  Dry run:         ${DRY_RUN}"

# Cross-only mode: submit only the cross-sample jobs on the peak_consensus arm, then stop
if [[ "${CROSS_ONLY}" -eq 1 ]]; then
  submit_cmd=(
    bash "${SCRIPT_DIR}/submit_cross_datasets.sh"
    --settings "${SETTINGS}"
    --pairs "${PAIR}"
    --feature-arm peak_consensus
    --gene-set "${GENE_SET}"
    --models "${MODELS}"
    --model-mode "${MODEL_MODE}"
    --external-splits "${EXTERNAL_SPLITS}"
    --run-label "${RUN_LABEL}"
  )
  # Pass --dry-run through
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    submit_cmd+=(--dry-run)
  fi

  # Print the command, then run it unless this is a dry run
  print_cmd "${submit_cmd[@]}"
  if [[ "${DRY_RUN}" -eq 0 ]]; then
    "${submit_cmd[@]}"
  fi
  exit 0
fi

# Create the consensus and log folders
mkdir -p "${CONSENSUS_DIR}" "${PREP_LOG_DIR}"

# sbatch options of the prep job
SBATCH_CMD=(
  sbatch
  --job-name "atac_peak_consensus_${DATASET_A}_to_${DATASET_B}"
  --output "${PREP_LOG_DIR}/prep_%j.log"
  --error "${PREP_LOG_DIR}/prep_%j.err"
  --time "${TIME_VALUE}"
  --cpus-per-task "${CPUS_VALUE}"
  --mem "${MEM_VALUE}"
)

# Account and partition when set
if [[ -n "${ACCOUNT_VALUE}" ]]; then
  SBATCH_CMD+=(--account "${ACCOUNT_VALUE}")
fi

if [[ -n "${PARTITION_VALUE}" ]]; then
  SBATCH_CMD+=(--partition "${PARTITION_VALUE}")
fi

# Prep runner and its options
SBATCH_CMD+=(
  "${SCRIPT_DIR}/slurm/run_peak_consensus_pipeline.sbatch"
  --settings "${SETTINGS}"
  --pairs "${PAIR}"
  --repo-root "${REPO_ROOT}"
  --config-a "${CONFIG_A}"
  --config-b "${CONFIG_B}"
  --seurat-a "${SEURAT_A}"
  --seurat-b "${SEURAT_B}"
  --consensus-dir "${CONSENSUS_DIR}"
  --gene-set "${GENE_SET}"
  --models "${MODELS}"
  --model-mode "${MODEL_MODE}"
  --external-splits "${EXTERNAL_SPLITS}"
  --run-label "${RUN_LABEL}"
)

# Print the command, then submit it unless this is a dry run
print_cmd "${SBATCH_CMD[@]}"
if [[ "${DRY_RUN}" -eq 0 ]]; then
  "${SBATCH_CMD[@]}"
fi
