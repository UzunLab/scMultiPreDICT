#!/usr/bin/env bash
#SBATCH --job-name=peak_consensus_pipeline
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Print the usage
show_help() {
  cat <<'EOF'
Run the peak-consensus prep/training pipeline inside a Slurm allocation.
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
EXTERNAL_SPLITS="test"
RUN_LABEL="peak_consensus"
MODEL_MODE="pretrained"
REPO_ROOT=""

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
    --external-splits)
      EXTERNAL_SPLITS="${2:-}"
      shift 2
      ;;
    --run-label)
      RUN_LABEL="${2:-}"
      shift 2
      ;;
    --model-mode)
      MODEL_MODE="${2:-}"
      shift 2
      ;;
    --repo-root)
      REPO_ROOT="${2:-}"
      shift 2
      ;;
    --help|-h)
      show_help
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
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

# Stop unless a config sets the peak_consensus arm and this pair's consensus BED
check_config_for_consensus() {
  local cfg="$1"
  local label="$2"
  local consensus_bed="$3"

  if ! grep -Eq 'ATAC_FEATURE_APPROACH_LABEL[[:space:]]*<-[[:space:]]*"peak_consensus"' "${cfg}"; then
    echo "${label} is missing: ATAC_FEATURE_APPROACH_LABEL <- \"peak_consensus\"" >&2
    exit 1
  fi

  if ! grep -Fq "CONSENSUS_PEAKS_BED <- \"${consensus_bed}\"" "${cfg}"; then
    echo "${label} must contain exactly:" >&2
    echo "  CONSENSUS_PEAKS_BED <- \"${consensus_bed}\"" >&2
    exit 1
  fi
}

# Load conda's shell setup and activate the first environment set, then use its R library
activate_env_if_possible() {
  if [[ -n "${CONDA_SH_PATH:-}" && -f "${CONDA_SH_PATH}" ]]; then
    # shellcheck disable=SC1090
    source "${CONDA_SH_PATH}"
  elif [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
    # shellcheck disable=SC1090
    source "${HOME}/miniconda3/etc/profile.d/conda.sh"
  elif [[ -f "${HOME}/anaconda3/etc/profile.d/conda.sh" ]]; then
    # shellcheck disable=SC1090
    source "${HOME}/anaconda3/etc/profile.d/conda.sh"
  elif command -v conda >/dev/null 2>&1; then
    eval "$(conda shell.bash hook)"
  fi

  if command -v conda >/dev/null 2>&1; then
    if [[ -n "${CONDA_ENV_NAME:-}" ]]; then
      conda activate "${CONDA_ENV_NAME}"
    elif [[ -n "${CONDA_ENV_R:-}" ]]; then
      conda activate "${CONDA_ENV_R}"
    elif [[ -n "${CONDA_ENV:-}" ]]; then
      conda activate "${CONDA_ENV}"
    elif [[ -n "${MAMBA_ENV_NAME:-}" ]]; then
      conda activate "${MAMBA_ENV_NAME}"
    fi
  fi

  if [[ -n "${CONDA_PREFIX:-}" ]]; then
    export R_LIBS="${CONDA_PREFIX}/lib/R/library"
    export R_LIBS_USER="${CONDA_PREFIX}/lib/R/library"
    export R_LIBS_SITE=""
  fi
}

# Print a command, then run it
run_cmd() {
  printf '+'
  for arg in "$@"; do
    printf ' %q' "${arg}"
  done
  printf '\n'
  "$@"
}

# Steps of run_pipeline_peak_consensus.R: features only for refit, plus model training for pretrained
steps_for_mode_and_models() {
  local model_mode="$1"
  local models="$2"

  if [[ "${model_mode}" == "refit" ]]; then
    printf '1'
    return
  fi

  # Which models were asked for
  local want_linear=0
  local want_nn=0

  IFS=',' read -ra model_items <<< "${models}"
  for model in "${model_items[@]}"; do
    model="$(printf '%s' "${model}" | tr '[:upper:]' '[:lower:]' | xargs)"
    case "${model}" in
      linear|linear_tree|linear-tree|tree)
        want_linear=1
        ;;
      nn|neural|neural_network|neural-network|deepnn)
        want_nn=1
        ;;
    esac
  done

  # Step list for those models
  if [[ "${want_linear}" -eq 1 && "${want_nn}" -eq 1 ]]; then
    printf '1,2,3'
  elif [[ "${want_linear}" -eq 1 ]]; then
    printf '1,2'
  elif [[ "${want_nn}" -eq 1 ]]; then
    printf '1,3'
  else
    printf '1'
  fi
}

# Stop if a required option or file is missing
require_arg "${SETTINGS}" "--settings"
require_arg "${PAIR}" "--pairs"
require_arg "${CONFIG_A}" "--config-a"
require_arg "${CONFIG_B}" "--config-b"
require_arg "${SEURAT_A}" "--seurat-a"
require_arg "${SEURAT_B}" "--seurat-b"
require_arg "${CONSENSUS_DIR}" "--consensus-dir"
require_arg "${REPO_ROOT}" "--repo-root"

require_file "${SETTINGS}" "Settings file"
require_file "${CONFIG_A}" "Config A"
require_file "${CONFIG_B}" "Config B"
require_file "${SEURAT_A}" "Seurat A"
require_file "${SEURAT_B}" "Seurat B"

# Pair must be A:B
if [[ "${PAIR}" != *:* ]]; then
  echo "--pairs must look like A:B" >&2
  exit 1
fi

# Sample names and the consensus BED path
DATASET_A="${PAIR%%:*}"
DATASET_B="${PAIR##*:}"
CONSENSUS_BED="${CONSENSUS_DIR}/consensus_peaks.bed.gz"

# Steps to run
CONSENSUS_STEPS="$(steps_for_mode_and_models "${MODEL_MODE}" "${MODELS}")"

# Run from the repository root
cd "${REPO_ROOT}"
COMBINED_DIR="${REPO_ROOT}/combined"

# Load the settings and activate the environment
# shellcheck disable=SC1090
source "${SETTINGS}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-${CONSENSUS_PIPELINE_CONDA_ENV:-${CONDA_ENV_R:-}}}"
activate_env_if_possible

# Create the consensus folder
mkdir -p "${CONSENSUS_DIR}"

# Print the run details
echo "Running peak-consensus prep on Slurm job ${SLURM_JOB_ID:-unknown}"
echo "  Pair:            ${DATASET_A} -> ${DATASET_B}"
echo "  Consensus dir:   ${CONSENSUS_DIR}"
echo "  Consensus BED:   ${CONSENSUS_BED}"
echo "  Models:          ${MODELS}"
echo "  Model mode:      ${MODEL_MODE}"
echo "  Gene set:        ${GENE_SET}"
echo "  External splits: ${EXTERNAL_SPLITS}"
echo "  Consensus steps: ${CONSENSUS_STEPS}"
echo "  Run label:       ${RUN_LABEL}"

# Build the consensus peaks of the pair
run_cmd Rscript "${REPO_ROOT}/combined/R/utils/extract_consensus_peaks.R"   --seurat-rep1 "${SEURAT_A}"   --seurat-rep2 "${SEURAT_B}"   --output-dir "${CONSENSUS_DIR}"   --label-rep1 "${DATASET_A}"   --label-rep2 "${DATASET_B}"

# Consensus features (and models) for sample A, then sample B
run_cmd Rscript "${COMBINED_DIR}/run_pipeline_peak_consensus.R"   --config "${CONFIG_A}"   --consensus-bed "${CONSENSUS_BED}"   --steps "${CONSENSUS_STEPS}"

run_cmd Rscript "${COMBINED_DIR}/run_pipeline_peak_consensus.R"   --config "${CONFIG_B}"   --consensus-bed "${CONSENSUS_BED}"   --steps "${CONSENSUS_STEPS}"

# Submit the cross-sample jobs on the peak_consensus arm
run_cmd bash "${REPO_ROOT}/combined/submit_cross_datasets.sh" \
  --settings "${SETTINGS}" \
  --pairs "${PAIR}" \
  --feature-arm peak_consensus \
  --gene-set "${GENE_SET}" \
  --models "${MODELS}" \
  --model-mode "${MODEL_MODE}" \
  --external-splits "${EXTERNAL_SPLITS}" \
  --run-label "${RUN_LABEL}"
