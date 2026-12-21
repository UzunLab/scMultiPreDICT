#!/bin/bash
# ============================================================================
# Multi-Dataset Pipeline Submission - ATAC-only (Genome-wide Bins)
# ============================================================================
#
# Submits the genome-wide 500 bp ATAC bin workflow for MULTIPLE datasets.
#   - Within each dataset: steps run SERIALLY (SLURM dependency chains)
#   - Across datasets: pipelines run in PARALLEL (independent jobs)
#
# The dense workflow now has 5 steps:
#   1: Genome-wide fixed-bin counting
#   2: Metacell creation from saved genome bins
#   3: Feature extraction for target-gene TSS windows
#   4: Linear + Random Forest model training
#   5: Neural network training
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script, the default settings file and the bin step runner (environment variables override them)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$SCRIPT_DIR"
DEFAULT_SETTINGS_FILE="${PIPELINE_DIR}/submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"
BIN_SLURM_STEP_RUNNER="${BIN_SLURM_STEP_RUNNER:-${PIPELINE_DIR}/slurm/run_step_bins_dense.sbatch}"

# Steps of the genome-wide bin pipeline: job names and printed descriptions
NUM_STEPS=5
declare -A STEP_NAMES=(
    [1]="genome_bins"
    [2]="metacell"
    [3]="feature_extract"
    [4]="linear_models"
    [5]="neural_network"
)
declare -A STEP_DESCRIPTIONS=(
    [1]="Genome-wide binning (500 bp ATAC bins)"
    [2]="Metacell Creation (LSI + kNN smoothing)"
    [3]="Feature Extraction (+/- 250 kb target windows)"
    [4]="Linear + Random Forest Models"
    [5]="Neural Network Training"
)

# Resource of a bin step: DENSE_STEP_<n>_<field>, else the matching step of the standard pipeline
get_dense_step_value() {
    local step_num="$1"
    local field="$2"
    local dense_var="DENSE_STEP_${step_num}_${field}"
    local legacy_var=""

    case "$step_num" in
        1) legacy_var="STEP_1_${field}" ;;
        2) legacy_var="STEP_1_${field}" ;;
        3) legacy_var="STEP_2_${field}" ;;
        4) legacy_var="STEP_3_${field}" ;;
        5) legacy_var="STEP_4_${field}" ;;
    esac

    local value
    value=$(eval "printf '%s' \"\${$dense_var:-}\"")
    if [ -z "$value" ] && [ -n "$legacy_var" ]; then
        value=$(eval "printf '%s' \"\${$legacy_var:-}\"")
    fi
    printf '%s' "$value"
}

# CPUs, memory and time of a step
get_step_cpus()  { get_dense_step_value "$1" "CPUS"; }
get_step_mem()   { get_dense_step_value "$1" "MEM"; }
get_step_time()  { get_dense_step_value "$1" "TIME"; }

# Defaults of the options
DRY_RUN=false
SPECIFIC_DATASETS=""
START_STEP=1
STOP_STEP=$NUM_STEPS

# Read each option and its value
while [[ $# -gt 0 ]]; do
    case $1 in
        --dry-run)
            DRY_RUN=true; shift ;;
        --datasets)
            SPECIFIC_DATASETS="$2"; shift 2 ;;
        --start-step)
            START_STEP="$2"; shift 2 ;;
        --stop-step)
            STOP_STEP="$2"; shift 2 ;;
        --settings)
            SETTINGS_FILE="$2"; shift 2 ;;
        --help|-h)
            cat << 'EOF'
Multi-Dataset Pipeline Submission - ATAC-only (Genome-wide Bins)

Usage: bash submit_datasets_bins_dense.sh [OPTIONS]

Options:
  --dry-run             Preview jobs without submitting to SLURM
  --datasets d1,d2      Submit only named datasets (comma-separated)
  --start-step N        Start pipeline from step N (default: 1)
  --stop-step N         Stop pipeline after step N (default: 5)
  --settings PATH       Use a submit_settings.sh outside the repo
  --help, -h            Show this help message

Steps:
  1  Genome-wide Binning    Fixed 500 bp ATAC bins counted from fragments once
  2  Metacell Creation      LSI + kNN smoothing from the saved genome-bin bundle
  3  Feature Extraction     Subset bins within the target-gene +/- TSS windows
  4  Linear Models          Ridge, Lasso, Elastic Net, Random Forest
  5  Neural Network         Feed-forward NN with grid search

Examples:
  bash submit_datasets_bins_dense.sh
  bash submit_datasets_bins_dense.sh --dry-run
  bash submit_datasets_bins_dense.sh --datasets E7.5_rep1,T_Cells
  bash submit_datasets_bins_dense.sh --datasets E7.5_rep1 --start-step 4 --stop-step 5
EOF
            exit 0 ;;
        *)
            echo "Unknown option: $1 (use --help for usage)"; exit 1 ;;
    esac
done

# Stop with setup hints if the settings file is missing, else load it
if [ ! -f "$SETTINGS_FILE" ]; then
    echo "ERROR: Settings file not found: $SETTINGS_FILE"
    echo ""
    echo "Default location: $DEFAULT_SETTINGS_FILE"
    echo "You can either:"
    echo "  1. Copy submit_settings.template.sh to ${DEFAULT_SETTINGS_FILE}"
    echo "  2. Pass --settings /path/to/submit_settings.sh"
    echo "  3. Export SCMULTIPREDICT_SETTINGS=/path/to/submit_settings.sh"
    exit 1
fi
source "$SETTINGS_FILE"

# Stop if the step runner is missing
if [ ! -f "$BIN_SLURM_STEP_RUNNER" ]; then
    echo "ERROR: SLURM step runner not found: $BIN_SLURM_STEP_RUNNER"
    exit 1
fi

# Stop if CONFIGS_DIR is unset or does not exist
if [ -z "${CONFIGS_DIR:-}" ]; then
    echo "ERROR: CONFIGS_DIR is not set in settings file: $SETTINGS_FILE"
    echo ""
    echo "Add to the settings file:"
    echo "  CONFIGS_DIR=/path/to/your/configs/atac_only"
    echo ""
    echo "Expected layout:"
    echo "  CONFIGS_DIR/SAMPLE_NAME/config.R"
    exit 1
fi

if [ ! -d "$CONFIGS_DIR" ]; then
    echo "ERROR: Configs directory not found: $CONFIGS_DIR"
    exit 1
fi

# Configs of the named samples, or every config under CONFIGS_DIR
CONFIG_FILES=()
if [ -n "$SPECIFIC_DATASETS" ]; then
    IFS=',' read -ra DATASET_LIST <<< "$SPECIFIC_DATASETS"
    for ds in "${DATASET_LIST[@]}"; do
        cfg="${CONFIGS_DIR}/${ds}/config.R"
        if [ ! -f "$cfg" ]; then
            echo "ERROR: Config not found for dataset '${ds}': ${cfg}"
            exit 1
        fi
        CONFIG_FILES+=("$cfg")
    done
else
    shopt -s nullglob
    CONFIG_FILES=(${CONFIGS_DIR}/*/config.R)
    shopt -u nullglob
    if [ ${#CONFIG_FILES[@]} -eq 0 ]; then
        echo "ERROR: No config.R files found under $CONFIGS_DIR/*/config.R"
        exit 1
    fi
fi

# Steps from --start-step to --stop-step, within 1 to NUM_STEPS
ACTIVE_STEPS=()
for ((s=START_STEP; s<=STOP_STEP; s++)); do
    if [ "$s" -ge 1 ] && [ "$s" -le "$NUM_STEPS" ]; then
        ACTIVE_STEPS+=("$s")
    fi
done

if [ ${#ACTIVE_STEPS[@]} -eq 0 ]; then
    echo "ERROR: No valid steps in range $START_STEP-$STOP_STEP"
    exit 1
fi

# Stop if a step has no CPUs, memory or time set
for s in "${ACTIVE_STEPS[@]}"; do
    cpus="$(get_step_cpus "$s")"
    mem="$(get_step_mem "$s")"
    time_limit="$(get_step_time "$s")"
    if [ -z "$cpus" ] || [ -z "$mem" ] || [ -z "$time_limit" ]; then
        echo "ERROR: Missing resource settings for dense step $s"
        echo "Add DENSE_STEP_${s}_CPUS / MEM / TIME to $SETTINGS_FILE"
        exit 1
    fi
done

# Print the plan
echo ""
echo "╔══════════════════════════════════════════════════════════════╗"
echo "║       scMultiPreDICT - Multi-Dataset Submission             ║"
echo "║              ATAC-only Genome-wide Bin Pipeline             ║"
echo "╚══════════════════════════════════════════════════════════════╝"
echo ""
echo "  Pipeline dir:  $PIPELINE_DIR"
echo "  Settings:      $SETTINGS_FILE"
echo "  Step runner:   $BIN_SLURM_STEP_RUNNER"
echo "  Partition:     $PARTITION"
echo "  Conda env:     $CONDA_ENV_R"
echo "  Log dir:       $LOG_BASE_DIR"
if $DRY_RUN; then
echo "  Mode:          DRY RUN (no jobs submitted)"
else
echo "  Mode:          LIVE SUBMISSION"
fi
echo ""
# List the samples and the steps with their resources
echo "  Datasets (${#CONFIG_FILES[@]}):"
for cfg in "${CONFIG_FILES[@]}"; do
    echo "    - $(basename "$(dirname "$cfg")")"
done
echo ""
echo "  Steps (${#ACTIVE_STEPS[@]}):"
for s in "${ACTIVE_STEPS[@]}"; do
    printf "    %d. %-40s [%s CPUs, %s RAM, %s]\n" \
        "$s" "${STEP_DESCRIPTIONS[$s]}" "$(get_step_cpus "$s")" "$(get_step_mem "$s")" "$(get_step_time "$s")"
done
echo ""

if $DRY_RUN; then
    echo "─── DRY RUN: Showing commands that would be submitted ───"
    echo ""
fi

# Count of submitted jobs and the job chain of each sample
TOTAL_JOBS=0
declare -A ALL_JOB_CHAINS

for cfg in "${CONFIG_FILES[@]}"; do
    # Sample name and absolute config path
    dataset_name=$(basename "$(dirname "$cfg")")
    config_path=$(realpath "$cfg")

    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    echo "  Dataset: $dataset_name"
    echo "  Config:  $config_path"
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"

    # Log folder of the sample
    dataset_log_dir="${LOG_BASE_DIR}/${dataset_name}"
    mkdir -p "$dataset_log_dir"

    # Job ID of the previous step and the printed chain
    prev_job_id=""
    job_chain=""

    for step_num in "${ACTIVE_STEPS[@]}"; do
        # Job name and resources of this step
        step_name="${STEP_NAMES[$step_num]}"
        job_name="${step_name}_${dataset_name}"
        cpus=$(get_step_cpus "$step_num")
        mem=$(get_step_mem "$step_num")
        time_limit=$(get_step_time "$step_num")

        # sbatch options of this step
        sbatch_args=(
            --job-name="$job_name"
            -p "$PARTITION"
            -N 1
            --ntasks-per-node=1
            -c "$cpus"
            --mem="$mem"
            --time="$time_limit"
            --output="${dataset_log_dir}/${step_name}_%j.log"
            --error="${dataset_log_dir}/${step_name}_%j.err"
            --export="ALL,CONFIG_PATH=${config_path},STEP_NUM=${step_num},PIPELINE_DIR=${PIPELINE_DIR},CONDA_ENV_NAME=${CONDA_ENV_R}"
        )

        # Wait for the previous step of this sample
        if [ -n "$prev_job_id" ]; then
            sbatch_args+=(--dependency="afterok:${prev_job_id}")
        fi

        sbatch_args+=("${BIN_SLURM_STEP_RUNNER}")

        # Print the command on a dry run, else submit and keep the job ID
        if $DRY_RUN; then
            echo "    [DRY RUN] sbatch ${sbatch_args[*]}"
            prev_job_id="DRY_${step_num}"
        else
            job_output=$(sbatch "${sbatch_args[@]}" 2>&1)
            # Stop this sample's chain if the submission failed
            if [ $? -ne 0 ]; then
                echo "    ERROR submitting step $step_num: $job_output"
                echo "    Aborting chain for dataset: $dataset_name"
                break
            fi
            prev_job_id=$(echo "$job_output" | grep -oP '\d+$')
            echo "    Step $step_num (${step_name}): Job ${prev_job_id}  [${cpus} CPUs, ${mem}, ${time_limit}]"
            TOTAL_JOBS=$((TOTAL_JOBS + 1))
        fi

        # Add the job to the chain
        job_chain="${job_chain:+$job_chain → }${prev_job_id}"
    done

    # Print and store this sample's chain
    echo "    Chain: $job_chain"
    echo ""
    ALL_JOB_CHAINS[$dataset_name]="$job_chain"
done

echo "╔══════════════════════════════════════════════════════════════╗"
echo "║                   SUBMISSION SUMMARY                        ║"
echo "╚══════════════════════════════════════════════════════════════╝"
echo ""

if $DRY_RUN; then
    echo "  DRY RUN complete. No jobs were submitted."
    echo "  Remove --dry-run to submit for real."
else
    echo "  Total jobs submitted: $TOTAL_JOBS"
    echo "  Datasets: ${#CONFIG_FILES[@]} (running in PARALLEL)"
    echo "  Steps per dataset: ${#ACTIVE_STEPS[@]} (running SERIALLY)"
    echo ""
    echo "  Job chains:"
    # Chain of each sample
    for dataset_name in "${!ALL_JOB_CHAINS[@]}"; do
        echo "    $dataset_name: ${ALL_JOB_CHAINS[$dataset_name]}"
    done
fi

echo ""
echo "  Monitor:  squeue -u $USER"
echo "  Cancel:   scancel <job_id>   (cancels downstream dependent jobs too)"
echo "  Logs:     $LOG_BASE_DIR/<dataset>/"
echo ""
