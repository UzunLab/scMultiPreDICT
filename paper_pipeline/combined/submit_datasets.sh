#!/bin/bash
# ============================================================================
# Multi-Dataset Pipeline Submission - Combined (RNA+ATAC)
# ============================================================================
#
# Submits the scMultiPreDICT combined pipeline for MULTIPLE datasets.
#   - Within each dataset: steps run SERIALLY (SLURM dependency chains)
#   - Across datasets: pipelines run in PARALLEL (independent jobs)
#
# Setup:
#   1. Copy submit_settings.template.sh → submit_settings.sh, edit for cluster
#      (including CONFIGS_DIR — the external directory for per-dataset configs)
#      OR keep the settings file elsewhere and pass --settings /path/to/file.sh
#   2. Create per-dataset configs outside the repo:
#        mkdir -p CONFIGS_DIR/MY_DATASET
#        cp R/config_template.R CONFIGS_DIR/MY_DATASET/config.R
#   3. Run: ./submit_datasets.sh
#
# Usage:
#   ./submit_datasets.sh                      # Submit ALL datasets
#   ./submit_datasets.sh --dry-run            # Preview without submitting
#   ./submit_datasets.sh --datasets d1,d2     # Submit specific datasets
#   ./submit_datasets.sh --start-step 3       # Start from metacell creation
#   ./submit_datasets.sh --stop-step 4        # Stop after feature extraction
#   ./submit_datasets.sh --new-models resnet  # Also submit PyTorch export + ResNet
#   ./submit_datasets.sh --new-models resnet --use-existing-export
#   ./submit_datasets.sh --settings /path/to/combined_submit_settings.sh
#   ./submit_datasets.sh --help               # Show full usage
#
# Pipeline Steps (serial within each dataset):
#   1: Quality Control & Preprocessing
#   2: Data Splitting + automatic target gene selection when needed
#   3: Metacell Creation (method depends on config)
#   4: Feature Extraction
#   5: Linear + Random Forest Model Training
#   6: Neural Network Training
#
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script and the default settings file (SCMULTIPREDICT_SETTINGS overrides it)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$SCRIPT_DIR"
DEFAULT_SETTINGS_FILE="${PIPELINE_DIR}/submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"

# ─── Pipeline step definitions ───────────────────────────────────────────────
NUM_STEPS=6
declare -A STEP_NAMES=(
    [1]="qc_preprocess"
    [2]="data_split"
    [3]="metacell"
    [4]="feature_extract"
    [5]="linear_models"
    [6]="neural_network"
)
declare -A STEP_DESCRIPTIONS=(
    [1]="Quality Control & Preprocessing"
    [2]="Data Splitting + target gene resolution"
    [3]="Metacell Creation (method from config)"
    [4]="Feature Extraction"
    [5]="Linear + Random Forest Models"
    [6]="Neural Network Training"
)

# Map step resources from settings
get_step_cpus()  { eval echo "\${STEP_${1}_CPUS}"; }
get_step_mem()   { eval echo "\${STEP_${1}_MEM}"; }
get_step_time()  { eval echo "\${STEP_${1}_TIME}"; }

# ─── Parse arguments ─────────────────────────────────────────────────────────
# Defaults of the options; the new-model options can also come from environment variables
DRY_RUN=false
SPECIFIC_DATASETS=""
START_STEP=1
STOP_STEP=$NUM_STEPS
NEW_MODELS="${SCMULTIPREDICT_NEW_MODELS:-none}"
NEW_MODEL_GENE_SET="${SCMULTIPREDICT_NEW_MODEL_GENE_SET:-}"
USE_EXISTING_EXPORT="${SCMULTIPREDICT_USE_EXISTING_EXPORT:-false}"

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
        --new-models)
            NEW_MODELS="$2"; shift 2 ;;
        --new-model-gene-set)
            NEW_MODEL_GENE_SET="$2"; shift 2 ;;
        --use-existing-export)
            USE_EXISTING_EXPORT=true; shift ;;
        --help|-h)
            cat << 'EOF'
Multi-Dataset Pipeline Submission - Combined (RNA+ATAC)

Usage: ./submit_datasets.sh [OPTIONS]

Options:
  --dry-run             Preview jobs without submitting to SLURM
  --datasets d1,d2      Submit only named datasets (comma-separated)
  --start-step N        Start pipeline from step N (default: 1)
  --stop-step N         Stop pipeline after step N (default: 6)
  --new-models LIST     Opt-in extra models after features: none, all,
                        xgboost, export, mlp, resnet
  --new-model-gene-set SET
                        Override target set: both or a label such as Cancer_targets
  --use-existing-export
                        Reuse an existing PyTorch export for MLP/ResNet
  --settings PATH       Use a submit_settings.sh outside the repo
  --help, -h            Show this help message

Config layout (set CONFIGS_DIR in your chosen settings file):
  CONFIGS_DIR/
    SAMPLE_NAME/
      config.R          ← one config per dataset, outside the repo

Steps:
  1  Quality Control        Cell filtering based on RNA/ATAC metrics
  2  Data Splitting         Stratified split + auto target gene selection when required
  3  Metacell Creation      kNN smoothing (PCA+LSI)
  4  Feature Extraction     Gene-specific feature matrix construction
  5  Linear Models          Ridge, Lasso, Elastic Net, Random Forest
  6  Neural Network         Feed-forward NN with grid search


Examples:
  # Submit all datasets, full pipeline
  ./submit_datasets.sh

  # Dry run to preview
  ./submit_datasets.sh --dry-run

  # Use an external settings file
  ./submit_datasets.sh --settings /path/to/combined_submit_settings.sh

  # Submit only E7.5_rep1 starting from metacell creation
  ./submit_datasets.sh --datasets E7.5_rep1 --start-step 3

  # Run QC + splitting only for all datasets
  ./submit_datasets.sh --stop-step 2

  # Only model training (requires steps 1-4 already completed)
  ./submit_datasets.sh --start-step 5 --stop-step 6

  # Run through feature extraction, then submit ResNet
  ./submit_datasets.sh --datasets E7.5_rep1 --stop-step 4 --new-models resnet

  # Submit XGBoost + ResNet for existing feature outputs
  ./submit_datasets.sh --datasets E7.5_rep1 --start-step 5 --stop-step 5 --new-models xgboost,resnet

  # Submit ResNet using an export that was already created earlier
  ./submit_datasets.sh --datasets E7.5_rep1 --start-step 5 --stop-step 5 --new-models resnet --use-existing-export
EOF
            exit 0 ;;
        *)
            echo "Unknown option: $1 (use --help for usage)"; exit 1 ;;
    esac
done

# ─── Load cluster settings ──────────────────────────────────────────────────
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

# ─── Discover dataset configs ────────────────────────────────────────────────
# Stop if CONFIGS_DIR is unset
if [ -z "${CONFIGS_DIR:-}" ]; then
    echo "ERROR: CONFIGS_DIR is not set in settings file: $SETTINGS_FILE"
    echo ""
    echo "Add to the settings file:"
    echo "  CONFIGS_DIR=/path/to/your/configs/combined"
    echo ""
    echo "Expected layout:"
    echo "  CONFIGS_DIR/SAMPLE_NAME/config.R"
    exit 1
fi

# Stop if CONFIGS_DIR does not exist
if [ ! -d "$CONFIGS_DIR" ]; then
    echo "ERROR: Configs directory not found: $CONFIGS_DIR"
    echo ""
    echo "Create it and add a config for each dataset:"
    echo "  mkdir -p ${CONFIGS_DIR}/MY_DATASET"
    echo "  cp R/config_template.R ${CONFIGS_DIR}/MY_DATASET/config.R"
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
        echo ""
        echo "Create dataset configs:"
        echo "  mkdir -p ${CONFIGS_DIR}/MY_DATASET"
        echo "  cp R/config_template.R ${CONFIGS_DIR}/MY_DATASET/config.R"
        exit 1
    fi
fi

# ─── Build active step list ──────────────────────────────────────────────────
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

# Clean up the new-model options; their jobs wait for the feature step (FEATURE_STEP)
NEW_MODELS="$(echo "$NEW_MODELS" | tr '[:upper:]' '[:lower:]' | xargs)"
NEW_MODEL_GENE_SET="$(echo "$NEW_MODEL_GENE_SET" | xargs)"
USE_EXISTING_EXPORT="$(echo "$USE_EXISTING_EXPORT" | tr '[:upper:]' '[:lower:]' | xargs)"
FEATURE_STEP=4
NEW_MODELS_SCRIPT="$(cd "${PIPELINE_DIR}/.." && pwd)/submit_new_models.sh"
# Stop if new models were asked for and submit_new_models.sh is not executable
if [ "$NEW_MODELS" != "none" ] && [ ! -x "$NEW_MODELS_SCRIPT" ]; then
    echo "ERROR: new-model submission script is not executable: $NEW_MODELS_SCRIPT"
    echo "Run: chmod +x $NEW_MODELS_SCRIPT"
    exit 1
fi

# ─── Print submission plan ───────────────────────────────────────────────────
echo ""
echo "╔══════════════════════════════════════════════════════════════╗"
echo "║       scMultiPreDICT - Multi-Dataset Submission             ║"
echo "║              Combined (RNA+ATAC) Pipeline                   ║"
echo "╚══════════════════════════════════════════════════════════════╝"
echo ""
echo "  Pipeline dir:  $PIPELINE_DIR"
echo "  Settings:      $SETTINGS_FILE"
echo "  Partition:     $PARTITION"
echo "  Conda env (R): $CONDA_ENV_R"
echo "  Log dir:       $LOG_BASE_DIR"
echo "  New models:    $NEW_MODELS"
if [ "$NEW_MODELS" != "none" ]; then
echo "  Existing export: $USE_EXISTING_EXPORT"
fi
if [ -n "$NEW_MODEL_GENE_SET" ]; then
echo "  New gene set:  $NEW_MODEL_GENE_SET"
fi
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
        "$s" "${STEP_DESCRIPTIONS[$s]}" "$(get_step_cpus $s)" "$(get_step_mem $s)" "$(get_step_time $s)"
done
echo ""

if $DRY_RUN; then
    echo "─── DRY RUN: Showing commands that would be submitted ───"
    echo ""
fi

# ─── Submit job chains ───────────────────────────────────────────────────────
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

    # Create log directory
    dataset_log_dir="${LOG_BASE_DIR}/${dataset_name}"
    mkdir -p "$dataset_log_dir"

    # Job ID of the previous step, of the feature step, and the printed chain
    prev_job_id=""
    feature_job_id=""
    job_chain=""

    for step_num in "${ACTIVE_STEPS[@]}"; do
        # Job name and resources of this step
        step_name="${STEP_NAMES[$step_num]}"
        job_name="${step_name}_${dataset_name}"
        cpus=$(get_step_cpus $step_num)
        mem=$(get_step_mem $step_num)
        time_limit=$(get_step_time $step_num)

        # Build sbatch command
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

        # Add dependency on previous step (serial within dataset)
        if [ -n "$prev_job_id" ]; then
            sbatch_args+=(--dependency="afterok:${prev_job_id}")
        fi

        sbatch_args+=("${PIPELINE_DIR}/slurm/run_step.sbatch")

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

        # Add the job to the chain and keep the feature step's job ID
        job_chain="${job_chain:+$job_chain → }${prev_job_id}"
        if [ "$step_num" -eq "$FEATURE_STEP" ]; then
            feature_job_id="$prev_job_id"
        fi
    done

    # Submit the extra models for this sample, after its feature step when that step was submitted
    if [ "$NEW_MODELS" != "none" ]; then
        new_model_args=(
            --arm combined
            --datasets "$dataset_name"
            --models "$NEW_MODELS"
            --settings "$SETTINGS_FILE"
        )
        if [ -n "$feature_job_id" ]; then
            new_model_args+=(--after "$feature_job_id")
        fi
        if [ -n "$NEW_MODEL_GENE_SET" ]; then
            new_model_args+=(--gene-set "$NEW_MODEL_GENE_SET")
        fi
        if $USE_EXISTING_EXPORT; then
            new_model_args+=(--use-existing-export)
        fi
        if $DRY_RUN; then
            new_model_args+=(--dry-run)
        fi

        echo "    New models: $NEW_MODELS"
        "$NEW_MODELS_SCRIPT" "${new_model_args[@]}"
        job_chain="${job_chain:+$job_chain → }new_models($NEW_MODELS)"
    fi

    # Print and store this sample's chain
    echo "    Chain: $job_chain"
    echo ""
    ALL_JOB_CHAINS[$dataset_name]="$job_chain"
done

# ─── Print summary ───────────────────────────────────────────────────────────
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
