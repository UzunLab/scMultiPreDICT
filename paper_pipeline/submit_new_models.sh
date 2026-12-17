#!/bin/bash
# Submit XGBoost and/or the PyTorch export, MLP and ResNet jobs.
# The existing feature-extraction output must already be present.

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Repository root (this script's folder) and the defaults of the options
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARM=""
SETTINGS_FILE=""
SPECIFIC_DATASETS=""
DRY_RUN=false
AFTER_JOB=""
MODELS="all"
GENE_SET_OVERRIDE=""
USE_EXISTING_EXPORT=false
GENE_CHUNKS=1

# Preserve optional command-line environment overrides before sourcing the
# arm settings file, because the settings file may assign these variables.
ENV_OVERRIDE_CONDA_ENV_PYTHON="${CONDA_ENV_PYTHON:-}"
ENV_OVERRIDE_MLP_PARAM_LABEL="${MLP_PARAM_LABEL:-}"
ENV_OVERRIDE_MLP_ARGS="${MLP_ARGS:-}"
ENV_OVERRIDE_RESNET_PARAM_LABEL="${RESNET_PARAM_LABEL:-}"
ENV_OVERRIDE_RESNET_ARGS="${RESNET_ARGS:-}"
ENV_OVERRIDE_PYTORCH_REQUIRE_GPU="${PYTORCH_REQUIRE_GPU:-}"

# Print the usage
usage() {
    cat <<'EOF'
Usage: ./submit_new_models.sh --arm ARM [OPTIONS]

Required:
  --arm combined|rna_only|atac_only

Options:
  --datasets d1,d2    Submit only named datasets
  --models LIST       Comma-separated: all, xgboost, export, mlp, resnet
                      Default: all. PyTorch models auto-submit export.
  --settings PATH     Override ARM/submit_settings.sh
  --after JOB_ID      Make XGBoost and export wait for an existing feature job
  --gene-set SET      Override config MODEL_GENE_SET. Accepts both or a
                      path-safe target-set label such as Cancer_targets.
  --use-existing-export
                      Do not submit PyTorch export for MLP/ResNet;
                      assume export outputs already exist.
  --gene-chunks N    Split PyTorch-model genes into N jobs per dataset
                      and submit a final aggregate job. Default: 1.
  --dry-run           Print the submission plan without calling sbatch
  --help              Show this help

Default job graph:
  feature output -> XGBoost
  feature output -> export -> MLP
  feature output -> export -> ResNet

Examples:
  ./submit_new_models.sh --arm combined --models xgboost --datasets E7.5_rep1 --dry-run
  ./submit_new_models.sh --arm rna_only --models xgboost --datasets E7.5_rep1,E8.0_rep1
  ./submit_new_models.sh --arm atac_only --models xgboost --gene-set HVG --datasets E7.5_rep1
EOF
}

# Read each option and its value
while [ "$#" -gt 0 ]; do
    case "$1" in
        --arm) ARM="${2:-}"; shift 2 ;;
        --datasets) SPECIFIC_DATASETS="${2:-}"; shift 2 ;;
        --models) MODELS="${2:-}"; shift 2 ;;
        --settings) SETTINGS_FILE="${2:-}"; shift 2 ;;
        --after) AFTER_JOB="${2:-}"; shift 2 ;;
        --gene-set) GENE_SET_OVERRIDE="${2:-}"; shift 2 ;;
        --use-existing-export) USE_EXISTING_EXPORT=true; shift ;;
        --gene-chunks) GENE_CHUNKS="${2:-}"; shift 2 ;;
        --dry-run) DRY_RUN=true; shift ;;
        --help|-h) usage; exit 0 ;;
        *) echo "ERROR: Unknown option: $1"; usage; exit 1 ;;
    esac
done

# Stop unless the arm is combined, rna_only or atac_only
case "$ARM" in
    combined|rna_only|atac_only) ;;
    *) echo "ERROR: --arm must be combined, rna_only, or atac_only."; exit 1 ;;
esac

# Arm folder and its settings file (--settings overrides it); stop if the file is missing, else load it
PIPELINE_DIR="${SCRIPT_DIR}/${ARM}"
if [ -z "$SETTINGS_FILE" ]; then
    SETTINGS_FILE="${PIPELINE_DIR}/submit_settings.sh"
fi
if [ ! -f "$SETTINGS_FILE" ]; then
    echo "ERROR: Settings file not found: $SETTINGS_FILE"
    echo "Copy ${PIPELINE_DIR}/submit_settings.template.sh and edit it first."
    exit 1
fi
source "$SETTINGS_FILE"

# Command-line environment overrides win over values assigned in the settings file.
[ -n "$ENV_OVERRIDE_CONDA_ENV_PYTHON" ] && CONDA_ENV_PYTHON="$ENV_OVERRIDE_CONDA_ENV_PYTHON"
[ -n "$ENV_OVERRIDE_MLP_PARAM_LABEL" ] && MLP_PARAM_LABEL="$ENV_OVERRIDE_MLP_PARAM_LABEL"
[ -n "$ENV_OVERRIDE_MLP_ARGS" ] && MLP_ARGS="$ENV_OVERRIDE_MLP_ARGS"
[ -n "$ENV_OVERRIDE_RESNET_PARAM_LABEL" ] && RESNET_PARAM_LABEL="$ENV_OVERRIDE_RESNET_PARAM_LABEL"
[ -n "$ENV_OVERRIDE_RESNET_ARGS" ] && RESNET_ARGS="$ENV_OVERRIDE_RESNET_ARGS"
[ -n "$ENV_OVERRIDE_PYTORCH_REQUIRE_GPU" ] && PYTORCH_REQUIRE_GPU="$ENV_OVERRIDE_PYTORCH_REQUIRE_GPU"

# Lowercase and trim the model list and gene set
MODELS="$(echo "$MODELS" | tr '[:upper:]' '[:lower:]' | xargs)"
GENE_SET_OVERRIDE="$(echo "$GENE_SET_OVERRIDE" | xargs)"

# Map HVG, Random_genes and both to their labels; other gene sets must be path-safe
if [ -n "$GENE_SET_OVERRIDE" ]; then
    case "$(echo "$GENE_SET_OVERRIDE" | tr '[:upper:]' '[:lower:]')" in
        hvg) GENE_SET_OVERRIDE="HVG" ;;
        random|random_genes) GENE_SET_OVERRIDE="Random_genes" ;;
        both) GENE_SET_OVERRIDE="both" ;;
        *)
            if ! [[ "$GENE_SET_OVERRIDE" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then
                echo "ERROR: --gene-set must be both or a path-safe target-set label."
                exit 1
            fi
            ;;
    esac
fi

# Which jobs to run; MLP and ResNet also need the export
RUN_XGBOOST=false
RUN_EXPORT=false
RUN_MLP=false
RUN_RESNET=false

if [ "$MODELS" = "all" ]; then
    RUN_XGBOOST=true
    RUN_EXPORT=true
    RUN_MLP=true
    RUN_RESNET=true
else
    IFS=',' read -r -a requested_models <<< "$MODELS"
    for model in "${requested_models[@]}"; do
        model="$(echo "$model" | tr '[:upper:]' '[:lower:]' | xargs)"
        case "$model" in
            xgboost) RUN_XGBOOST=true ;;
            export) RUN_EXPORT=true ;;
            mlp|python_mlp) RUN_MLP=true; RUN_EXPORT=true ;;
            resnet) RUN_RESNET=true; RUN_EXPORT=true ;;
            "") ;;
            *) echo "ERROR: Unsupported model in --models: $model"; exit 1 ;;
        esac
    done
fi

# Skip the export when reusing an existing one
if $USE_EXISTING_EXPORT; then
    RUN_EXPORT=false
fi

# Stop if nothing was selected
if ! $RUN_XGBOOST && ! $RUN_EXPORT && ! $RUN_MLP && ! $RUN_RESNET; then
    echo "ERROR: No models selected."
    exit 1
fi

# Gene chunks must be a positive integer; note when no PyTorch model uses them
if ! [[ "$GENE_CHUNKS" =~ ^[0-9]+$ ]] || [ "$GENE_CHUNKS" -lt 1 ]; then
    echo "ERROR: --gene-chunks must be a positive integer."
    exit 1
fi
if [ "$GENE_CHUNKS" -gt 1 ] && ! $RUN_MLP && ! $RUN_RESNET; then
    echo "NOTE: --gene-chunks only affects PyTorch model jobs; no such model selected."
fi

# Stop if a required setting is missing; MLP and ResNet also need a GPU partition and Python environment
for var in PARTITION CONDA_ENV_R CONFIGS_DIR LOG_BASE_DIR; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: $var is not set in $SETTINGS_FILE"
        exit 1
    fi
done
if $RUN_MLP || $RUN_RESNET; then
    for var in GPU_PARTITION CONDA_ENV_PYTHON; do
        if [ -z "${!var:-}" ]; then
            echo "ERROR: $var is required when submitting MLP or ResNet."
            exit 1
        fi
    done
fi

# Resources, model labels and model options; settings override these defaults
XGB_CPUS="${XGB_CPUS:-16}"
XGB_MEM="${XGB_MEM:-64G}"
XGB_TIME="${XGB_TIME:-12:00:00}"
EXPORT_CPUS="${PYTORCH_EXPORT_CPUS:-4}"
EXPORT_MEM="${PYTORCH_EXPORT_MEM:-64G}"
EXPORT_TIME="${PYTORCH_EXPORT_TIME:-06:00:00}"
RESNET_CPUS="${RESNET_CPUS:-4}"
RESNET_MEM="${RESNET_MEM:-64G}"
RESNET_TIME="${RESNET_TIME:-24:00:00}"
RESNET_GPUS="${RESNET_GPUS:-1}"
MLP_CPUS="${MLP_CPUS:-4}"
MLP_MEM="${MLP_MEM:-32G}"
MLP_TIME="${MLP_TIME:-12:00:00}"
MLP_GPUS="${MLP_GPUS:-1}"
MLP_PARAM_LABEL="${MLP_PARAM_LABEL:-h256_l3_drop0.1_ep100_bs256_lr0.001_wd0.0001_pat10_seed123}"
MLP_ARGS="${MLP_ARGS:---hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 --weight-decay 0.0001 --patience 10 --seed 123}"
RESNET_PARAM_LABEL="${RESNET_PARAM_LABEL:-h128_b3_drop0.1_ep200_bs256_lr0.001_wd0.0001_pat15_seed123}"
PYTORCH_REQUIRE_GPU="${PYTORCH_REQUIRE_GPU:-true}"
PYTORCH_AGGREGATE_CPUS="${PYTORCH_AGGREGATE_CPUS:-2}"
PYTORCH_AGGREGATE_MEM="${PYTORCH_AGGREGATE_MEM:-16G}"
PYTORCH_AGGREGATE_TIME="${PYTORCH_AGGREGATE_TIME:-02:00:00}"

# Stop if the configs folder is missing
if [ ! -d "$CONFIGS_DIR" ]; then
    echo "ERROR: Config directory not found: $CONFIGS_DIR"
    exit 1
fi

# Configs of the named samples, or every config under CONFIGS_DIR
CONFIG_FILES=()
if [ -n "$SPECIFIC_DATASETS" ]; then
    IFS=',' read -r -a datasets <<< "$SPECIFIC_DATASETS"
    for dataset in "${datasets[@]}"; do
        config="${CONFIGS_DIR}/${dataset}/config.R"
        if [ ! -f "$config" ]; then
            echo "ERROR: Config not found for dataset $dataset: $config"
            exit 1
        fi
        CONFIG_FILES+=("$config")
    done
else
    shopt -s nullglob
    CONFIG_FILES=("${CONFIGS_DIR}"/*/config.R)
    shopt -u nullglob
fi

# Stop if no config was found
if [ "${#CONFIG_FILES[@]}" -eq 0 ]; then
    echo "ERROR: No dataset configs found under $CONFIGS_DIR"
    exit 1
fi

# Submit one job of run_new_model.sbatch and print its job ID (or a placeholder on a dry run)
submit_job() {
    local label="$1"
    local partition="$2"
    local cpus="$3"
    local mem="$4"
    local time_limit="$5"
    local gpus="$6"
    local dependency="$7"
    local export_values="$8"
    local log_dir="$9"

    # sbatch options, with GPUs and an afterok dependency when given
    local args=(
        --parsable
        --job-name="${label}"
        --partition="${partition}"
        --nodes=1
        --ntasks-per-node=1
        --cpus-per-task="${cpus}"
        --mem="${mem}"
        --time="${time_limit}"
        --output="${log_dir}/${label}_%j.log"
        --error="${log_dir}/${label}_%j.err"
        --export="${export_values}"
    )
    if [ "$gpus" -gt 0 ]; then
        args+=(--gres="gpu:${gpus}")
    fi
    if [ -n "$dependency" ]; then
        args+=(--dependency="afterok:${dependency}")
    fi
    args+=("${SCRIPT_DIR}/shared/slurm/run_new_model.sbatch")

    # On a dry run, print the command and return a placeholder ID
    if $DRY_RUN; then
        echo "    [DRY RUN] sbatch ${args[*]}" >&2
        echo "DRY_${label}"
        return
    fi

    # Submit; stop if sbatch failed or returned no numeric job ID
    local output
    if ! output=$(sbatch "${args[@]}" 2>&1); then
        echo "ERROR: Failed to submit $label: $output" >&2
        return 1
    fi
    local job_id="${output%%;*}"
    if [[ ! "$job_id" =~ ^[0-9]+$ ]]; then
        echo "ERROR: Could not parse job ID from sbatch output: $output" >&2
        return 1
    fi
    echo "    $label: $job_id" >&2
    echo "$job_id"
}


# Join job IDs with ":" for a dependency list
join_job_ids() {
    local IFS=:
    echo "$*"
}

# Submit an MLP or ResNet job, or one job per gene chunk plus an aggregation job that waits for all chunks
submit_pytorch_model_jobs() {
    local model="$1"
    local dataset="$2"
    local dependency="$3"
    local common_export_values="$4"
    local param_label="$5"
    local cpus="$6"
    local mem="$7"
    local time_limit="$8"
    local gpus="$9"
    local extra_args="${10}"
    local log_dir="${11}"

    # No chunks: a single job
    if [ "$GENE_CHUNKS" -le 1 ]; then
        local model_export="${common_export_values},CONDA_ENV_PYTHON=${CONDA_ENV_PYTHON},MODEL_NAME=${model},MODEL_PARAM_LABEL=${param_label},MODEL_REQUIRE_GPU=${PYTORCH_REQUIRE_GPU},MODEL_ARGS=${extra_args}"
        submit_job "${model}_${dataset}" "$GPU_PARTITION" "$cpus" "$mem" "$time_limit" "$gpus" "$dependency" "$model_export" "$log_dir"
        return
    fi

    # One job per chunk, each given its chunk index
    local chunk_jobs=()
    local chunk label chunk_export chunk_job chunk_tag
    for chunk in $(seq 1 "$GENE_CHUNKS"); do
        chunk_tag=$(printf "c%02dof%02d" "$chunk" "$GENE_CHUNKS")
        label="${model}_${dataset}_${chunk_tag}"
        chunk_export="${common_export_values},CONDA_ENV_PYTHON=${CONDA_ENV_PYTHON},MODEL_NAME=${model},MODEL_PARAM_LABEL=${param_label},MODEL_REQUIRE_GPU=${PYTORCH_REQUIRE_GPU},MODEL_ARGS=${extra_args},MODEL_GENE_CHUNKS=${GENE_CHUNKS},MODEL_GENE_CHUNK_INDEX=${chunk}"
        chunk_job=$(submit_job "$label" "$GPU_PARTITION" "$cpus" "$mem" "$time_limit" "$gpus" "$dependency" "$chunk_export" "$log_dir")
        chunk_jobs+=("$chunk_job")
    done

    # Aggregation job after every chunk job succeeds
    local aggregate_dependency
    aggregate_dependency=$(join_job_ids "${chunk_jobs[@]}")
    local aggregate_export="${common_export_values},CONDA_ENV_PYTHON=${CONDA_ENV_PYTHON},MODEL_NAME=pytorch_aggregate,MODEL_AGGREGATE_SOURCE=${model},MODEL_PARAM_LABEL=${param_label}"
    local aggregate_job
    aggregate_job=$(submit_job "${model}_aggregate_${dataset}" "$PARTITION" "$PYTORCH_AGGREGATE_CPUS" "$PYTORCH_AGGREGATE_MEM" "$PYTORCH_AGGREGATE_TIME" 0 "$aggregate_dependency" "$aggregate_export" "$log_dir")
    echo "chunks:${chunk_jobs[*]} aggregate:${aggregate_job}"
}

# Print the plan
echo "New-model submission"
echo "Arm:      $ARM"
echo "Settings: $SETTINGS_FILE"
echo "Datasets: ${#CONFIG_FILES[@]}"
echo "Models:   $MODELS"
echo "Existing PyTorch export: $($USE_EXISTING_EXPORT && echo 'yes' || echo 'no')"
echo "Gene chunks: $GENE_CHUNKS"
if [ -n "$GENE_SET_OVERRIDE" ]; then
    echo "Gene set: $GENE_SET_OVERRIDE"
else
    echo "Gene set: config default"
fi
echo "Mode:     $($DRY_RUN && echo 'dry run' || echo 'live')"
echo

# Submit the jobs of each sample
for config in "${CONFIG_FILES[@]}"; do
    # Sample name, config path and log folder (created on a live run)
    dataset="$(basename "$(dirname "$config")")"
    config_path="$(realpath "$config")"
    log_dir="${LOG_BASE_DIR}/${dataset}/new_models"
    if ! $DRY_RUN; then
        mkdir -p "$log_dir"
    fi

    echo "  Dataset: $dataset"
    # Variables passed to every job, plus the gene set when overridden
    common_export="ALL,CONFIG_PATH=${config_path},PIPELINE_DIR=${PIPELINE_DIR},ARM=${ARM},CONDA_ENV_R=${CONDA_ENV_R}"
    gene_set_export=""
    if [ -n "$GENE_SET_OVERRIDE" ]; then
        gene_set_export=",SCMULTIPREDICT_GENE_SET=${GENE_SET_OVERRIDE}"
    fi

    # Jobs that are not run are shown as SKIPPED
    xgb_job="SKIPPED"
    export_job="SKIPPED"
    mlp_job="SKIPPED"
    resnet_job="SKIPPED"

    # XGBoost and export start after --after when given
    if $RUN_XGBOOST; then
        xgb_job=$(submit_job "xgboost_${dataset}" "$PARTITION" "$XGB_CPUS" "$XGB_MEM" "$XGB_TIME" 0 "$AFTER_JOB" "${common_export},MODEL_NAME=xgboost${gene_set_export}" "$log_dir")
    fi
    if $RUN_EXPORT; then
        export_job=$(submit_job "pytorch_export_${dataset}" "$PARTITION" "$EXPORT_CPUS" "$EXPORT_MEM" "$EXPORT_TIME" 0 "$AFTER_JOB" "${common_export},MODEL_NAME=export${gene_set_export}" "$log_dir")
    fi
    # MLP and ResNet start after the export, else after --after
    deep_dependency="$AFTER_JOB"
    if $RUN_EXPORT; then
        deep_dependency="$export_job"
    fi
    if $RUN_RESNET; then
        resnet_job=$(submit_pytorch_model_jobs "resnet" "$dataset" "$deep_dependency" "${common_export}${gene_set_export}" "$RESNET_PARAM_LABEL" "$RESNET_CPUS" "$RESNET_MEM" "$RESNET_TIME" "$RESNET_GPUS" "${RESNET_ARGS:-}" "$log_dir")
    fi
    if $RUN_MLP; then
        mlp_job=$(submit_pytorch_model_jobs "mlp" "$dataset" "$deep_dependency" "${common_export}${gene_set_export}" "$MLP_PARAM_LABEL" "$MLP_CPUS" "$MLP_MEM" "$MLP_TIME" "$MLP_GPUS" "${MLP_ARGS:-}" "$log_dir")
    fi

    # Print the job IDs of this sample
    echo "    Jobs: XGBoost=$xgb_job; Export=$export_job; MLP=$mlp_job; ResNet=$resnet_job"
    echo
done

if $DRY_RUN; then
    echo "Dry run complete; no jobs were submitted."
else
    echo "Submission complete. Monitor with: squeue -u $USER"
fi
