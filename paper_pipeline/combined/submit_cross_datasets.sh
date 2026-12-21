#!/bin/bash
# ============================================================================
# Cross-Dataset Pipeline Submission - Combined (RNA+ATAC)
# ============================================================================
#
# Submits pairwise cross-dataset generalization jobs:
#   train dataset A -> test dataset B
#   train dataset B -> test dataset A
#
# These jobs require that feature extraction has already completed for every
# dataset/feature arm being compared.
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script, the default settings file and the Slurm runner (environment variables override them)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$SCRIPT_DIR"
DEFAULT_SETTINGS_FILE="${PIPELINE_DIR}/submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"
CROSS_SLURM_RUNNER="${CROSS_SLURM_RUNNER:-${PIPELINE_DIR}/slurm/run_cross_dataset.sbatch}"

# Defaults of the options
DRY_RUN=false
SPECIFIC_DATASETS=""
TRAIN_DATASETS=""
TEST_DATASETS=""
EXPLICIT_PAIRS=""
MODELS="linear"
FEATURE_ARM="config"
GENE_SET="config"
EXTERNAL_SPLITS="test"
MIN_COMMON_FEATURES="1"
PREDICTORS="all"
MAX_GENES=""
DEPENDENCY=""
NN_TF_CONDA_ENV=""
RUN_LABEL=""
MODEL_MODE="refit"
INCLUDE_SELF=false

# Print the usage
usage() {
    cat << 'EOF'
Cross-Dataset Pipeline Submission - Combined (RNA+ATAC)

Usage:
  bash submit_cross_datasets.sh [OPTIONS]

Dataset selection:
  --datasets d1,d2         Submit all ordered non-self pairs among datasets
  --train-datasets d1,d2   Source/training datasets for Cartesian pairs
  --test-datasets d3,d4    External/evaluation datasets for Cartesian pairs
  --pairs A:B,C:D          Explicit train:test pairs
  --include-self           Keep self pairs such as A:A (default: skip)

Model and feature options:
  --models linear,nn       Models to submit (default: linear)
  --feature-arm LABEL      peak_approach, peak_consensus, bins_500bp_tss, bins_500bp_genomewide,
                           config, or auto (default: config)
  --gene-set SET           HVG, Random_genes, both, config, or auto (default: config)
  --external-splits LIST   test, all, or comma-separated train,validation,test
                           (default: test)
  --min-common-features N  Skip genes with fewer shared predictors (default: 1)
  --predictors SET         all = RNA genes + ATAC features, rna = RNA genes only, atac = ATAC features only (linear, refit; default: all)
  --max-genes N            Optional quick-test cap
  --model-mode MODE        refit or pretrained (default: refit)
  --run-label LABEL        Add a path-safe output/log folder label for reruns
  --nn-conda-env NAME      Optional TensorFlow env passed to 06a --conda-env

Submission options:
  --settings PATH          Use a submit_settings.sh outside the repo
  --dependency IDS         Apply a SLURM dependency, for example afterok:123:456
  --dry-run                Preview jobs without submitting to SLURM
  --help, -h               Show this help message

Config layout:
  CONFIGS_DIR/
    SAMPLE_NAME/
      config.R

Resource settings:
  Linear jobs use CROSS_LINEAR_CPUS/MEM/TIME if set, otherwise STEP_5_*.
  NN jobs use CROSS_NN_CPUS/MEM/TIME if set, otherwise STEP_6_*.
  Both use CONDA_ENV_R by default. Override activation with
  CROSS_LINEAR_CONDA_ENV or CROSS_NN_CONDA_ENV in the settings file.

Examples:
  bash submit_cross_datasets.sh \
    --settings /path/to/combined_submit_settings.sh \
    --datasets E7.5_rep1,E7.5_rep2 \
    --feature-arm bins_500bp_genomewide \
    --gene-set HVG \
    --run-label april17_test \
    --models linear,nn \
    --dry-run

  bash submit_cross_datasets.sh \
    --pairs E7.5_rep1:E7.5_rep2 \
    --feature-arm peak_consensus \
    --gene-set HVG
EOF
}

# Read each option and its value
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run)
            DRY_RUN=true; shift ;;
        --datasets)
            SPECIFIC_DATASETS="$2"; shift 2 ;;
        --train-datasets)
            TRAIN_DATASETS="$2"; shift 2 ;;
        --test-datasets)
            TEST_DATASETS="$2"; shift 2 ;;
        --pairs)
            EXPLICIT_PAIRS="$2"; shift 2 ;;
        --include-self)
            INCLUDE_SELF=true; shift ;;
        --models)
            MODELS="$2"; shift 2 ;;
        --feature-arm)
            FEATURE_ARM="$2"; shift 2 ;;
        --gene-set)
            GENE_SET="$2"; shift 2 ;;
        --external-splits)
            EXTERNAL_SPLITS="$2"; shift 2 ;;
        --min-common-features)
            MIN_COMMON_FEATURES="$2"; shift 2 ;;
        --predictors)
            PREDICTORS="$2"; shift 2 ;;
        --max-genes)
            MAX_GENES="$2"; shift 2 ;;
        --model-mode)
            MODEL_MODE="$2"; shift 2 ;;
        --run-label)
            RUN_LABEL="$2"; shift 2 ;;
        --nn-conda-env)
            NN_TF_CONDA_ENV="$2"; shift 2 ;;
        --dependency)
            DEPENDENCY="$2"; shift 2 ;;
        --settings)
            SETTINGS_FILE="$2"; shift 2 ;;
        --help|-h)
            usage; exit 0 ;;
        *)
            echo "Unknown option: $1"
            echo "Use --help for usage."
            exit 1 ;;
    esac
done

# Stop if the settings file is missing, else load it
if [ ! -f "$SETTINGS_FILE" ]; then
    echo "ERROR: Settings file not found: $SETTINGS_FILE"
    echo ""
    echo "Default location: $DEFAULT_SETTINGS_FILE"
    echo "Pass --settings /path/to/combined_submit_settings.sh or set SCMULTIPREDICT_SETTINGS."
    exit 1
fi
source "$SETTINGS_FILE"

# TensorFlow environment from the settings when not given as an option
if [ -z "$NN_TF_CONDA_ENV" ] && [ -n "${CROSS_NN_TF_CONDA_ENV:-}" ]; then
    NN_TF_CONDA_ENV="$CROSS_NN_TF_CONDA_ENV"
fi

# Stop if the runner or the configs folder is missing
if [ ! -f "$CROSS_SLURM_RUNNER" ]; then
    echo "ERROR: SLURM cross-dataset runner not found: $CROSS_SLURM_RUNNER"
    exit 1
fi

if [ -z "${CONFIGS_DIR:-}" ]; then
    echo "ERROR: CONFIGS_DIR is not set in settings file: $SETTINGS_FILE"
    exit 1
fi

if [ ! -d "$CONFIGS_DIR" ]; then
    echo "ERROR: Configs directory not found: $CONFIGS_DIR"
    exit 1
fi

# Split a comma-separated string into a named array, trimming spaces and dropping empty items
split_csv() {
    local value="$1"
    local -n out_ref="$2"
    out_ref=()
    local item
    IFS=',' read -ra raw_items <<< "$value"
    for item in "${raw_items[@]}"; do
        item="${item#"${item%%[![:space:]]*}"}"
        item="${item%"${item##*[![:space:]]}"}"
        if [ -n "$item" ]; then
            out_ref+=("$item")
        fi
    done
}

# Map model aliases to linear or nn
normalize_model() {
    local model="$1"
    model=$(printf '%s' "$model" | tr '[:upper:]' '[:lower:]')
    case "$model" in
        linear|linear_tree|linear-tree|tree)
            printf 'linear'
            ;;
        nn|neural|neural_network|neural-network|deepnn)
            printf 'nn'
            ;;
        *)
            echo "ERROR: Unknown model '$1'. Allowed: linear, nn" >&2
            exit 1
            ;;
    esac
}

# Value of a setting, or of a fallback setting when the first is empty
get_setting_with_fallback() {
    local primary="$1"
    local fallback="$2"
    local value
    value=$(eval "printf '%s' \"\${$primary:-}\"")
    if [ -z "$value" ]; then
        value=$(eval "printf '%s' \"\${$fallback:-}\"")
    fi
    printf '%s' "$value"
}

# CPUs, memory, time and conda environment per model: CROSS_* settings, else the step 5 (linear) or step 6 (nn) settings
get_model_cpus() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_CPUS" "STEP_5_CPUS"
    else
        get_setting_with_fallback "CROSS_NN_CPUS" "STEP_6_CPUS"
    fi
}

get_model_mem() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_MEM" "STEP_5_MEM"
    else
        get_setting_with_fallback "CROSS_NN_MEM" "STEP_6_MEM"
    fi
}

get_model_time() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_TIME" "STEP_5_TIME"
    else
        get_setting_with_fallback "CROSS_NN_TIME" "STEP_6_TIME"
    fi
}

get_model_conda_env() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_CONDA_ENV" "CONDA_ENV_R"
    else
        get_setting_with_fallback "CROSS_NN_CONDA_ENV" "CONDA_ENV_R"
    fi
}

# Replace characters that are not safe in job names and paths
safe_job_label() {
    printf '%s' "$1" | tr -c 'A-Za-z0-9_.-' '_'
}

# Make the run label path-safe
if [ -n "$RUN_LABEL" ]; then
    RUN_LABEL="$(safe_job_label "$RUN_LABEL")"
fi

# Map model-mode aliases to refit or pretrained
MODEL_MODE=$(printf '%s' "$MODEL_MODE" | tr '[:upper:]' '[:lower:]')
case "$MODEL_MODE" in
    refit|retrain|train)
        MODEL_MODE="refit"
        ;;
    pretrained|saved|saved_model|saved_models|reuse|transfer)
        MODEL_MODE="pretrained"
        ;;
    *)
        echo "ERROR: Unknown model mode '$MODEL_MODE'. Allowed: refit, pretrained" >&2
        exit 1
        ;;
esac

# Absolute config path of a sample; stop if it is missing
config_for_dataset() {
    local dataset="$1"
    local cfg="${CONFIGS_DIR}/${dataset}/config.R"
    if [ ! -f "$cfg" ]; then
        echo "ERROR: Config not found for dataset '$dataset': $cfg" >&2
        exit 1
    fi
    realpath "$cfg"
}

# Output paths read from each sample's config, cached by sample
declare -A META_FEATURE_DIR
declare -A META_LINEAR_MODEL_DIR
declare -A META_NN_MODEL_DIR
declare -A META_BASE_RESULTS_DIR
declare -A META_DIMRED_SUFFIX
declare -A META_CONFIG_FEATURE_ARM

# Read the feature, model and results folders, the dimension-reduction suffix and the feature arm from a config with R (once per sample)
load_config_meta() {
    local dataset="$1"
    if [ -n "${META_FEATURE_DIR[$dataset]:-}" ]; then
        return
    fi

    local cfg
    cfg=$(config_for_dataset "$dataset")
    local meta
    meta=$(
        CFG_PATH="$cfg" Rscript --vanilla -e '
cfg <- new.env(parent = globalenv())
invisible(capture.output(sys.source(Sys.getenv("CFG_PATH"), envir = cfg)))
get_val <- function(name) {
  if (!exists(name, envir = cfg, inherits = FALSE)) return("")
  value <- get(name, envir = cfg, inherits = FALSE)
  if (is.null(value) || length(value) == 0) return("")
  as.character(value[[1L]])
}
cat(paste(
  path.expand(get_val("OUTPUT_FEATURES_DIR")),
  path.expand(get_val("OUTPUT_MODELS_LINEAR_DIR")),
  path.expand(get_val("OUTPUT_MODELS_NN_DIR")),
  path.expand(get_val("BASE_RESULTS_DIR")),
  get_val("DIMRED_METHOD_SUFFIX"),
  get_val("ATAC_FEATURE_APPROACH_LABEL"),
  sep = "	"
))
'
    )

    # Split the tab-separated values
    local feature_dir="" linear_model_dir="" nn_model_dir="" base_results_dir="" dimred_suffix="" config_feature_arm=""
    IFS=$'	' read -r feature_dir linear_model_dir nn_model_dir base_results_dir dimred_suffix config_feature_arm <<< "$meta"

    # Stop if a required path is empty
    if [ -z "$feature_dir" ] || [ -z "$linear_model_dir" ] || [ -z "$nn_model_dir" ] || [ -z "$base_results_dir" ]; then
        echo "ERROR: Failed to resolve required combined paths from $cfg" >&2
        exit 1
    fi

    # Cache the paths; default suffix combined and default arm peak_approach
    META_FEATURE_DIR[$dataset]="$feature_dir"
    META_LINEAR_MODEL_DIR[$dataset]="$linear_model_dir"
    META_NN_MODEL_DIR[$dataset]="$nn_model_dir"
    META_BASE_RESULTS_DIR[$dataset]="$base_results_dir"
    META_DIMRED_SUFFIX[$dataset]="${dimred_suffix:-combined}"
    META_CONFIG_FEATURE_ARM[$dataset]="${config_feature_arm:-peak_approach}"
}

# Feature folder of the requested arm: the config's folder when the arm is the config's, else a subfolder named after the arm
resolve_combined_feature_dir() {
    local base_dir="$1"
    local requested_feature_arm="$2"
    local config_feature_arm="$3"

    if [ -z "$requested_feature_arm" ] || [ "$requested_feature_arm" = "config" ] || [ "$requested_feature_arm" = "auto" ] || [ "$requested_feature_arm" = "$config_feature_arm" ]; then
        printf '%s' "$base_dir"
        return
    fi

    local leaf
    leaf="$(basename "$base_dir")"
    if [ "$leaf" = "$requested_feature_arm" ]; then
        printf '%s' "$base_dir"
        return
    fi

    printf '%s' "${base_dir%/}/${requested_feature_arm}"
}

# Model folder of the requested arm: replace the arm folder at the end of the config's path, else add the arm as a subfolder
resolve_combined_model_dir() {
    local model_dir="$1"
    local requested_feature_arm="$2"
    local config_feature_arm="$3"

    if [ -z "$requested_feature_arm" ] || [ "$requested_feature_arm" = "config" ] || [ "$requested_feature_arm" = "auto" ] || [ "$requested_feature_arm" = "$config_feature_arm" ]; then
        printf '%s' "$model_dir"
        return
    fi

    local leaf
    leaf="$(basename "$model_dir")"
    if [ "$leaf" = "$config_feature_arm" ] || [ "$leaf" = "peak_approach" ] || [ "$leaf" = "peak_consensus" ] || [[ "$leaf" =~ ^bins_[0-9]+bp_ ]]; then
        printf '%s/%s' "$(dirname "$model_dir")" "$requested_feature_arm"
        return
    fi

    printf '%s/%s' "$model_dir" "$requested_feature_arm"
}

# Names of all samples with a config under CONFIGS_DIR
discover_all_datasets() {
    local -n out_ref="$1"
    out_ref=()
    local cfg
    shopt -s nullglob
    for cfg in "${CONFIGS_DIR}"/*/config.R; do
        out_ref+=("$(basename "$(dirname "$cfg")")")
    done
    shopt -u nullglob
    if [ ${#out_ref[@]} -eq 0 ]; then
        echo "ERROR: No config.R files found under $CONFIGS_DIR/*/config.R"
        exit 1
    fi
}

# Requested models, mapped to linear or nn
declare -a MODEL_LIST_RAW
declare -a MODEL_LIST
split_csv "$MODELS" MODEL_LIST_RAW
if [ ${#MODEL_LIST_RAW[@]} -eq 0 ]; then
    echo "ERROR: No models requested."
    exit 1
fi
for model in "${MODEL_LIST_RAW[@]}"; do
    MODEL_LIST+=("$(normalize_model "$model")")
done

# Build the train:test pairs from --pairs, or from the train and test lists (default: every sample), skipping self pairs unless --include-self
declare -a DATASET_LIST
declare -a TRAIN_LIST
declare -a TEST_LIST
declare -a PAIR_TRAIN
declare -a PAIR_TEST

# Explicit pairs; "A->B" is accepted as "A:B"
if [ -n "$EXPLICIT_PAIRS" ]; then
    declare -a PAIR_ITEMS
    split_csv "$EXPLICIT_PAIRS" PAIR_ITEMS
    for pair in "${PAIR_ITEMS[@]}"; do
        pair="${pair//->/:}"
        if [[ "$pair" != *:* ]]; then
            echo "ERROR: Pair '$pair' must be formatted as train:test"
            exit 1
        fi
        train_ds="${pair%%:*}"
        test_ds="${pair#*:}"
        if [ -z "$train_ds" ] || [ -z "$test_ds" ]; then
            echo "ERROR: Pair '$pair' must be formatted as train:test"
            exit 1
        fi
        if ! $INCLUDE_SELF && [ "$train_ds" = "$test_ds" ]; then
            continue
        fi
        PAIR_TRAIN+=("$train_ds")
        PAIR_TEST+=("$test_ds")
    done
else
    # All ordered pairs of the train and test lists
    if [ -n "$SPECIFIC_DATASETS" ]; then
        split_csv "$SPECIFIC_DATASETS" DATASET_LIST
    else
        discover_all_datasets DATASET_LIST
    fi

    if [ -n "$TRAIN_DATASETS" ]; then
        split_csv "$TRAIN_DATASETS" TRAIN_LIST
    else
        TRAIN_LIST=("${DATASET_LIST[@]}")
    fi

    if [ -n "$TEST_DATASETS" ]; then
        split_csv "$TEST_DATASETS" TEST_LIST
    else
        TEST_LIST=("${DATASET_LIST[@]}")
    fi

    for train_ds in "${TRAIN_LIST[@]}"; do
        for test_ds in "${TEST_LIST[@]}"; do
            if ! $INCLUDE_SELF && [ "$train_ds" = "$test_ds" ]; then
                continue
            fi
            PAIR_TRAIN+=("$train_ds")
            PAIR_TEST+=("$test_ds")
        done
    done
fi

# Stop if no pair is left
if [ ${#PAIR_TRAIN[@]} -eq 0 ]; then
    echo "ERROR: No train:test pairs to submit."
    echo "Use --datasets with at least two datasets, --train-datasets/--test-datasets, or --pairs."
    exit 1
fi

# Stop early if any config is missing
for i in "${!PAIR_TRAIN[@]}"; do
    config_for_dataset "${PAIR_TRAIN[$i]}" >/dev/null
    config_for_dataset "${PAIR_TEST[$i]}" >/dev/null
done

# Print the plan
echo ""
echo "============================================================"
echo "       scMultiPreDICT - Cross-Dataset Submission"
echo "                 Combined (RNA+ATAC)"
echo "============================================================"
echo ""
echo "  Pipeline dir:        $PIPELINE_DIR"
echo "  Settings:            $SETTINGS_FILE"
echo "  Runner:              $CROSS_SLURM_RUNNER"
echo "  Partition:           $PARTITION"
echo "  Log dir:             $LOG_BASE_DIR"
echo "  Feature arm:         $FEATURE_ARM"
echo "  Gene set:            $GENE_SET"
echo "  External splits:     $EXTERNAL_SPLITS"
echo "  Min common features: $MIN_COMMON_FEATURES"
echo "  Predictors:          $PREDICTORS"
echo "  Model mode:          $MODEL_MODE"
echo "  Models:              ${MODEL_LIST[*]}"
if [ -n "$RUN_LABEL" ]; then
echo "  Run label:           $RUN_LABEL"
fi
if [ -n "$MAX_GENES" ]; then
echo "  Max genes:           $MAX_GENES"
fi
if [ -n "$DEPENDENCY" ]; then
echo "  Dependency:          $DEPENDENCY"
fi
if $DRY_RUN; then
echo "  Mode:                DRY RUN (no jobs submitted)"
else
echo "  Mode:                LIVE SUBMISSION"
fi
echo ""
echo "  Pairs (${#PAIR_TRAIN[@]}):"
for i in "${!PAIR_TRAIN[@]}"; do
    echo "    - ${PAIR_TRAIN[$i]} -> ${PAIR_TEST[$i]}"
done
echo ""
echo "  Resources:"
for model in "${MODEL_LIST[@]}"; do
    printf "    %-6s [%s CPUs, %s RAM, %s, conda=%s]\n" \
        "$model" "$(get_model_cpus "$model")" "$(get_model_mem "$model")" \
        "$(get_model_time "$model")" "$(get_model_conda_env "$model")"
done
echo ""

if $DRY_RUN; then
    echo "--- DRY RUN: Showing commands that would be submitted ---"
    echo ""
fi

# Count and list of submitted jobs
TOTAL_JOBS=0
declare -a SUBMITTED_JOBS

# One job per pair and model
for i in "${!PAIR_TRAIN[@]}"; do
    train_ds="${PAIR_TRAIN[$i]}"
    test_ds="${PAIR_TEST[$i]}"
    train_cfg=$(config_for_dataset "$train_ds")
    test_cfg=$(config_for_dataset "$test_ds")

    # Output paths of both samples
    load_config_meta "$train_ds"
    load_config_meta "$test_ds"

    # Feature arm: the option, or the training sample's config arm
    feature_arm_label="$FEATURE_ARM"
    if [ "$feature_arm_label" = "config" ] || [ "$feature_arm_label" = "auto" ] || [ -z "$feature_arm_label" ]; then
        feature_arm_label="${META_CONFIG_FEATURE_ARM[$train_ds]}"
    fi

    # Feature folders of the arm for both samples
    train_feature_dir="$(resolve_combined_feature_dir "${META_FEATURE_DIR[$train_ds]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$train_ds]}")"
    test_feature_dir="$(resolve_combined_feature_dir "${META_FEATURE_DIR[$test_ds]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$test_ds]}")"

    # Job label and log folder of the pair, with the model mode and run label when set
    pair_label="$(safe_job_label "${train_ds}_to_${test_ds}")"
    pair_log_dir="${LOG_BASE_DIR}/cross_dataset/${train_ds}_to_${test_ds}"
    if [ "$MODEL_MODE" != "refit" ]; then
        pair_log_dir="${pair_log_dir}/mode_${MODEL_MODE}"
    fi
    if [ -n "$RUN_LABEL" ]; then
        pair_log_dir="${pair_log_dir}/${RUN_LABEL}"
    fi
    mkdir -p "$pair_log_dir"

    echo "------------------------------------------------------------"
    echo "  Pair:   $train_ds -> $test_ds"
    echo "  Train:  $train_cfg"
    echo "  Test:   $test_cfg"
    echo "  Feature arm: $feature_arm_label"
    echo "  Logs:   $pair_log_dir"

    # Skip the pair if a feature folder is missing
    if [ ! -d "$train_feature_dir" ]; then
        echo "    ERROR: train feature dir not found: $train_feature_dir" >&2
        echo ""
        continue
    fi
    if [ ! -d "$test_feature_dir" ]; then
        echo "    ERROR: test feature dir not found: $test_feature_dir" >&2
        echo ""
        continue
    fi

    for model in "${MODEL_LIST[@]}"; do
        # Resources, environment and job name of this model
        cpus=$(get_model_cpus "$model")
        mem=$(get_model_mem "$model")
        time_limit=$(get_model_time "$model")
        conda_env=$(get_model_conda_env "$model")
        job_name="cross_${model}_${pair_label}"
        if [ "$MODEL_MODE" != "refit" ]; then
            job_name="${job_name}_${MODEL_MODE}"
        fi
        if [ -n "$RUN_LABEL" ]; then
            job_name="${job_name}_${RUN_LABEL}"
        fi
        # Splits as a ";" list, since "," separates the --export values
        external_splits_export="${EXTERNAL_SPLITS//,/;}"

        # Saved model folder of the training sample for this model and arm
        train_model_dir="$(resolve_combined_model_dir "${META_LINEAR_MODEL_DIR[$train_ds]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$train_ds]}")"
        if [ "$model" = "nn" ]; then
            train_model_dir="$(resolve_combined_model_dir "${META_NN_MODEL_DIR[$train_ds]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$train_ds]}")"
        fi

        # Pretrained mode needs the saved models
        if [ "$MODEL_MODE" != "refit" ] && [ ! -d "$train_model_dir" ]; then
            echo "    ERROR: train model dir not found for $model: $train_model_dir" >&2
            continue
        fi

        # sbatch options; the runner reads the run settings from the exported variables
        sbatch_args=(
            --job-name="$job_name"
            -p "$PARTITION"
            -N 1
            --ntasks-per-node=1
            -c "$cpus"
            --mem="$mem"
            --time="$time_limit"
            --output="${pair_log_dir}/${model}_%j.log"
            --error="${pair_log_dir}/${model}_%j.err"
            --export="ALL,TRAIN_CONFIG_PATH=${train_cfg},TEST_CONFIG_PATH=${test_cfg},PIPELINE_DIR=${PIPELINE_DIR},CONDA_ENV_NAME=${conda_env},MODEL_TYPE=${model},MODEL_MODE_OPTION=${MODEL_MODE},FEATURE_ARM=${feature_arm_label},GENE_SET=${GENE_SET},EXTERNAL_SPLITS=${external_splits_export},MIN_COMMON_FEATURES=${MIN_COMMON_FEATURES},PREDICTORS=${PREDICTORS},MAX_GENES=${MAX_GENES},RUN_LABEL=${RUN_LABEL},NN_TF_CONDA_ENV=${NN_TF_CONDA_ENV},TRAIN_FEATURE_DIR=${train_feature_dir},TEST_FEATURE_DIR=${test_feature_dir},TRAIN_MODEL_DIR=${train_model_dir}"
        )

        # Optional dependency on other jobs
        if [ -n "$DEPENDENCY" ]; then
            sbatch_args+=(--dependency="$DEPENDENCY")
        fi

        sbatch_args+=("$CROSS_SLURM_RUNNER")

        # Print the command on a dry run, else submit and keep the job ID
        if $DRY_RUN; then
            echo "    [DRY RUN] sbatch ${sbatch_args[*]}"
        else
            job_output=$(sbatch "${sbatch_args[@]}" 2>&1)
            # Skip this model if the submission failed
            if [ $? -ne 0 ]; then
                echo "    ERROR submitting $model for $train_ds -> $test_ds: $job_output"
                continue
            fi
            job_id=$(echo "$job_output" | grep -oP '\d+$')
            echo "    $model: Job $job_id  [$cpus CPUs, $mem, $time_limit]"
            SUBMITTED_JOBS+=("${train_ds}->${test_ds}:${model}:${job_id}")
            TOTAL_JOBS=$((TOTAL_JOBS + 1))
        fi
    done
    echo ""
done

echo "============================================================"
echo "                   SUBMISSION SUMMARY"
echo "============================================================"
echo ""

if $DRY_RUN; then
    echo "  DRY RUN complete. No jobs were submitted."
    echo "  Remove --dry-run to submit for real."
else
    echo "  Total jobs submitted: $TOTAL_JOBS"
    echo ""
    for item in "${SUBMITTED_JOBS[@]}"; do
        echo "    $item"
    done
fi

echo ""
echo "  Monitor:  squeue -u $USER"
# Log folder pattern for the printed hint
log_base_suffix="<train>_to_<test>/"
if [ "$MODEL_MODE" != "refit" ]; then
log_base_suffix="<train>_to_<test>/mode_${MODEL_MODE}/"
fi
if [ -n "$RUN_LABEL" ]; then
echo "  Logs:     $LOG_BASE_DIR/cross_dataset/${log_base_suffix}${RUN_LABEL}/"
else
echo "  Logs:     $LOG_BASE_DIR/cross_dataset/${log_base_suffix}"
fi
echo ""
