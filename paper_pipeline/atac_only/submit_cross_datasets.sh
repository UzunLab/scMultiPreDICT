#!/bin/bash
# ============================================================================
# Cross-Dataset Pipeline Submission - ATAC-only
# ============================================================================
#
# Submits pairwise cross-dataset generalization jobs for the ATAC-only
# pipeline. The underlying cross-dataset model logic is shared with the
# combined pipeline, while this wrapper resolves ATAC-only feature/model/output
# directories for peak-based or genomewide-bin feature arms.
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folders of this script, the repository and the combined arm, the default settings file and the shared Slurm runner (environment variables override them)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
COMBINED_DIR="${REPO_ROOT}/combined"
DEFAULT_SETTINGS_FILE="${SCRIPT_DIR}/submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"
CROSS_SLURM_RUNNER="${CROSS_SLURM_RUNNER:-${COMBINED_DIR}/slurm/run_cross_dataset.sbatch}"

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
MAX_GENES=""
DEPENDENCY=""
NN_TF_CONDA_ENV=""
RUN_LABEL=""
MODEL_MODE="refit"
INCLUDE_SELF=false
ALLOW_SPECIES_MISMATCH=false

# Print the usage
usage() {
    cat << 'EOF'
Cross-Dataset Pipeline Submission - ATAC-only

Usage:
  bash atac_only/submit_cross_datasets.sh [OPTIONS]

Dataset selection:
  --datasets d1,d2         Submit all ordered non-self pairs among datasets
  --train-datasets d1,d2   Source/training datasets for Cartesian pairs
  --test-datasets d3,d4    External/evaluation datasets for Cartesian pairs
  --pairs A:B,C:D          Explicit train:test pairs
  --include-self           Keep self pairs such as A:A (default: skip)

Model options:
  --models linear,nn       Models to submit (default: linear)
  --feature-arm LABEL      peak_approach, bins_500bp_genomewide, or config
                           (default: config)
  --gene-set SET           HVG, Random_genes, both, or config (default: config)
  --external-splits LIST   test, all, or comma-separated train,validation,test
                           (default: test)
  --min-common-features N  Skip genes with fewer shared predictors (default: 1)
  --max-genes N            Optional quick-test cap
  --model-mode MODE        refit or pretrained (default: refit)
  --run-label LABEL        Add a path-safe output/log folder label for reruns
  --nn-conda-env NAME      Optional TensorFlow env passed to 06a --conda-env
  --allow-species-mismatch Allow train/test configs with different SPECIES

Submission options:
  --settings PATH          Use a submit_settings.sh outside the repo
  --dependency IDS         Apply a SLURM dependency, for example afterok:123:456
  --dry-run                Preview jobs without submitting to SLURM
  --help, -h               Show this help message

Notes:
  - Run the ATAC-only step 04 feature extraction for both datasets first.
  - For --feature-arm bins_500bp_genomewide, run the dense-bin workflow first.
  - For --model-mode pretrained, the source dataset must also have completed
    ATAC-only step 05 and/or step 06 for the requested feature arm.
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
        --max-genes)
            MAX_GENES="$2"; shift 2 ;;
        --model-mode)
            MODEL_MODE="$2"; shift 2 ;;
        --run-label)
            RUN_LABEL="$2"; shift 2 ;;
        --nn-conda-env)
            NN_TF_CONDA_ENV="$2"; shift 2 ;;
        --allow-species-mismatch)
            ALLOW_SPECIES_MISMATCH=true; shift ;;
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
    echo "Pass --settings /path/to/atac_submit_settings.sh or set SCMULTIPREDICT_SETTINGS."
    exit 1
fi
source "$SETTINGS_FILE"

# TensorFlow environment from the settings when not given as an option
if [ -z "$NN_TF_CONDA_ENV" ] && [ -n "${CROSS_NN_TF_CONDA_ENV:-}" ]; then
    NN_TF_CONDA_ENV="$CROSS_NN_TF_CONDA_ENV"
fi

# Stop if the runner or the configs folder is missing, or Rscript is not available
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

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript is required at submission time to resolve ATAC-only config paths."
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

# Replace characters that are not safe in paths and collapse repeated "_"
path_safe_label() {
    printf '%s' "$1" | sed -e 's/[^A-Za-z0-9_.-]/_/g' -e 's/__*/_/g'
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

# Map model-mode aliases to refit or pretrained
normalize_mode() {
    local mode
    mode=$(printf '%s' "$1" | tr '[:upper:]' '[:lower:]')
    case "$mode" in
        refit|retrain|train)
            printf 'refit'
            ;;
        pretrained|saved|saved_model|saved_models|reuse|transfer)
            printf 'pretrained'
            ;;
        *)
            echo "ERROR: Unknown model mode '$1'. Allowed: refit, pretrained" >&2
            exit 1
            ;;
    esac
}

# Map gene-set aliases to HVG, Random_genes, both or config
normalize_gene_set() {
    local gene_set="$1"
    local gene_set_lower
    gene_set_lower=$(printf '%s' "$gene_set" | tr '[:upper:]' '[:lower:]')
    case "$gene_set_lower" in
        config|"")
            printf 'config'
            ;;
        hvg)
            printf 'HVG'
            ;;
        random|random_genes)
            printf 'Random_genes'
            ;;
        both|all)
            printf 'both'
            ;;
        *)
            echo "ERROR: Unknown gene set '$1'. Allowed: HVG, Random_genes, both, config" >&2
            exit 1
            ;;
    esac
}

# Map feature-arm aliases to their folder names; other labels pass through
normalize_feature_arm() {
    local feature_arm="$1"
    local feature_arm_lower
    feature_arm_lower=$(printf '%s' "$feature_arm" | tr '[:upper:]' '[:lower:]')
    case "$feature_arm_lower" in
        config|"")
            printf 'config'
            ;;
        peak_approach|peak)
            printf 'peak_approach'
            ;;
        bins_500bp_genomewide|genomewide|dense|bins)
            printf 'bins_500bp_genomewide'
            ;;
        bins_500bp_tss)
            printf 'bins_500bp_tss'
            ;;
        *)
            printf '%s' "$feature_arm"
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

# CPUs, memory, time and conda environment per model: CROSS_* settings, else the step 3 (linear) or step 4 (nn) settings
get_model_cpus() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_CPUS" "STEP_3_CPUS"
    else
        get_setting_with_fallback "CROSS_NN_CPUS" "STEP_4_CPUS"
    fi
}

get_model_mem() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_MEM" "STEP_3_MEM"
    else
        get_setting_with_fallback "CROSS_NN_MEM" "STEP_4_MEM"
    fi
}

get_model_time() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_TIME" "STEP_3_TIME"
    else
        get_setting_with_fallback "CROSS_NN_TIME" "STEP_4_TIME"
    fi
}

get_model_conda_env() {
    if [ "$1" = "linear" ]; then
        get_setting_with_fallback "CROSS_LINEAR_CONDA_ENV" "CONDA_ENV_R"
    else
        get_setting_with_fallback "CROSS_NN_CONDA_ENV" "CONDA_ENV_R"
    fi
}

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
  sep = "\t"
))
'
    )

    # Split the tab-separated values
    local feature_dir="" linear_model_dir="" nn_model_dir="" base_results_dir="" dimred_suffix="" config_feature_arm=""
    IFS=$'\t' read -r feature_dir linear_model_dir nn_model_dir base_results_dir dimred_suffix config_feature_arm <<< "$meta"

    # Stop if a required path is empty
    if [ -z "$feature_dir" ] || [ -z "$linear_model_dir" ] || [ -z "$nn_model_dir" ] || [ -z "$base_results_dir" ]; then
        echo "ERROR: Failed to resolve required ATAC-only paths from $cfg" >&2
        exit 1
    fi

    # Cache the paths; default suffix atac and default arm peak_approach
    META_FEATURE_DIR[$dataset]="$feature_dir"
    META_LINEAR_MODEL_DIR[$dataset]="$linear_model_dir"
    META_NN_MODEL_DIR[$dataset]="$nn_model_dir"
    META_BASE_RESULTS_DIR[$dataset]="$base_results_dir"
    META_DIMRED_SUFFIX[$dataset]="${dimred_suffix:-atac}"
    META_CONFIG_FEATURE_ARM[$dataset]="${config_feature_arm:-peak_approach}"
}

# Feature folder of the requested arm: the config's folder when the arm is the config's, else a subfolder named after the arm
resolve_atac_feature_dir() {
    local base_dir="$1"
    local requested_feature_arm="$2"
    local config_feature_arm="$3"

    if [ -z "$requested_feature_arm" ] || [ "$requested_feature_arm" = "config" ] || [ "$requested_feature_arm" = "$config_feature_arm" ]; then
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
resolve_atac_model_dir() {
    local model_dir="$1"
    local requested_feature_arm="$2"
    local config_feature_arm="$3"

    if [ -z "$requested_feature_arm" ] || [ "$requested_feature_arm" = "config" ] || [ "$requested_feature_arm" = "$config_feature_arm" ]; then
        printf '%s' "$model_dir"
        return
    fi

    local leaf
    leaf="$(basename "$model_dir")"
    if [ "$leaf" = "$config_feature_arm" ] || [ "$leaf" = "peak_approach" ] || [[ "$leaf" =~ ^bins_[0-9]+bp_ ]]; then
        printf '%s/%s' "$(dirname "$model_dir")" "$requested_feature_arm"
        return
    fi

    printf '%s/%s' "$model_dir" "$requested_feature_arm"
}

# Names of all samples with a config under CONFIGS_DIR
collect_all_datasets() {
    local -n out_ref="$1"
    out_ref=()
    shopt -s nullglob
    local cfg
    for cfg in "${CONFIGS_DIR}"/*/config.R; do
        out_ref+=("$(basename "$(dirname "$cfg")")")
    done
    shopt -u nullglob
}

# All ordered pairs within one sample list, skipping self pairs unless --include-self
build_pairs_from_datasets() {
    local -n datasets_ref="$1"
    local -n pairs_ref="$2"
    pairs_ref=()
    local train_ds test_ds
    for train_ds in "${datasets_ref[@]}"; do
        for test_ds in "${datasets_ref[@]}"; do
            if [ "$train_ds" = "$test_ds" ] && ! $INCLUDE_SELF; then
                continue
            fi
            pairs_ref+=("${train_ds}:${test_ds}")
        done
    done
}

# All train:test pairs of a train list and a test list, skipping self pairs unless --include-self
build_pairs_from_train_test() {
    local -n train_ref="$1"
    local -n test_ref="$2"
    local -n pairs_ref="$3"
    pairs_ref=()
    local train_ds test_ds
    for train_ds in "${train_ref[@]}"; do
        for test_ds in "${test_ref[@]}"; do
            if [ "$train_ds" = "$test_ds" ] && ! $INCLUDE_SELF; then
                continue
            fi
            pairs_ref+=("${train_ds}:${test_ds}")
        done
    done
}

# Pairs from --pairs, the train and test lists, --datasets, or every sample
declare -a PAIRS_TO_SUBMIT=()

if [ -n "$EXPLICIT_PAIRS" ]; then
    split_csv "$EXPLICIT_PAIRS" PAIRS_TO_SUBMIT
elif [ -n "$TRAIN_DATASETS" ] || [ -n "$TEST_DATASETS" ]; then
    if [ -z "$TRAIN_DATASETS" ] || [ -z "$TEST_DATASETS" ]; then
        echo "ERROR: --train-datasets and --test-datasets must be used together." >&2
        exit 1
    fi
    split_csv "$TRAIN_DATASETS" TRAIN_LIST
    split_csv "$TEST_DATASETS" TEST_LIST
    build_pairs_from_train_test TRAIN_LIST TEST_LIST PAIRS_TO_SUBMIT
elif [ -n "$SPECIFIC_DATASETS" ]; then
    split_csv "$SPECIFIC_DATASETS" DATASET_LIST
    build_pairs_from_datasets DATASET_LIST PAIRS_TO_SUBMIT
else
    collect_all_datasets DATASET_LIST
    if [ ${#DATASET_LIST[@]} -eq 0 ]; then
        echo "ERROR: No config.R files found under $CONFIGS_DIR/*/config.R" >&2
        exit 1
    fi
    build_pairs_from_datasets DATASET_LIST PAIRS_TO_SUBMIT
fi

# Stop if no pair is left
if [ ${#PAIRS_TO_SUBMIT[@]} -eq 0 ]; then
    echo "ERROR: No dataset pairs were resolved." >&2
    exit 1
fi

# Requested models, mapped to linear or nn
MODELS_NORM=()
split_csv "$MODELS" MODEL_ITEMS
for model in "${MODEL_ITEMS[@]}"; do
    MODELS_NORM+=("$(normalize_model "$model")")
done

# Normalize the mode, gene set and feature arm
MODEL_MODE=$(normalize_mode "$MODEL_MODE")
GENE_SET=$(normalize_gene_set "$GENE_SET")
FEATURE_ARM=$(normalize_feature_arm "$FEATURE_ARM")

# Path-safe run label and the species-mismatch flag passed to the runner
RUN_LABEL_SAFE="$(path_safe_label "$RUN_LABEL")"
ALLOW_SPECIES_MISMATCH_VALUE="false"
if $ALLOW_SPECIES_MISMATCH; then
    ALLOW_SPECIES_MISMATCH_VALUE="true"
fi

# Account and partition from the Slurm environment, else the settings
ACCOUNT_VALUE="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-${ACCOUNT:-}}}"
PARTITION_VALUE="${SLURM_PARTITION:-${SBATCH_PARTITION:-${PARTITION:-}}}"

# Print the plan
echo ""
echo "╔══════════════════════════════════════════════════════════════╗"
echo "║       scMultiPreDICT - Cross-Dataset Submission             ║"
echo "║                    ATAC-only Pipeline                       ║"
echo "╚══════════════════════════════════════════════════════════════╝"
echo ""
echo "  Combined runner: $CROSS_SLURM_RUNNER"
echo "  Settings:        $SETTINGS_FILE"
echo "  Configs dir:     $CONFIGS_DIR"
echo "  Partition:       ${PARTITION_VALUE:-<cluster default>}"
echo "  Log dir:         $LOG_BASE_DIR"
echo "  Feature arm:     $FEATURE_ARM"
echo "  Model mode:      $MODEL_MODE"
echo "  Gene set:        $GENE_SET"
echo "  Models:          ${MODELS_NORM[*]}"
echo "  Pairs:           ${#PAIRS_TO_SUBMIT[@]}"
if $DRY_RUN; then
    echo "  Mode:            DRY RUN"
else
    echo "  Mode:            LIVE SUBMISSION"
fi
echo ""

TOTAL_JOBS=0

# One job per pair and model
for pair in "${PAIRS_TO_SUBMIT[@]}"; do
    # Stop if a pair is not train:test
    if [[ "$pair" != *:* ]]; then
        echo "ERROR: Invalid pair '$pair'. Expected train:test" >&2
        exit 1
    fi

    # Sample names and configs of the pair
    train_dataset="${pair%%:*}"
    test_dataset="${pair##*:}"
    train_config="$(config_for_dataset "$train_dataset")"
    test_config="$(config_for_dataset "$test_dataset")"

    # Output paths of both samples
    load_config_meta "$train_dataset"
    load_config_meta "$test_dataset"

    # Feature arm: the option, or the training sample's config arm
    feature_arm_label="$FEATURE_ARM"
    if [ "$feature_arm_label" = "config" ] || [ -z "$feature_arm_label" ]; then
        feature_arm_label="${META_CONFIG_FEATURE_ARM[$train_dataset]}"
    fi

    # Feature folders of the arm for both samples
    train_feature_dir="$(resolve_atac_feature_dir "${META_FEATURE_DIR[$train_dataset]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$train_dataset]}")"
    test_feature_dir="$(resolve_atac_feature_dir "${META_FEATURE_DIR[$test_dataset]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$test_dataset]}")"

    # Job label of the pair
    pair_label="$(path_safe_label "${train_dataset}_to_${test_dataset}")"
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    echo "  Pair:        ${train_dataset} -> ${test_dataset}"
    echo "  Train:       $train_config"
    echo "  Test:        $test_config"
    echo "  Feature arm: $feature_arm_label"

    # Skip the pair if a feature folder is missing
    if [ ! -d "$train_feature_dir" ]; then
        echo "ERROR: train feature dir not found: $train_feature_dir" >&2
        echo ""
        continue
    fi
    if [ ! -d "$test_feature_dir" ]; then
        echo "ERROR: test feature dir not found: $test_feature_dir" >&2
        echo ""
        continue
    fi

    for model in "${MODELS_NORM[@]}"; do
        # Resources and environment of this model; stop if any is unset
        cpus="$(get_model_cpus "$model")"
        mem="$(get_model_mem "$model")"
        time_limit="$(get_model_time "$model")"
        conda_env="$(get_model_conda_env "$model")"

        if [ -z "$cpus" ] || [ -z "$mem" ] || [ -z "$time_limit" ] || [ -z "$conda_env" ]; then
            echo "ERROR: Missing resource/environment settings for ATAC-only cross model '$model'." >&2
            exit 1
        fi

        # Model family folder and saved model folder of the training sample for this model and arm
        model_family="LINEAR_AND_TREE_BASED"
        train_model_dir="$(resolve_atac_model_dir "${META_LINEAR_MODEL_DIR[$train_dataset]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$train_dataset]}")"
        if [ "$model" = "nn" ]; then
            model_family="NEURAL_NETWORKS"
            train_model_dir="$(resolve_atac_model_dir "${META_NN_MODEL_DIR[$train_dataset]}" "$feature_arm_label" "${META_CONFIG_FEATURE_ARM[$train_dataset]}")"
        fi

        # Pretrained mode needs the saved models
        if [ "$MODEL_MODE" != "refit" ] && [ ! -d "$train_model_dir" ]; then
            echo "ERROR: train model dir not found for ATAC-only $model: $train_model_dir" >&2
            continue
        fi

        # Output folder under the training sample's results, with the run label and mode
        output_dir="${META_BASE_RESULTS_DIR[$train_dataset]}/models/CROSS_DATASET/${model_family}/${pair_label}/${META_DIMRED_SUFFIX[$train_dataset]}/${feature_arm_label}"
        if [ -n "$RUN_LABEL_SAFE" ]; then
            output_dir="${output_dir}/${RUN_LABEL_SAFE}"
        fi
        output_dir="${output_dir}/mode_${MODEL_MODE}"

        # Log folder of the pair, arm and model, with the run label and mode when set
        log_dir="${LOG_BASE_DIR}/cross_dataset_atac_only/${pair_label}/${feature_arm_label}/${model}"
        if [ -n "$RUN_LABEL_SAFE" ]; then
            log_dir="${log_dir}/${RUN_LABEL_SAFE}"
        fi
        if [ "$MODEL_MODE" != "refit" ]; then
            log_dir="${log_dir}/mode_${MODEL_MODE}"
        fi
        mkdir -p "$log_dir"

        # Variables the runner reads, passed through --export
        env_args=(
            "TRAIN_CONFIG_PATH=$train_config"
            "TEST_CONFIG_PATH=$test_config"
            "PIPELINE_DIR=$COMBINED_DIR"
            "CONDA_ENV_NAME=$conda_env"
            "MODEL_TYPE=$model"
            "FEATURE_ARM=$feature_arm_label"
            "GENE_SET=$GENE_SET"
            "EXTERNAL_SPLITS=$EXTERNAL_SPLITS"
            "MIN_COMMON_FEATURES=$MIN_COMMON_FEATURES"
            "MODEL_MODE_OPTION=$MODEL_MODE"
            "RUN_LABEL=$RUN_LABEL_SAFE"
            "TRAIN_FEATURE_DIR=$train_feature_dir"
            "TEST_FEATURE_DIR=$test_feature_dir"
            "TRAIN_MODEL_DIR=$train_model_dir"
            "CROSS_OUTPUT_DIR=$output_dir"
            "ALLOW_SPECIES_MISMATCH=$ALLOW_SPECIES_MISMATCH_VALUE"
        )

        # Optional gene cap and TensorFlow environment
        if [ -n "$MAX_GENES" ]; then
            env_args+=("MAX_GENES=$MAX_GENES")
        fi
        if [ -n "$NN_TF_CONDA_ENV" ]; then
            env_args+=("NN_TF_CONDA_ENV=$NN_TF_CONDA_ENV")
        fi

        # Join the variables into one --export value
        export_arg="ALL"
        for kv in "${env_args[@]}"; do
            export_arg+=",${kv}"
        done

        # sbatch command, with partition, account and dependency when set
        sbatch_cmd=(
            sbatch
            --job-name "cross_atac_${model}_${pair_label}"
            --output "${log_dir}/${model}_%j.log"
            --error "${log_dir}/${model}_%j.err"
            --cpus-per-task "$cpus"
            --mem "$mem"
            --time "$time_limit"
        )

        if [ -n "$PARTITION_VALUE" ]; then
            sbatch_cmd+=(--partition "$PARTITION_VALUE")
        fi
        if [ -n "$ACCOUNT_VALUE" ]; then
            sbatch_cmd+=(--account "$ACCOUNT_VALUE")
        fi
        if [ -n "$DEPENDENCY" ]; then
            sbatch_cmd+=(--dependency "$DEPENDENCY")
        fi

        sbatch_cmd+=(--export "$export_arg")
        sbatch_cmd+=("$CROSS_SLURM_RUNNER")

        # Print the output, feature and log folders
        printf "    -> %-6s output: %s\n" "$model" "$output_dir"
        printf "       Train features: %s\n" "$train_feature_dir"
        printf "       Test features:  %s\n" "$test_feature_dir"
        printf "       Logs: %s\n" "$log_dir"

        # Print the command on a dry run, else submit
        if $DRY_RUN; then
            printf '       Command:'
            printf ' %q' "${sbatch_cmd[@]}"
            echo
        else
            "${sbatch_cmd[@]}"
        fi

        TOTAL_JOBS=$((TOTAL_JOBS + 1))
    done
    echo ""
done

echo "Submitted/previewed $TOTAL_JOBS ATAC-only cross-dataset job(s)."
