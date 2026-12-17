#!/bin/bash
# ============================================================================
# SHAP Submission - Combined (RNA+ATAC)
# ============================================================================
#
# Submits one Slurm array task per gene for SHAP feature importance.
#
# Usage:
#   ./submit_shap.sh --datasets E7.5_rep2 --gene-set HVG --backend random_forest
#   ./submit_shap.sh --datasets E7.5_rep2 --gene-set HVG --backend deepnn --aggregate
#   ./submit_shap.sh --config /path/config.R --genes Sox2,Larp1b --backend random_forest
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script and the default settings file (SCMULTIPREDICT_SETTINGS overrides it)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$SCRIPT_DIR"
DEFAULT_SETTINGS_FILE="${PIPELINE_DIR}/submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"

# Defaults of the options
DRY_RUN=false
SPECIFIC_DATASETS=""
CONFIG_PATH_SINGLE=""
GENE_SET="HVG"
BACKEND="random_forest"
FEATURE_ARM=""
GENES_CSV=""
GENE_FILE=""
AGGREGATE=false
PLOT_ONLY=false
RF_RETRAIN_IF_MISSING="FALSE"
SHAP_BACKGROUND_ARG=""
SHAP_MAX_TEST_CELLS_ARG=""
SHAP_NSAMPLES_ARG=""
SHAP_TOP_N_ARG=""
ARRAY_CONCURRENCY=""

# Print the usage
usage() {
    cat << 'USAGE'
SHAP Submission - Combined (RNA+ATAC)

Options:
  --dry-run                         Preview without submitting jobs
  --datasets d1,d2                  Dataset names under CONFIGS_DIR
  --config PATH                     Submit one explicit config.R
  --gene-set LABEL                  Target set to run (default: HVG), e.g. Cancer_targets
  --backend random_forest|deepnn    SHAP backend (default: random_forest)
  --feature-arm LABEL               ATAC feature arm, e.g. bins_500bp_genomewide
  --genes g1,g2                     Run only these genes instead of all genes
  --gene-file PATH                  Run genes listed in a file, one per line
  --rf-retrain-if-missing TRUE|FALSE
                                    For RF, retrain only this gene if RF was not saved
  --background N                    Override SHAP background clusters
  --max-test-cells N                Override max explained test cells
  --nsamples VALUE                  Override SHAP nsamples
  --top-n N                         Override top-N plot features
  --array-concurrency N             Slurm array throttle, e.g. 10
  --aggregate                       Submit aggregation job after each array
  --plot-only                       Redraw per-gene plots from saved SHAP values
  --settings PATH                   Use a submit_settings.sh outside the repo
  --help                            Show this help

Examples:
  ./submit_shap.sh --datasets E7.5_rep2 --gene-set HVG --backend random_forest --rf-retrain-if-missing TRUE --aggregate
  ./submit_shap.sh --datasets E7.5_rep2 --gene-set HVG --backend deepnn --array-concurrency 5
  ./submit_shap.sh --datasets E7.5_rep2 --gene-set HVG --backend random_forest --plot-only --aggregate
USAGE
}

# Read each option and its value
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run)
            DRY_RUN=true; shift ;;
        --datasets)
            SPECIFIC_DATASETS="$2"; shift 2 ;;
        --config)
            CONFIG_PATH_SINGLE="$2"; shift 2 ;;
        --gene-set|--geneset)
            GENE_SET="$2"; shift 2 ;;
        --backend|--model)
            BACKEND="$2"; shift 2 ;;
        --feature-arm|--feature-approach|--atac-feature-arm)
            FEATURE_ARM="$2"; shift 2 ;;
        --genes)
            GENES_CSV="$2"; shift 2 ;;
        --gene-file)
            GENE_FILE="$2"; shift 2 ;;
        --rf-retrain-if-missing)
            RF_RETRAIN_IF_MISSING="$2"; shift 2 ;;
        --background)
            SHAP_BACKGROUND_ARG="$2"; shift 2 ;;
        --max-test-cells)
            SHAP_MAX_TEST_CELLS_ARG="$2"; shift 2 ;;
        --nsamples)
            SHAP_NSAMPLES_ARG="$2"; shift 2 ;;
        --top-n)
            SHAP_TOP_N_ARG="$2"; shift 2 ;;
        --array-concurrency)
            ARRAY_CONCURRENCY="$2"; shift 2 ;;
        --aggregate)
            AGGREGATE=true; shift ;;
        --plot-only)
            PLOT_ONLY=true; shift ;;
        --settings)
            SETTINGS_FILE="$2"; shift 2 ;;
        --help|-h)
            usage; exit 0 ;;
        *)
            echo "Unknown option: $1"
            usage
            exit 1 ;;
    esac
done

# Load the settings file
if [ ! -f "$SETTINGS_FILE" ]; then
    echo "ERROR: Settings file not found: $SETTINGS_FILE"
    exit 1
fi
source "$SETTINGS_FILE"

# Resources of the SHAP and aggregation jobs; settings and options override the defaults
SHAP_CPUS="${SHAP_CPUS:-${STEP_6_CPUS:-4}}"
SHAP_MEM="${SHAP_MEM:-${STEP_6_MEM:-32G}}"
SHAP_TIME="${SHAP_TIME:-${STEP_6_TIME:-12:00:00}}"
SHAP_CONDA_ENV="${SHAP_CONDA_ENV:-$CONDA_ENV_R}"
SHAP_ARRAY_CONCURRENCY="${ARRAY_CONCURRENCY:-${SHAP_ARRAY_CONCURRENCY:-}}"
SHAP_AGG_CPUS="${SHAP_AGG_CPUS:-4}"
SHAP_AGG_MEM="${SHAP_AGG_MEM:-16G}"
SHAP_AGG_TIME="${SHAP_AGG_TIME:-02:00:00}"

# Smaller resources when only replotting
if $PLOT_ONLY; then
    SHAP_CPUS="${SHAP_REPLOT_CPUS:-2}"
    SHAP_MEM="${SHAP_REPLOT_MEM:-8G}"
    SHAP_TIME="${SHAP_REPLOT_TIME:-01:00:00}"
fi

# Activate conda to list the genes with R when no gene list was given
if [ -z "$GENES_CSV" ] && [ -z "$GENE_FILE" ]; then
    CONDA_FOUND=false
    for conda_init in "$HOME/miniconda3/etc/profile.d/conda.sh" \
                      "$HOME/anaconda3/etc/profile.d/conda.sh" \
                      "$HOME/miniforge3/etc/profile.d/conda.sh" \
                      "$HOME/mambaforge/etc/profile.d/conda.sh"; do
        if [ -f "$conda_init" ]; then
            source "$conda_init"
            CONDA_FOUND=true
            break
        fi
    done

    if ! $CONDA_FOUND; then
        echo "ERROR: Cannot find conda initialization script needed to list genes"
        exit 1
    fi

    conda activate "$SHAP_CONDA_ENV"
    export R_LIBS="$CONDA_PREFIX/lib/R/library"
    export R_LIBS_USER="$CONDA_PREFIX/lib/R/library"
    export R_LIBS_SITE=""
fi

# Collect the configs: one explicit config, the named samples, or every config under CONFIGS_DIR
CONFIG_FILES=()
if [ -n "$CONFIG_PATH_SINGLE" ]; then
    if [ ! -f "$CONFIG_PATH_SINGLE" ]; then
        echo "ERROR: Config not found: $CONFIG_PATH_SINGLE"
        exit 1
    fi
    CONFIG_FILES+=("$(realpath "$CONFIG_PATH_SINGLE")")
else
    if [ -z "${CONFIGS_DIR:-}" ]; then
        echo "ERROR: CONFIGS_DIR is not set in settings file: $SETTINGS_FILE"
        exit 1
    fi

    if [ -n "$SPECIFIC_DATASETS" ]; then
        IFS=',' read -ra DATASET_LIST <<< "$SPECIFIC_DATASETS"
        for ds in "${DATASET_LIST[@]}"; do
            cfg="${CONFIGS_DIR}/${ds}/config.R"
            if [ ! -f "$cfg" ]; then
                echo "ERROR: Config not found for dataset '${ds}': ${cfg}"
                exit 1
            fi
            CONFIG_FILES+=("$(realpath "$cfg")")
        done
    else
        shopt -s nullglob
        for cfg in "${CONFIGS_DIR}"/*/config.R; do
            CONFIG_FILES+=("$(realpath "$cfg")")
        done
        shopt -u nullglob
        if [ ${#CONFIG_FILES[@]} -eq 0 ]; then
            echo "ERROR: No config.R files found under $CONFIGS_DIR/*/config.R"
            exit 1
        fi
    fi
fi

# Print the plan
echo ""
echo "SHAP submission plan"
echo "  Pipeline dir:  $PIPELINE_DIR"
echo "  Settings:      $SETTINGS_FILE"
echo "  Partition:     $PARTITION"
echo "  Conda env:     $SHAP_CONDA_ENV"
echo "  Gene set:      $GENE_SET"
echo "  Backend:       $BACKEND"
if [ -n "$FEATURE_ARM" ]; then
    echo "  Feature arm:   $FEATURE_ARM"
fi
echo "  Resources:     $SHAP_CPUS CPUs, $SHAP_MEM, $SHAP_TIME"
if [ -n "$SHAP_ARRAY_CONCURRENCY" ]; then
    echo "  Array limit:   $SHAP_ARRAY_CONCURRENCY concurrent tasks"
fi
if $DRY_RUN; then
    echo "  Mode:          DRY RUN"
fi
if $PLOT_ONLY; then
    echo "  Action:        Replot saved SHAP outputs only"
fi
echo ""

# One SHAP array per config
for config_path in "${CONFIG_FILES[@]}"; do
    # Sample name, log folder and gene list file of this config
    dataset_name="$(basename "$(dirname "$config_path")")"
    log_suffix="shap_${BACKEND}_${GENE_SET}"
    if [ -n "$FEATURE_ARM" ] && [ "$FEATURE_ARM" != "peak_approach" ]; then
        log_suffix="${log_suffix}_${FEATURE_ARM}"
    fi
    dataset_log_dir="${LOG_BASE_DIR}/${dataset_name}/${log_suffix}"
    gene_list_file="${dataset_log_dir}/genes_${BACKEND}_${GENE_SET}.txt"
    mkdir -p "$dataset_log_dir"

    # Gene list from --genes, --gene-file, or the targets listed by 07_shap_feature_importance.R
    if [ -n "$GENES_CSV" ]; then
        printf '%s\n' "$GENES_CSV" | tr ',' '\n' | sed '/^[[:space:]]*$/d' > "$gene_list_file"
    elif [ -n "$GENE_FILE" ]; then
        if [ ! -f "$GENE_FILE" ]; then
            echo "ERROR: Gene file not found: $GENE_FILE"
            exit 1
        fi
        sed '/^[[:space:]]*$/d' "$GENE_FILE" > "$gene_list_file"
    else
        list_cmd=(
            Rscript "${PIPELINE_DIR}/R/07_shap_feature_importance.R"
            --config "$config_path"
            --gene-set "$GENE_SET"
            --backend "$BACKEND"
        )
        if [ -n "$FEATURE_ARM" ]; then
            list_cmd+=(--feature-arm "$FEATURE_ARM")
        fi
        list_cmd+=(--list-genes)
        "${list_cmd[@]}" > "$gene_list_file"
    fi

    # Stop if the gene list is empty
    n_genes="$(wc -l < "$gene_list_file" | tr -d '[:space:]')"
    if [ "$n_genes" -eq 0 ]; then
        echo "ERROR: No genes found for ${dataset_name} (${GENE_SET})"
        exit 1
    fi

    # One array task per gene, with an optional throttle
    array_spec="1-${n_genes}"
    if [ -n "$SHAP_ARRAY_CONCURRENCY" ]; then
        array_spec="${array_spec}%${SHAP_ARRAY_CONCURRENCY}"
    fi

    echo "Dataset: $dataset_name"
    echo "  Config:    $config_path"
    echo "  Gene list: $gene_list_file ($n_genes genes)"

    # Per-gene SHAP runner, or the replot runner with --plot-only
    runner_script="${PIPELINE_DIR}/slurm/run_shap.sbatch"
    job_prefix="shap"
    if $PLOT_ONLY; then
        runner_script="${PIPELINE_DIR}/slurm/run_shap_replot.sbatch"
        job_prefix="shap_replot"
    fi

    # sbatch options of the array
    sbatch_args=(
        --job-name="${job_prefix}_${BACKEND}_${GENE_SET}_${dataset_name}"
        -p "$PARTITION"
        -N 1
        --ntasks-per-node=1
        -c "$SHAP_CPUS"
        --mem="$SHAP_MEM"
        --time="$SHAP_TIME"
        --array="$array_spec"
        --output="${dataset_log_dir}/shap_%A_%a.log"
        --error="${dataset_log_dir}/shap_%A_%a.err"
        --export="ALL,CONFIG_PATH=${config_path},PIPELINE_DIR=${PIPELINE_DIR},CONDA_ENV_NAME=${SHAP_CONDA_ENV},GENE_LIST_FILE=${gene_list_file},GENE_SET=${GENE_SET},BACKEND=${BACKEND},SHAP_FEATURE_ARM=${FEATURE_ARM},RF_RETRAIN_IF_MISSING=${RF_RETRAIN_IF_MISSING},SHAP_BACKGROUND=${SHAP_BACKGROUND_ARG},SHAP_MAX_TEST_CELLS=${SHAP_MAX_TEST_CELLS_ARG},SHAP_NSAMPLES=${SHAP_NSAMPLES_ARG},SHAP_TOP_N=${SHAP_TOP_N_ARG}"
        "$runner_script"
    )

    # Print the command on a dry run, else submit and keep the job ID
    if $DRY_RUN; then
        echo "  [DRY RUN] sbatch ${sbatch_args[*]}"
        array_job_id="DRY_ARRAY"
    else
        job_output="$(sbatch "${sbatch_args[@]}" 2>&1)"
        array_job_id="$(echo "$job_output" | grep -oE '[0-9]+$')"
        echo "  SHAP array job: $array_job_id"
    fi

    # Optional aggregation job that waits for the array
    if $AGGREGATE; then
        agg_args=(
            --job-name="shap_agg_${BACKEND}_${GENE_SET}_${dataset_name}"
            -p "$PARTITION"
            -N 1
            --ntasks-per-node=1
            -c "$SHAP_AGG_CPUS"
            --mem="$SHAP_AGG_MEM"
            --time="$SHAP_AGG_TIME"
            --output="${dataset_log_dir}/aggregate_%j.log"
            --error="${dataset_log_dir}/aggregate_%j.err"
            --export="ALL,CONFIG_PATH=${config_path},PIPELINE_DIR=${PIPELINE_DIR},CONDA_ENV_NAME=${SHAP_CONDA_ENV},GENE_SET=${GENE_SET},BACKEND=${BACKEND},SHAP_FEATURE_ARM=${FEATURE_ARM},SHAP_TOP_N=${SHAP_TOP_N_ARG}"
            "${PIPELINE_DIR}/slurm/run_shap_aggregate.sbatch"
        )

        # Start only after every array task succeeds
        if [ "$array_job_id" != "DRY_ARRAY" ]; then
            agg_args=(--dependency="afterok:${array_job_id}" "${agg_args[@]}")
        fi

        # Print the command on a dry run, else submit
        if $DRY_RUN; then
            echo "  [DRY RUN] sbatch ${agg_args[*]}"
        else
            agg_output="$(sbatch "${agg_args[@]}" 2>&1)"
            agg_job_id="$(echo "$agg_output" | grep -oE '[0-9]+$')"
            echo "  Aggregate job:  $agg_job_id"
        fi
    fi

    echo ""
done
