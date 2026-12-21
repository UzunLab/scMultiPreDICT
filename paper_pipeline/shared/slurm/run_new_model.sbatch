#!/bin/bash
# Generic runner for XGBoost, export, MLP, ResNet and PyTorch aggregation jobs.
# Submit through submit_new_models.sh rather than calling this file directly.

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Stop if a required variable from submit_new_models.sh is missing
for var in CONFIG_PATH PIPELINE_DIR ARM MODEL_NAME CONDA_ENV_R; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: Required environment variable $var is not set."
        exit 1
    fi
done

# Repository root
REPO_DIR="$(cd "${PIPELINE_DIR}/.." && pwd)"

# Load conda's shell setup from the first install found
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
    echo "ERROR: Cannot find conda initialization script."
    exit 1
fi

# Activate the R environment and use its R library, plus EXTRA_R_LIBS when set
activate_r_environment() {
    deactivate_python_virtualenv
    conda activate "$CONDA_ENV_R"
    local conda_r_library="$CONDA_PREFIX/lib/R/library"
    local r_library_path="$conda_r_library"
    if [ -n "${EXTRA_R_LIBS:-}" ]; then
        r_library_path="${EXTRA_R_LIBS}:${conda_r_library}"
    fi
    export R_LIBS="$r_library_path"
    export R_LIBS_USER="$r_library_path"
    export R_LIBS_SITE=""
}

deactivate_python_virtualenv() {
    # Some terminals/IDEs auto-activate a repo-local .venv and export
    # VIRTUAL_ENV into submitted jobs. If left in place, that venv can override
    # the conda Python requested by CONDA_ENV_PYTHON. Clean it before every
    # explicit conda activation.
    if declare -F deactivate >/dev/null 2>&1; then
        deactivate >/dev/null 2>&1 || true
    fi
    if [ -n "${VIRTUAL_ENV:-}" ]; then
        PATH="${PATH//${VIRTUAL_ENV}\/bin:/}"
        PATH="${PATH//:${VIRTUAL_ENV}\/bin/}"
        PATH="${PATH//${VIRTUAL_ENV}\/bin/}"
        unset VIRTUAL_ENV
        export PATH
    fi
    unset PYTHONHOME
    hash -r 2>/dev/null || true
}

# Print the job details
echo "============================================"
echo "scMultiPreDICT - Mandatory New Model"
echo "============================================"
echo "Job ID:       ${SLURM_JOB_ID:-local}"
echo "Arm:          $ARM"
echo "Model:        $MODEL_NAME"
echo "Config:       $CONFIG_PATH"
echo "Pipeline dir: $PIPELINE_DIR"
echo "Start time:   $(date)"
echo "============================================"

# Config read by the R step scripts
export SCMULTIPREDICT_CONFIG="$CONFIG_PATH"

# Run the requested model
case "$MODEL_NAME" in
    xgboost)
        # XGBoost: check the package, then train
        activate_r_environment
        Rscript -e 'if (!requireNamespace("xgboost", quietly = TRUE)) stop("R package xgboost is not installed")'
        Rscript "$PIPELINE_DIR/R/10_xgboost_model.R"
        ;;
    export)
        # Export the features for the PyTorch models
        activate_r_environment
        Rscript "$PIPELINE_DIR/R/11_export_features_for_pytorch.R"
        ;;
    mlp|resnet)
        # MLP or ResNet: stop if the Python environment or model label is missing
        for var in CONDA_ENV_PYTHON MODEL_PARAM_LABEL; do
            if [ -z "${!var:-}" ]; then
                echo "ERROR: Required environment variable $var is not set for $MODEL_NAME."
                exit 1
            fi
        done

        # Temporary table of gene set, input folder, output folder and sample name, removed on exit
        manifest_file="$(mktemp "${SLURM_TMPDIR:-/tmp}/scmultipredict_${MODEL_NAME}_XXXXXX.tsv")"
        trap 'rm -f "$manifest_file"' EXIT

        # Write that table with R
        activate_r_environment
        Rscript "$REPO_DIR/shared/R/resolve_pytorch_paths.R" \
            --config "$CONFIG_PATH" \
            --arm "$ARM" \
            --model "$MODEL_NAME" \
            --param-label "$MODEL_PARAM_LABEL" \
            --output "$manifest_file"

        # Switch to the Python environment
        deactivate_python_virtualenv
        conda activate "$CONDA_ENV_PYTHON"
        unset R_LIBS R_LIBS_USER R_LIBS_SITE
        export PYTHONUNBUFFERED=1

        # Print the PyTorch version and GPU status; stop if a GPU was requested and none is available
        python -c 'import numpy, pandas, scipy, torch; print("PyTorch:", torch.__version__, "CUDA:", torch.cuda.is_available())'
        if [ "${MODEL_REQUIRE_GPU:-true}" = "true" ]; then
            python -c 'import torch; assert torch.cuda.is_available(), "A GPU was requested but CUDA is unavailable"'
        fi

        # Model script of this arm
        model_script="$PIPELINE_DIR/python/${MODEL_NAME}_model.py"
        if [ ! -f "$model_script" ]; then
            echo "ERROR: Model script not found: $model_script"
            exit 1
        fi

        # Extra model options from MODEL_ARGS
        model_args=()
        if [ -n "${MODEL_ARGS:-}" ]; then
            read -r -a model_args <<< "$MODEL_ARGS"
        fi

        # Gene chunks: need a chunk index, no --genes in MODEL_ARGS, and skip the per-chunk aggregation
        chunks="${MODEL_GENE_CHUNKS:-1}"
        chunk_index="${MODEL_GENE_CHUNK_INDEX:-}"
        if [ "$chunks" -gt 1 ]; then
            if [ -z "$chunk_index" ]; then
                echo "ERROR: MODEL_GENE_CHUNK_INDEX is required when MODEL_GENE_CHUNKS > 1."
                exit 1
            fi
            for arg in "${model_args[@]}"; do
                if [ "$arg" = "--genes" ]; then
                    echo "ERROR: Do not pass --genes in MODEL_ARGS when using chunked submission."
                    exit 1
                fi
            done
            model_args+=(--skip-aggregate)
        fi

        # Train the model once per gene set in the table
        processed_sets=0
        while IFS=$'	' read -r gene_set input_dir output_dir sample_name; do
            [ -n "$gene_set" ] || continue
            echo
            echo "Running $MODEL_NAME for gene set $gene_set"
            echo "Input:  $input_dir"
            echo "Output: $output_dir"

            # Genes of this chunk; skip the gene set if the chunk is empty
            chunk_args=()
            if [ "$chunks" -gt 1 ]; then
                gene_csv=$(python "$REPO_DIR/shared/python/select_gene_chunk.py" \
                    --input-dir "$input_dir" \
                    --chunk-index "$chunk_index" \
                    --chunks "$chunks")
                if [ -z "$gene_csv" ]; then
                    echo "No genes assigned to chunk ${chunk_index}/${chunks}; skipping $gene_set."
                    continue
                fi
                echo "Chunk: ${chunk_index}/${chunks}"
                echo "Genes: $gene_csv"
                chunk_args=(--genes "$gene_csv")
            fi

            python "$model_script" \
                --input-dir "$input_dir" \
                --output-dir "$output_dir" \
                --sample-name "$sample_name" \
                --gene-set "$gene_set" \
                "${model_args[@]}" \
                "${chunk_args[@]}"
            processed_sets=$((processed_sets + 1))
        done < "$manifest_file"

        # Stop if no gene set was run
        if [ "$processed_sets" -eq 0 ]; then
            echo "ERROR: No gene sets were resolved for $MODEL_NAME."
            exit 1
        fi
        ;;
    pytorch_aggregate)
        # PyTorch aggregation: stop if a required variable is missing or the source model is not mlp or resnet
        for var in CONDA_ENV_PYTHON MODEL_AGGREGATE_SOURCE MODEL_PARAM_LABEL; do
            if [ -z "${!var:-}" ]; then
                echo "ERROR: Required environment variable $var is not set for PyTorch aggregation."
                exit 1
            fi
        done
        case "$MODEL_AGGREGATE_SOURCE" in
            mlp|resnet) ;;
            *) echo "ERROR: MODEL_AGGREGATE_SOURCE must be mlp or resnet."; exit 1 ;;
        esac

        # Temporary table of gene sets and folders, written with R, removed on exit
        manifest_file="$(mktemp "${SLURM_TMPDIR:-/tmp}/scmultipredict_${MODEL_NAME}_XXXXXX.tsv")"
        trap 'rm -f "$manifest_file"' EXIT

        activate_r_environment
        Rscript "$REPO_DIR/shared/R/resolve_pytorch_paths.R" \
            --config "$CONFIG_PATH" \
            --arm "$ARM" \
            --model "$MODEL_AGGREGATE_SOURCE" \
            --param-label "$MODEL_PARAM_LABEL" \
            --output "$manifest_file"

        # Switch to the Python environment
        deactivate_python_virtualenv
        conda activate "$CONDA_ENV_PYTHON"
        unset R_LIBS R_LIBS_USER R_LIBS_SITE
        export PYTHONUNBUFFERED=1
        python -c 'import pandas; print("pandas:", pandas.__version__)'

        # Aggregate the per-gene results once per gene set in the table
        processed_sets=0
        while IFS=$'	' read -r gene_set input_dir output_dir sample_name; do
            [ -n "$gene_set" ] || continue
            echo
            echo "Aggregating $MODEL_AGGREGATE_SOURCE for gene set $gene_set"
            echo "Input:  $input_dir"
            echo "Output: $output_dir"
            python "$REPO_DIR/shared/python/aggregate_pytorch_model_results.py" \
                --input-dir "$input_dir" \
                --output-dir "$output_dir" \
                --model "$MODEL_AGGREGATE_SOURCE" \
                --gene-set "$gene_set" \
                --sample-name "$sample_name"
            processed_sets=$((processed_sets + 1))
        done < "$manifest_file"

        # Stop if no gene set was aggregated
        if [ "$processed_sets" -eq 0 ]; then
            echo "ERROR: No gene sets were resolved for PyTorch aggregation."
            exit 1
        fi
        ;;
    *)
        echo "ERROR: Unsupported MODEL_NAME: $MODEL_NAME"
        exit 1
        ;;
esac

echo
echo "$MODEL_NAME completed successfully at $(date)"
