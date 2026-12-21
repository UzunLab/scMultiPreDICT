#!/bin/bash
# Submit the sensitivity analysis (k, predictor HVGs, TSS window) as throttled SLURM arrays.
# 4 whole tissues and 8 cell types, 100 targets each (target_genes/), TARGETS1000 configs,
# paper_pipeline folder. Run with SCMP_REPO set to the paper_pipeline folder.
# Usage: SCMP_REPO=<paper_pipeline folder> bash submit_sensitivity.sh [--dry-run]
#
# Arrays (each is one queue entry; %N = tasks running at once):
#   rnameta  RNA-only metacells for each k (needed by RNA-only and ATAC-only k runs)
#   rna      RNA-only k runs (steps 2-3) and HVG runs (steps 2-3)        after rnameta
#   comb     combined k runs (steps 3-5), HVG and window runs (steps 4-5)
#   atac     ATAC-only k runs (steps 1-3) and window runs (steps 2-3)    after rnameta
#   *_gpu    MLP + ResNet, task i after CPU task i (aftercorr)
# Default values (k20, 1000 HVGs, 250 kb) come from the main runs and are not repeated.

#   --only comb[,rna,...]  submit only these arrays (rnameta is added for rna/atac)
#   --tag NAME             separate run folder: run_<date>_NAME

# Stop on errors, unset variables and failed pipes; SCMP_REPO must be set
set -euo pipefail
: "${SCMP_REPO:?Set SCMP_REPO to the paper_pipeline folder}"
# Defaults: submit, all arrays, no tag
DRY_RUN=false
ONLY="rnameta,rna,comb,atac"
TAG=""
# Options
while [ $# -gt 0 ]; do
    case "$1" in
        --dry-run) DRY_RUN=true; shift ;;
        --only) ONLY="$2"; shift 2 ;;
        --tag) TAG="_$2"; shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done
# RNA-only and ATAC-only arrays need the RNA-only metacells (rnameta)
case ",$ONLY," in *,rna,*|*,atac,*) ONLY="rnameta,$ONLY" ;; esac

# Run folder named by date and tag; stop if it already has task lists
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$HERE/run_$(date +%Y-%m-%d)${TAG}"
if [ -e "$RUN_DIR/comb.tsv" ] && ! $DRY_RUN; then
    echo "Run folder already exists: $RUN_DIR (use --tag for a separate one)"; exit 1
fi
mkdir -p "$RUN_DIR/logs"

# Contexts and tested values of k, predictor HVGs and TSS window (kb)
DATASETS=(E7.5_rep2 PBMC_10K_D1_All BMMC_s4d1_All MOUSE_BRAIN_All E7.5_rep2_ExE_ectoderm E7.5_rep2_Mesenchyme PBMC_10K_D1_Tcells PBMC_10K_D1_Bcell BMMC_s4d1_NK BMMC_s4d1_Naive_CD20pos_B MOUSE_BRAIN_Neurons MOUSE_BRAIN_Microglia)
K_VALUES=(5 10 15 30 50)
HVG_VALUES=(500 1500 2000)
WINDOW_VALUES=(25 50 100 500 750 1000)

# Task lists: arm, dataset, override, steps, run_models
: > "$RUN_DIR/rnameta.tsv"; : > "$RUN_DIR/rna.tsv"; : > "$RUN_DIR/comb.tsv"; : > "$RUN_DIR/atac.tsv"
for ds in "${DATASETS[@]}"; do
    # k: RNA-only metacells, then the steps of each arm
    for k in "${K_VALUES[@]}"; do
        printf "rna_only\t%s\tSCMP_K_NEIGHBORS=%s\t1\tno\n" "$ds" "$k" >> "$RUN_DIR/rnameta.tsv"
        printf "rna_only\t%s\tSCMP_K_NEIGHBORS=%s\t2,3\tyes\n" "$ds" "$k" >> "$RUN_DIR/rna.tsv"
        printf "combined\t%s\tSCMP_K_NEIGHBORS=%s\t3,4,5\tyes\n" "$ds" "$k" >> "$RUN_DIR/comb.tsv"
        printf "atac_only\t%s\tSCMP_K_NEIGHBORS=%s\t1,2,3\tyes\n" "$ds" "$k" >> "$RUN_DIR/atac.tsv"
    done
    # Predictor HVGs: RNA-only and combined
    for h in "${HVG_VALUES[@]}"; do
        printf "rna_only\t%s\tSCMP_N_HVG_FEATURES=%s\t2,3\tyes\n" "$ds" "$h" >> "$RUN_DIR/rna.tsv"
        printf "combined\t%s\tSCMP_N_HVG_FEATURES=%s\t4,5\tyes\n" "$ds" "$h" >> "$RUN_DIR/comb.tsv"
    done
    # TSS window: combined and ATAC-only
    for w in "${WINDOW_VALUES[@]}"; do
        printf "combined\t%s\tSCMP_GENE_WINDOW_KB=%s\t4,5\tyes\n" "$ds" "$w" >> "$RUN_DIR/comb.tsv"
        printf "atac_only\t%s\tSCMP_GENE_WINDOW_KB=%s\t2,3\tyes\n" "$ds" "$w" >> "$RUN_DIR/atac.tsv"
    done
done

# name | cpus | mem | time | throttle | dependency key
declare -A CPUS=([rnameta]=16 [rna]=16 [comb]=16 [atac]=16)
declare -A MEM=([rnameta]=128G [rna]=200G [comb]=256G [atac]=200G)
declare -A TIME=([rnameta]=03:00:00 [rna]=12:00:00 [comb]=1-00:00:00 [atac]=1-00:00:00)
declare -A THROTTLE=([rnameta]=10 [rna]=6 [comb]=8 [atac]=6)
declare -A GPU_PART=([rna]=dense [comb]=dense [atac]=gpu)

submit() {  # name, extra sbatch args...
    local name=$1; shift
    # sbatch command with the array's job name
    local cmd=(sbatch --parsable --job-name="sens_${name}" "$@")
    # Dry run prints the command and returns a placeholder job id
    if $DRY_RUN; then echo "[DRY RUN] ${cmd[*]}" >&2; echo "DRY_${name}"; else "${cmd[@]}"; fi
}

# Job id of each array
declare -A JOB
# CPU arrays in order; skip arrays not in --only
for name in rnameta rna comb atac; do
    case ",$ONLY," in *",$name,"*) ;; *) continue ;; esac
    # Number of tasks
    n=$(wc -l < "$RUN_DIR/${name}.tsv")
    # RNA-only and ATAC-only arrays start after the metacell array
    dep=()
    if [ "$name" = rna ] || [ "$name" = atac ]; then dep=(--dependency="afterany:${JOB[rnameta]}"); fi
    # CPU array, throttled, one task per line of its task list
    JOB[$name]=$(submit "$name" -p compute -N 1 --ntasks-per-node=1 -c "${CPUS[$name]}" --mem="${MEM[$name]}" \
        --time="${TIME[$name]}" --array="1-${n}%${THROTTLE[$name]}" "${dep[@]}" \
        --output="$RUN_DIR/logs/${name}_%A_%a.log" --export="ALL,TASK_FILE=$RUN_DIR/${name}.tsv" \
        "$HERE/run_sensitivity_cpu.sbatch")
    echo "  ${name}: ${n} tasks, job ${JOB[$name]}"
    # GPU array for each array except the metacells; task i starts after CPU task i
    if [ "$name" != rnameta ]; then
        JOB[${name}_gpu]=$(submit "${name}_gpu" -p "${GPU_PART[$name]}" -N 1 --ntasks-per-node=1 -c 4 --mem=64G \
            --gres=gpu:1 --time=04:00:00 --array="1-${n}%4" --dependency="aftercorr:${JOB[$name]}" \
            --output="$RUN_DIR/logs/${name}_gpu_%A_%a.log" --export="ALL,TASK_FILE=$RUN_DIR/${name}.tsv" \
            "$HERE/run_sensitivity_gpu.sbatch")
        echo "  ${name}_gpu: ${n} tasks, job ${JOB[${name}_gpu]}"
    fi
done
echo "Task lists and logs: $RUN_DIR"
