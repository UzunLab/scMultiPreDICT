#!/bin/bash
# Runs the Nextflow head job as a Slurm job; the pipeline's steps are submitted as their own jobs (-profile slurm).
# Usage: sbatch run_nextflow.sbatch <nextflow arguments>
#   e.g. sbatch run_nextflow.sbatch -profile slurm,conda --input samplesheet.csv -resume
# Nextflow and Java come from the conda environment named in NXF_CONDA_ENV (default: nextflow), e.g.
#   NXF_CONDA_ENV=my_nf_env sbatch run_nextflow.sbatch ...
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH --job-name=scmp_nf
#SBATCH --output=scmp_nextflow_%j.log

set -e
# Conda's shell functions, then the Nextflow environment
eval "$(conda shell.bash hook)"
conda activate "${NXF_CONDA_ENV:-nextflow}"
# Personal and site R libraries are not used while Nextflow builds the conda environment
export R_LIBS_USER=NULL R_LIBS_SITE=NULL
export NXF_OPTS="-Xms1g -Xmx4g"
# Pipeline folder: where this script was submitted from (Slurm runs a copy of it elsewhere)
PIPELINE_DIR=$(dirname "$(scontrol show job "$SLURM_JOB_ID" | awk -F= '/ Command=/{print $2}' | awk '{print $1}')")
nextflow run "$PIPELINE_DIR/main.nf" "$@"
