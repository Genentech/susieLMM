#!/bin/bash
#SBATCH --array=1-7
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_susier0166_check/delta-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=36GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-delta

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_CHECK_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check}
output_dir="$result_root/delta_sensitivity"
mkdir -p "$output_dir"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_susier0166_check/worker_delta_sensitivity.R" \
  "$SLURM_ARRAY_TASK_ID" \
  "$result_root/data/processed_data.rds" \
  "$result_root/results" \
  "$output_dir"
