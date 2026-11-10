#!/bin/bash
#SBATCH --array=3,7,26,38,43,48,55,61,72,73,84,91,96,99,100
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/simulations/results/figure4_ash_completion/logs/simulation-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --mem=36GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=figure4-ash

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
out_dir="$repo_dir/inst/manuscript/simulations/results/figure4_ash_completion"
mkdir -p "$out_dir/logs"
cd "$repo_dir"

echo "Job ${SLURM_JOB_ID} task ${SLURM_ARRAY_TASK_ID} started on $(hostname -s) at $(date)"
Rscript inst/manuscript/simulations/figure4/ash_completion_worker.R \
  "$SLURM_ARRAY_TASK_ID" "$out_dir"
echo "Job ${SLURM_JOB_ID} task ${SLURM_ARRAY_TASK_ID} finished at $(date)"
