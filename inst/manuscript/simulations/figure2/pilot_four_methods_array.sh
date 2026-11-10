#!/bin/bash
#SBATCH --array=1-10
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/simulations/results/figure2_four_method_pilot/logs/simulation-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=36GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=fig2-4method-pilot

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

output_dir="$repo_dir/inst/manuscript/simulations/results/figure2_four_method_pilot"
mkdir -p "$output_dir"
cd "$repo_dir"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export FIGURE2_METHODS=susie,inf,ash,lmm

echo "Job ${SLURM_JOB_ID} task ${SLURM_ARRAY_TASK_ID} started on $(hostname -s) at $(date)"
Rscript inst/manuscript/simulations/figure2/worker.R \
  "$SLURM_ARRAY_TASK_ID" \
  "$output_dir"
echo "Job ${SLURM_JOB_ID} task ${SLURM_ARRAY_TASK_ID} finished at $(date)"
