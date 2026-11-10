#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --job-name=fig6-covariance-fit
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/covariance-fit-%A_%a.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
task_script=$(mktemp --suffix=.R)
trap 'rm -f "$task_script"' EXIT
cp /cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/covariance_worker.R "$task_script"
Rscript "$task_script" \
  /cv/scratch/u/chub9/susielmm/figure6_revision_20260911 "$FIG6_COVARIANCE_MODE" "$SLURM_ARRAY_TASK_ID"
