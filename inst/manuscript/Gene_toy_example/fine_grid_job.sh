#!/bin/bash
#SBATCH --account=aibt
#SBATCH --qos=aibt
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --job-name=network-fine-grid
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
stage="$1"
run="$2"
if [[ "$stage" == worker ]]; then
  Rscript "$run/code/perturb_worker.R" "$run" "$SLURM_ARRAY_TASK_ID" 1000
else
  Rscript "$run/code/fine_grid.R" "$stage" "$run" "$3"
fi
