#!/bin/bash
#SBATCH --account=aibt
#SBATCH --qos=aibt
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --job-name=network-perturb
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
stage="$1"
run_dir="$2"
shift 2
case "$stage" in
  prepare) Rscript "$run_dir/code/perturb_prepare.R" "$run_dir" "$@" ;;
  worker) Rscript "$run_dir/code/perturb_worker.R" "$run_dir" "$SLURM_ARRAY_TASK_ID" "$@" ;;
  aggregate)
    Rscript "$run_dir/code/perturb_aggregate.R" "$run_dir"
    Rscript "$run_dir/code/perturb_review.R" "$run_dir"
    ;;
  render)
    Rscript "$run_dir/code/perturb_aggregate.R" "$run_dir" --plot-only
    Rscript "$run_dir/code/perturb_review.R" "$run_dir"
    ;;
  *) echo "Unknown stage: $stage" >&2; exit 1 ;;
esac
