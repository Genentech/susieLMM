#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --job-name=Sigma-misspec-plot
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run_dir=${MISSPEC_RUN_DIR:-/cv/scratch/u/chub9/susielmm/covariance_misspecification_20261019}
Rscript "$run_dir/code/aggregate.R"
Rscript "$run_dir/code/plot.R" "$run_dir/summary.csv" "$run_dir/figures"
touch "$run_dir/COMPLETE"
