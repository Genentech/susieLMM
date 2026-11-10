#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --job-name=jost-all-ntc
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-all-ntc-%A_%a.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
if [ "$1" = prepare.R ]; then
  python "$repo_dir/inst/manuscript/real_data_examples/jost_all_ntc_check/extract_historical.py"
fi
Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_all_ntc_check/$1"
