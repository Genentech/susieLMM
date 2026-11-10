#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/simulations/results/figure2/logs/aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=01:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=figure2-agg

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
cd "$repo_dir"
Rscript inst/manuscript/simulations/figure2/aggregate.R
Rscript inst/manuscript/simulations/fig2.R
