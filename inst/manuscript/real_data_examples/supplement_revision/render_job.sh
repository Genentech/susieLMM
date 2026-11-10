#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --job-name=supp-figures
#SBATCH --output=/cv/scratch/u/chub9/susielmm/supplement_revision_20260929/render-%j.log
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
Rscript "$repo_dir/inst/manuscript/real_data_examples/supplement_revision/render.R" \
  "$repo_dir" /cv/scratch/u/chub9/susielmm/supplement_revision_20260929/summary
