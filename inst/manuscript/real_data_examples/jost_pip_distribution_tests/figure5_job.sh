#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=jost-figure5
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-figure5-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
export JOST_PIP_TEST_SCRIPT_DIR="$repo_dir/inst/manuscript/real_data_examples/jost_pip_distribution_tests"
script_copy=$(mktemp "/cv/scratch/u/chub9/jost-figure5-${SLURM_JOB_ID}-XXXXXX.R")
cp "$JOST_PIP_TEST_SCRIPT_DIR/figure5.R" "$script_copy"
Rscript "$script_copy"
gs -q -dSAFER -dBATCH -dNOPAUSE -sDEVICE=nullpage "$repo_dir/inst/manuscript/figures/Figure5.pdf"
