#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --job-name=jost-pip-tests
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-pip-tests-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=8
export MKL_NUM_THREADS=8
export TZ=UTC
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
# Snapshot the entry script so a later edit cannot affect a running analysis.
script_copy=$(mktemp "/cv/scratch/u/chub9/jost-pip-tests-${SLURM_JOB_ID}-XXXXXX.R")
cp "$repo_dir/inst/manuscript/real_data_examples/jost_pip_distribution_tests/analyze.R" "$script_copy"
# Pass the stable source directory separately, since the snapshot lives in scratch.
export JOST_PIP_TEST_SCRIPT_DIR="$repo_dir/inst/manuscript/real_data_examples/jost_pip_distribution_tests"
Rscript "$script_copy"
