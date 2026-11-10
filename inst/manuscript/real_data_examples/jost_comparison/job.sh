#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --job-name=jost-compare
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-compare-%A_%a.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS="${JOST_BLAS_THREADS:-1}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
export JOST_COMPARISON_ROOT="${JOST_COMPARISON_ROOT:-/cv/scratch/u/chub9/susielmm/jost_comparison}"
export R_LIBS_USER="/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/official/Rlib:/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib:${R_LIBS_USER:-}"
script="$1"
shift
Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_comparison/$script" "$@"
