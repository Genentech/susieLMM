#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-3k-positive-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=24:00:00
#SBATCH --partition=defq
#SBATCH --job-name=jost-3k-pos
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit_3k_k5}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
output_dir="${JOST_POSITIVE_OUTPUT_DIR:-$analysis_root/positive_output}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/positive_worker.R" \
  "$SLURM_ARRAY_TASK_ID" "$asset_dir" "$output_dir"
