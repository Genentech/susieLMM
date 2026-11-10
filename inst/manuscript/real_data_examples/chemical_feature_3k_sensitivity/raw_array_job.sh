#!/bin/bash
#SBATCH --array=1-752%80
#SBATCH --output=/cv/home/chub9/scripts/joblogs/chem-feature3k-fit-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=12:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-3k-raw

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}
analysis_root=${CHEM_3K_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity}
data_path="$analysis_root/data/processed_data_3k.rds"
output_dir="$analysis_root/results"

mkdir -p "$output_dir"
test -s "$data_path"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_feature_3k_sensitivity/raw_worker.R" \
  "$SLURM_ARRAY_TASK_ID" \
  "$data_path" \
  "$output_dir"
