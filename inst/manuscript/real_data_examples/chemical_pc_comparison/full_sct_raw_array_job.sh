#!/bin/bash
#SBATCH --array=1-752%100
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/full-sct-fit-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=36GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-full-raw

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
data_path="$result_root/full_sct_raw/processed_data.rds"
output_dir="$result_root/full_sct_raw/results"

mkdir -p "$output_dir"
test -s "$data_path"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/full_sct_raw_worker.R" \
  "$SLURM_ARRAY_TASK_ID" \
  "$data_path" \
  "$output_dir"
