#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/preprocessing-compare-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24GB
#SBATCH --time=01:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-sct-compare

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
restricted_path=${CHEM_PROCESSED_DATA:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/data/processed_data.rds}

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/compare_raw_preprocessing.R" \
  "$restricted_path" \
  "$result_root/full_sct_raw/processed_data.rds" \
  "$result_root/full_sct_raw/summary"
