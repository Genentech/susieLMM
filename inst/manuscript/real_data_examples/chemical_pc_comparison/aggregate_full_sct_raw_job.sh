#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/full-sct-aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24GB
#SBATCH --time=02:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-full-aggregate

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
full_root="$result_root/full_sct_raw"

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_full_sct_raw.R" \
  "$full_root" \
  "$full_root/processed_data.rds" \
  "$result_root/summary/all_drug_mappings.csv" \
  "$full_root/summary" \
  "$repo_dir/inst/manuscript/figures/Figure6B_full_sct_raw.pdf" \
  "$repo_dir/inst/manuscript/figures/Figure6C_full_sct_raw.pdf"
