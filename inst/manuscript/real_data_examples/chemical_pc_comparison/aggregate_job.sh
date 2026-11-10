#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12GB
#SBATCH --time=02:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-pc-agg

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate.R" \
  "$result_root" \
  "$result_root/data/pc_data.rds" \
  "$repo_dir/inst/manuscript/Supplementary_Table_1_All_Drugs.csv" \
  "$result_root/summary" \
  "$repo_dir/inst/manuscript/figures/Figure6A_pc_comparison.pdf"
