#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --job-name=chemical-table
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/table-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
baseline="${1:?Pass the original supplementary CSV as the first argument}"
Rscript "$repo_dir/inst/manuscript/real_data_examples/figure6_revision/export_supplementary_table.R" \
  "$baseline" \
  "${FIGURE6_RESULT_ROOT:-/cv/scratch/u/chub9/susielmm/figure6_revision_20260911}" \
  "${CHEM_OFFICIAL_RESULT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/official/official_pipeline.rds}" \
  "$repo_dir/inst/manuscript/Supplementary_Table_1_All_Drugs.csv"
