#!/bin/bash
#SBATCH --output=/cv/home/chub9/scripts/joblogs/chem-feature3k-aggregate-three-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24GB
#SBATCH --time=02:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-3k-final

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}
analysis_root=${CHEM_3K_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity}
base_root=${CHEM_BASE_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
summary_dir="$analysis_root/three_method_summary"
scope="SCTransform on the full sci-Plex object; top 3,000 intersected X/y genes ranked using DMSO SCT-residual variance"

mkdir -p "$summary_dir"
export CHEM_EXPECTED_RAW_SCOPE="$scope"
Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_official.R" \
  "$analysis_root/raw_summary/all_drug_mappings_full_sct_raw.csv" \
  "$analysis_root/official/official_pipeline_3k.rds" \
  "$summary_dir" \
  "$repo_dir/inst/manuscript/figures/Figure6A_feature3k_dmso_sensitivity.pdf" \
  "$repo_dir/inst/manuscript/figures/Figure6_feature3k_dmso_sensitivity.pdf"

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_feature_3k_sensitivity/compare_primary.R" \
  "$base_root/full_sct_raw/three_method_summary/concordance_summary_three_methods.csv" \
  "$base_root/full_sct_raw/three_method_summary/all_drug_mappings_three_methods.csv" \
  "$summary_dir/concordance_summary_three_methods.csv" \
  "$summary_dir/all_drug_mappings_three_methods.csv" \
  "$analysis_root/data/processed_data_3k.rds" \
  "$analysis_root/comparison" \
  "$repo_dir/inst/manuscript/figures/Figure6_feature3k_dmso_vs_primary.pdf"
