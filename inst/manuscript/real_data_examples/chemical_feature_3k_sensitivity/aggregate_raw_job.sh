#!/bin/bash
#SBATCH --output=/cv/home/chub9/scripts/joblogs/chem-feature3k-aggregate-raw-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24GB
#SBATCH --time=02:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-3k-rawagg

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}
analysis_root=${CHEM_3K_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity}
base_root=${CHEM_BASE_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
data_path="$analysis_root/data/processed_data_3k.rds"
summary_dir="$analysis_root/raw_summary"

mkdir -p "$summary_dir"
Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_feature_3k_sensitivity/validate_raw_fits.R" \
  "$data_path" \
  "$analysis_root/results" \
  "$summary_dir/preaggregation_fit_validation.csv"

export CHEM_EXPECTED_PREPROCESSING="full-object SCT; raw pseudobulk response; top-3,000 X/y genes ranked by DMSO SCT-residual variance"
export CHEM_RAW_PREPROCESSING_SCOPE="SCTransform on the full sci-Plex object; top 3,000 intersected X/y genes ranked using DMSO SCT-residual variance"
export CHEM_COPY_PRIOR_RAW_METHODS=false
export CHEM_SUSIE_SUMMARY_LABEL="SuSiE (raw; exact 3,000 genes)"
export CHEM_LMM_SUMMARY_LABEL="susieLMM (raw; exact 3,000 genes)"
export CHEM_ITERATION_REPORT="Uniform fitting limit: max_iter = 1,000 for all 752 conditions"

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_full_sct_raw.R" \
  "$analysis_root" \
  "$data_path" \
  "$base_root/summary/all_drug_mappings.csv" \
  "$summary_dir" \
  "$repo_dir/inst/manuscript/figures/Figure6B_feature3k_dmso_sensitivity.pdf" \
  "$repo_dir/inst/manuscript/figures/Figure6C_feature3k_dmso_sensitivity.pdf"
