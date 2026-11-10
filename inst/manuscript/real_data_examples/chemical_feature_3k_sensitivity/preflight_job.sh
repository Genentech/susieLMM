#!/bin/bash
#SBATCH --output=/cv/home/chub9/scripts/joblogs/chem-feature3k-preflight-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=00:30:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-3k-check

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}
analysis_root=${CHEM_3K_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity}
accepted_data=${CHEM_BASE_PROCESSED:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/full_sct_raw/processed_data.rds}

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_feature_3k_sensitivity/validate_genes.R" \
  "$accepted_data" \
  "$analysis_root/preflight"
