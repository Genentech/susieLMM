#!/bin/bash
#SBATCH --output=/cv/home/chub9/scripts/joblogs/chem-feature3k-prepare-rnaf-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=350GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-3k-rnaf

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}
analysis_root=${CHEM_3K_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity}
base_root=${CHEM_BASE_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
accepted_data=${CHEM_BASE_PROCESSED:-$base_root/full_sct_raw/processed_data.rds}
sciplex_data=${CHEM_SCIPLEX_RDS:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS}
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}
official_lib=${CHEM_OFFICIAL_RLIB:-$base_root/official/Rlib}
rnaf_source=${CHEM_RNAF_SOURCE:-$base_root/rna-fingerprinting}
rnaf_data_source=${CHEM_RNAF_DATA_SOURCE:-$base_root/rna-fingerprinting-data}

test -s "$analysis_root/preflight/preflight.ok"
test -s "$accepted_data"
test -s "$sciplex_data"
test -d "$gwps_lib/gwps"
test -d "$official_lib/RNAFingerprinting"
test -d "$official_lib/RNAFingerprintingData"
test -d "$rnaf_source/.git"
test -d "$rnaf_data_source/.git"

mkdir -p "$analysis_root/data" "$analysis_root/official"
export R_LIBS_USER="$official_lib:$gwps_lib"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_feature_3k_sensitivity/prepare_and_rnaf.R" \
  "$official_lib" \
  "$sciplex_data" \
  "$accepted_data" \
  "$rnaf_source" \
  "$rnaf_data_source" \
  "$analysis_root/data/processed_data_3k.rds" \
  "$analysis_root/official/official_pipeline_3k.rds"
