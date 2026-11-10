#!/bin/sh

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

export SUSIELMM_REPO_DIR="${SUSIELMM_REPO_DIR:-$repo_dir}"
export CHEM_3K_ROOT="${CHEM_3K_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity}"
export CHEM_BASE_ROOT="${CHEM_BASE_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}"
export CHEM_BASE_PROCESSED="${CHEM_BASE_PROCESSED:-$CHEM_BASE_ROOT/full_sct_raw/processed_data.rds}"
export CHEM_SCIPLEX_RDS="${CHEM_SCIPLEX_RDS:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS}"
export CHEM_GWPS_RLIB="${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}"
export CHEM_3K_MAX_ITER="${CHEM_3K_MAX_ITER:-1000}"

test -s "$CHEM_BASE_PROCESSED"
test -s "$CHEM_SCIPLEX_RDS"
test -s "$CHEM_BASE_ROOT/summary/all_drug_mappings.csv"
test -s "$CHEM_BASE_ROOT/full_sct_raw/three_method_summary/concordance_summary_three_methods.csv"
test -d "$CHEM_BASE_ROOT/rna-fingerprinting/.git"
test -d "$CHEM_BASE_ROOT/rna-fingerprinting-data/.git"
mkdir -p /cv/home/chub9/scripts/joblogs "$CHEM_3K_ROOT"

preflight_job=$(sbatch --parsable --export=ALL "$script_dir/preflight_job.sh")
prepare_job=$(sbatch --parsable --dependency="afterok:$preflight_job" \
  --export=ALL "$script_dir/prepare_and_rnaf_job.sh")
fit_job=$(sbatch --parsable --dependency="afterok:$prepare_job" \
  --export=ALL "$script_dir/raw_array_job.sh")
raw_aggregate_job=$(sbatch --parsable --dependency="afterok:$fit_job" \
  --export=ALL "$script_dir/aggregate_raw_job.sh")
final_aggregate_job=$(sbatch --parsable --dependency="afterok:$raw_aggregate_job" \
  --export=ALL "$script_dir/aggregate_three_methods_job.sh")

echo "3,000-gene overlap preflight: $preflight_job"
echo "Shared SCT preparation and RNA Fingerprinting: $prepare_job"
echo "Dependent SuSiE/susieLMM array: $fit_job"
echo "Dependent raw-method aggregation: $raw_aggregate_job"
echo "Dependent final three-method comparison: $final_aggregate_job"
