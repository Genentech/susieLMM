#!/bin/sh

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

cd "$repo_dir"
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
processed_data=${CHEM_PROCESSED_DATA:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/data/processed_data.rds}
sciplex_data=${CHEM_SCIPLEX_RDS:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS}
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}

test -s "$processed_data"
test -s "$sciplex_data"
test -f "$gwps_lib/gwps/DESCRIPTION"
test -s "$result_root/summary/all_drug_mappings.csv"
test -d "$result_root/rna-fingerprinting/.git"
test -d "$result_root/rna-fingerprinting-data/.git"

export_values="ALL,CHEM_PC_ROOT=$result_root,CHEM_PROCESSED_DATA=$processed_data,CHEM_SCIPLEX_RDS=$sciplex_data,CHEM_GWPS_RLIB=$gwps_lib"
official_job=$(sbatch \
  --parsable \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/official_pipeline_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$official_job" \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_official_job.sh)

echo "Submitted official end-to-end RNA Fingerprinting job $official_job"
echo "Submitted dependent three-method Figure 6A job $aggregate_job"
