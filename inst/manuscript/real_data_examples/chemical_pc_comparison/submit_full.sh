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
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}

if [ ! -s "$result_root/data/pc_data.rds" ]; then
  echo "Missing PC-corrected input: $result_root/data/pc_data.rds" >&2
  echo "Run submit.sh and wait for its preparation job first." >&2
  exit 1
fi
if [ ! -s "$result_root/summary/all_drug_mappings.csv" ]; then
  echo "Missing primary comparison output: $result_root/summary/all_drug_mappings.csv" >&2
  echo "Wait for the primary aggregation job before submitting the full pipeline." >&2
  exit 1
fi

export_values="ALL,CHEM_PC_ROOT=$result_root,CHEM_PROCESSED_DATA=$processed_data,CHEM_GWPS_RLIB=$gwps_lib"
full_job=$(sbatch \
  --parsable \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/full_pipeline_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$full_job" \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_full_job.sh)

echo "Submitted full RNA Fingerprinting job $full_job"
echo "Submitted dependent full-comparison aggregation job $aggregate_job"
