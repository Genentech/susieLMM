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
sciplex_rds=${CHEM_SCIPLEX_RDS:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS}
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}

if [ ! -s "$processed_data" ]; then
  echo "Missing processed chemical-screen input: $processed_data" >&2
  exit 1
fi
if [ ! -s "$sciplex_rds" ]; then
  echo "Missing public sci-Plex input: $sciplex_rds" >&2
  exit 1
fi

export_values="ALL,CHEM_PC_ROOT=$result_root,CHEM_PROCESSED_DATA=$processed_data,CHEM_SCIPLEX_RDS=$sciplex_rds,CHEM_GWPS_RLIB=$gwps_lib"
prepare_job=$(sbatch \
  --parsable \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/prepare_job.sh)
fit_job=$(sbatch \
  --parsable \
  --dependency="afterok:$prepare_job" \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/array_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$fit_job" \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_job.sh)

echo "Submitted PC-response preparation job $prepare_job"
echo "Submitted 752-fit PC-SuSiE array job $fit_job"
echo "Submitted dependent aggregation job $aggregate_job"
