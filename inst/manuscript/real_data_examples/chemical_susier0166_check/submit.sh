#!/bin/sh

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

cd "$repo_dir"
result_root=${CHEM_CHECK_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check}

prepare_job=$(sbatch \
  --parsable \
  --export="ALL,CHEM_CHECK_ROOT=$result_root" \
  inst/manuscript/real_data_examples/chemical_susier0166_check/prepare_data_job.sh)
fit_job=$(sbatch \
  --parsable \
  --dependency="afterok:$prepare_job" \
  --export="ALL,CHEM_CHECK_ROOT=$result_root" \
  inst/manuscript/real_data_examples/chemical_susier0166_check/array_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$fit_job" \
  --export="ALL,CHEM_CHECK_ROOT=$result_root" \
  inst/manuscript/real_data_examples/chemical_susier0166_check/aggregate_job.sh)

echo "Submitted data-preparation job $prepare_job"
echo "Submitted seven-fit array job $fit_job"
echo "Submitted dependent aggregation job $aggregate_job"
