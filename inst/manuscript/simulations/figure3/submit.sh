#!/bin/sh

# Submit all 1,600 Figure 3 conditions and a dependent aggregation job.

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

mkdir -p "$repo_dir/inst/manuscript/simulations/results/figure3/logs"
result_root="$repo_dir/inst/manuscript/simulations/results/figure3_susier0166"
mkdir -p "$result_root"
cd "$repo_dir"
array_job=$(sbatch \
  --parsable \
  --export="ALL,FIGURE3_RESULT_ROOT=$result_root" \
  inst/manuscript/simulations/figure3/array_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$array_job" \
  --export="ALL,FIGURE3_RESULT_ROOT=$result_root,FIGURE3_EXPECTED_SUSIER_VERSION=0.16.6" \
  inst/manuscript/simulations/figure3/aggregate_job.sh)

echo "Submitted Figure 3 array job $array_job"
echo "Submitted dependent aggregation job $aggregate_job"
