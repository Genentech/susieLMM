#!/bin/sh

# Submit 100 Figure 2 replicates and regenerate the PDF after all succeed.

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

mkdir -p "$repo_dir/inst/manuscript/simulations/results/figure2/logs"
cd "$repo_dir"
array_job=$(sbatch --parsable inst/manuscript/simulations/figure2/array_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$array_job" \
  inst/manuscript/simulations/figure2/aggregate_job.sh)

echo "Submitted Figure 2 array job $array_job"
echo "Submitted dependent aggregation job $aggregate_job"
