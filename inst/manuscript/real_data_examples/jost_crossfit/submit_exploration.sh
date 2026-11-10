#!/bin/sh

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
n_chunks=$(tr -d '[:space:]' < "$asset_dir/n_chunks.txt")
max_concurrent="${JOST_EXPLORATION_MAX_CONCURRENT:-24}"

mkdir -p /cv/home/chub9/scripts/joblogs \
  "${JOST_EXPLORATION_OUTPUT_DIR:-$analysis_root/exploration_output}"

dependency_args=""
if [ ! -f "$asset_dir/selected_X.rds" ] ||
   [ ! -f "$asset_dir/raw_Y_fold_01.rds" ]; then
  prepare_job=$(sbatch --parsable --export=ALL \
    "$script_dir/prepare_exploration_job.sh")
  dependency_args="--dependency=afterok:${prepare_job}"
  echo "Exploration raw-design preparation: $prepare_job"
fi

# Intentional word splitting turns the optional dependency into one sbatch
# argument while leaving it absent when the design asset already exists.
# shellcheck disable=SC2086
worker_job=$(sbatch --parsable $dependency_args \
  --array="1-${n_chunks}%${max_concurrent}" --export=ALL \
  "$script_dir/explore_worker_job.sh")
aggregate_job=$(sbatch --parsable --dependency="afterok:${worker_job}" \
  --export=ALL "$script_dir/explore_aggregate_job.sh")

echo "Exploration worker array: $worker_job"
echo "Dependent exploration aggregation: $aggregate_job"
