#!/usr/bin/env bash

set -euo pipefail

run_tag="${SIGMA_RUN_TAG:-replogle_gwps_glmgampoi}"
n_hvg="${SIGMA_N_HVG:-3000}"
total_reps="${SIGMA_TOTAL_REPS:-1000}"
reps_per_task="${SIGMA_REPS_PER_TASK:-5}"
max_concurrent="${SIGMA_MAX_CONCURRENT:-20}"

if (( total_reps % 2 != 0 )); then
  echo "SIGMA_TOTAL_REPS must be even" >&2
  exit 1
fi
reps_per_pool=$(( total_reps / 2 ))
chunks_per_pool=$(( (reps_per_pool + reps_per_task - 1) / reps_per_task ))
n_tasks=$(( 2 * chunks_per_pool ))
exports="ALL,SIGMA_RUN_TAG=${run_tag},SIGMA_N_HVG=${n_hvg},SIGMA_TOTAL_REPS=${total_reps},SIGMA_REPS_PER_TASK=${reps_per_task},REPLOGLE_DATASET_ID=DS000019892"

prepare_job=$(sbatch --parsable --export="$exports" \
  inst/manuscript/real_data_examples/covariance_validation/submit_prepare.sh)
cell_job=$(sbatch --parsable --dependency="afterok:${prepare_job}" --array="1-2" --export="$exports" \
  inst/manuscript/real_data_examples/covariance_validation/submit_cell.sh)
de_job=$(sbatch --parsable --dependency="afterok:${prepare_job}" --array="1-${n_tasks}%${max_concurrent}" --export="$exports" \
  inst/manuscript/real_data_examples/covariance_validation/submit_de.sh)
aggregate_job=$(sbatch --parsable --dependency="afterok:${cell_job}:${de_job}" --export="$exports" \
  inst/manuscript/real_data_examples/covariance_validation/submit_aggregate.sh)

echo "prepare=${prepare_job}"
echo "cell=${cell_job}"
echo "de=${de_job}"
echo "aggregate=${aggregate_job}"
