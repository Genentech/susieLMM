#!/bin/bash
# Recompute the manuscript comparison from the public inputs in the project environment.
set -euo pipefail
script_dir=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision
revision_root=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911
mkdir -p "$revision_root/logs"
prepare=$(sbatch --parsable "$script_dir/prepare_job.sh")
fits=$(sbatch --parsable --dependency="afterok:$prepare" --array=1-752 "$script_dir/worker_job.sh")
aggregate=$(sbatch --parsable --dependency="afterok:$fits" "$script_dir/aggregate_job.sh")
printf '%s\n' "prepare=$prepare" "fits=$fits" "aggregate=$aggregate"
