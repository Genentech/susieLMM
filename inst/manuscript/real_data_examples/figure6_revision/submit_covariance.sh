#!/bin/bash
# Run after the first-stage analysis has completed. Keep worker sources fixed.
set -euo pipefail
script_dir=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision
revision_root=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911
test -f "$revision_root/summary/mappings.csv"
prepare=$(sbatch --parsable --array=1 "$script_dir/covariance_prepare_job.sh")
real=$(sbatch --parsable --array=1-752 --dependency="afterok:${prepare}_1" \
  --export=ALL,FIG6_COVARIANCE_MODE=real "$script_dir/covariance_worker_job.sh")
verify=$(sbatch --parsable --dependency="afterok:$real" "$script_dir/covariance_verify_job.sh")
aggregate=$(sbatch --parsable --dependency="afterok:$verify" "$script_dir/covariance_aggregate_job.sh")
printf '%s\n' "prepare=$prepare" "real=$real" \
  "verify=$verify" "aggregate=$aggregate" > "$revision_root/covariance_jobs.txt"
cat "$revision_root/covariance_jobs.txt"
