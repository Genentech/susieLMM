#!/bin/bash
set -euo pipefail
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
result_root="${JOST_COMPARISON_ROOT:-/cv/scratch/u/chub9/susielmm/jost_comparison}"
test -s "$result_root/validation.rds"
n_chunks=$(cat "$result_root/assets/n_chunks.txt")
rnaf_job=$(sbatch --parsable --array=1-5 --cpus-per-task=24 --mem=96G --time=24:00:00 --job-name=jost-rnaf "$script_dir/job.sh" rnaf_worker.R)
raw_job=$(sbatch --parsable --array="1-$n_chunks" --cpus-per-task=1 --mem=6G --time=04:00:00 --job-name=jost-raw "$script_dir/job.sh" raw_worker.R)
aggregate_job=$(sbatch --parsable --dependency="afterok:$raw_job:$rnaf_job" --cpus-per-task=2 --mem=16G --time=02:00:00 --job-name=jost-aggregate "$script_dir/job.sh" aggregate.R)
printf 'raw=%s\nrnaf=%s\naggregate=%s\n' "$raw_job" "$rnaf_job" "$aggregate_job" > "$result_root/jobs.txt"
cat "$result_root/jobs.txt"
