#!/bin/bash
set -euo pipefail
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
prepare=$(sbatch --parsable --cpus-per-task=8 --mem=64G "$script_dir/job.sh" prepare.R)
validate=$(sbatch --parsable --dependency="afterok:$prepare" --cpus-per-task=8 --mem=32G "$script_dir/job.sh" validate.R)
workers=$(sbatch --parsable --dependency="afterok:$validate" --array=1-211 "$script_dir/job.sh" worker.R)
nonzero=$(sbatch --parsable --dependency="afterok:$workers" --cpus-per-task=8 --mem=32G "$script_dir/job.sh" validate_nonzero.R)
aggregate=$(sbatch --parsable --dependency="afterok:$workers" "$script_dir/job.sh" aggregate.R)
printf 'Prepare: %s\nValidate: %s\nWorkers: %s\nNonzero check: %s\nAggregate: %s\n' "$prepare" "$validate" "$workers" "$nonzero" "$aggregate"
