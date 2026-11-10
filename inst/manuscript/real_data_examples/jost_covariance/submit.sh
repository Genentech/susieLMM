#!/bin/bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
: "${JOST_COVARIANCE_ROOT:?Set a new isolated scratch directory}"
if [[ -e "$JOST_COVARIANCE_ROOT/submission.tsv" || -d "$JOST_COVARIANCE_ROOT/assets" ]]; then
  echo "Refusing to reuse an existing analysis directory" >&2
  exit 1
fi
mkdir -p "$JOST_COVARIANCE_ROOT"/{code,Rlib,logs}
cp "$script_dir"/*.R "$script_dir/job.sh" "$script_dir/README.md" "$JOST_COVARIANCE_ROOT/code/"
# Freeze fitted-model dependencies and scripts so later workspace edits cannot
# change a queued or running analysis.
library_dir=/cv/home/chub9/R/x86-64-v4/cedar_r4.5_bioc3.22-release
cp -a "$library_dir/susieR" "$library_dir/susieLMM" "$JOST_COVARIANCE_ROOT/Rlib/"
sha256sum "$JOST_COVARIANCE_ROOT/code/"*.R > "$JOST_COVARIANCE_ROOT/code_sha256.txt"
job="$JOST_COVARIANCE_ROOT/code/job.sh"
init=$(sbatch --parsable --export=ALL --cpus-per-task=1 --mem=12G --time=01:00:00 \
  --job-name=jost-cov-init --output="$JOST_COVARIANCE_ROOT/logs/init-%j.out" "$job" initialize)
prepare=$(sbatch --parsable --export=ALL --dependency="afterok:$init" \
  --array=1-6 --cpus-per-task=8 --mem=24G --time=04:00:00 \
  --job-name=jost-cov-prep --output="$JOST_COVARIANCE_ROOT/logs/prepare-%A_%a.out" "$job" prepare)
fits=$(sbatch --parsable --export=ALL --dependency="afterok:$prepare" \
  --array=1-1618 --cpus-per-task=1 --mem=6G --time=24:00:00 \
  --job-name=jost-cov-fit --output="$JOST_COVARIANCE_ROOT/logs/fit-%A_%a.out" "$job" worker)
aggregate=$(sbatch --parsable --export=ALL --dependency="afterok:$fits" \
  --cpus-per-task=1 --mem=6G --time=00:30:00 \
  --job-name=jost-cov-plot --output="$JOST_COVARIANCE_ROOT/logs/aggregate-%j.out" "$job" aggregate)
printf 'stage\tjob_id\ninitialize\t%s\nprepare\t%s\nfits\t%s\naggregate\t%s\n' \
  "$init" "$prepare" "$fits" "$aggregate" | tee "$JOST_COVARIANCE_ROOT/submission.tsv"
