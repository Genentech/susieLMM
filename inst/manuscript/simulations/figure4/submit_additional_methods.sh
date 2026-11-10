#!/bin/sh

# Fit the two additional Figure 4 methods and regenerate the four-method plot.

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

out_dir="$repo_dir/inst/manuscript/simulations/results/figure4_additional_methods"
mkdir -p "$out_dir/logs"
cd "$repo_dir"

syntax_job=$(sbatch \
  --parsable \
  --job-name=figure4-extra-check \
  --account=fdfm_caris_ben \
  --partition=defq \
  --qos=fdfm_caris_ben \
  --ntasks=1 \
  --mem=2GB \
  --time=00:10:00 \
  --output="$out_dir/logs/syntax-%j.out" \
  --wrap="module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release; Rscript -e 'parse(file=\"inst/manuscript/simulations/figure4/additional_methods_worker.R\"); parse(file=\"inst/manuscript/simulations/fig4.R\")'")
array_job=$(sbatch \
  --parsable \
  --dependency="afterok:$syntax_job" \
  inst/manuscript/simulations/figure4/additional_methods_array_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$array_job" \
  inst/manuscript/simulations/figure4/additional_methods_aggregate_job.sh)

echo "Submitted syntax-check job $syntax_job"
echo "Submitted additional-method array job $array_job"
echo "Submitted dependent four-method aggregation job $aggregate_job"
