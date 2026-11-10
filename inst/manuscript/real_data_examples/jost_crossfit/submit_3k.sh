#!/bin/sh

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)

export SUSIELMM_REPO_DIR="${SUSIELMM_REPO_DIR:-$repo_dir}"
export JOST_CROSSFIT_ROOT="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit_3k_k5}"
export JOST_DATA_PATH="${JOST_DATA_PATH:-/cv/scratch/u/chub9/susielmm/jost_crossfit/data/jost_data.rds}"
export JOST_CROSSFIT_ASSET_DIR="${JOST_CROSSFIT_ASSET_DIR:-$JOST_CROSSFIT_ROOT/assets}"
export JOST_CROSSFIT_OUTPUT_DIR="${JOST_CROSSFIT_OUTPUT_DIR:-$JOST_CROSSFIT_ROOT/output}"
export JOST_POSITIVE_OUTPUT_DIR="${JOST_POSITIVE_OUTPUT_DIR:-$JOST_CROSSFIT_ROOT/positive_output}"
export JOST_BASELINE_DIR="${JOST_BASELINE_DIR:-$JOST_CROSSFIT_ROOT/baseline}"
export JOST_CROSSFIT_K="${JOST_CROSSFIT_K:-5}"
export JOST_CROSSFIT_SEED="${JOST_CROSSFIT_SEED:-20260910}"
export JOST_CROSSFIT_CHUNK_SIZE="${JOST_CROSSFIT_CHUNK_SIZE:-20}"
export JOST_CROSSFIT_N_REFERENCE_GENES="${JOST_CROSSFIT_N_REFERENCE_GENES:-3000}"
export JOST_CROSSFIT_PREPARE_POSITIVE="${JOST_CROSSFIT_PREPARE_POSITIVE:-true}"
export JOST_CROSSFIT_RAW_FIGURE="${JOST_CROSSFIT_RAW_FIGURE:-$JOST_CROSSFIT_ROOT/Figure5_AB_crossvalidated_3k.raw.pdf}"
export JOST_CROSSFIT_FIGURE="${JOST_CROSSFIT_FIGURE:-$repo_dir/inst/manuscript/figures/Figure5_AB_crossvalidated_3k.pdf}"
export JOST_CROSSFIT_PNG="${JOST_CROSSFIT_PNG:-$repo_dir/inst/manuscript/figures/Figure5_AB_crossvalidated_3k.png}"
export JOST_COMPARISON_FIGURE="${JOST_COMPARISON_FIGURE:-$repo_dir/inst/manuscript/figures/gwps_2panel_combined_3k.pdf}"
export JOST_CROSSFIT_SUMMARY="${JOST_CROSSFIT_SUMMARY:-$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/summary_3k.csv}"

if [ ! -f "$JOST_DATA_PATH" ]; then
  echo "Missing prepared Jost data: $JOST_DATA_PATH" >&2
  exit 1
fi

mkdir -p /cv/home/chub9/scripts/joblogs "$JOST_CROSSFIT_ROOT"
prepare_job=$(sbatch --parsable --export=ALL "$script_dir/prepare_job.sh")
launcher_job=$(sbatch --parsable --dependency="afterok:${prepare_job}" \
  --export=ALL "$script_dir/launch_3k_after_prepare.sh")

echo "3,000-gene preparation job: $prepare_job"
echo "Dependent launcher job: $launcher_job"
