#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-explore-aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --partition=defq
#SBATCH --job-name=jost-explore-agg
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
output_dir="${JOST_EXPLORATION_OUTPUT_DIR:-$analysis_root/exploration_output}"
Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/explore_aggregate.R" \
  "$asset_dir" "$output_dir"
