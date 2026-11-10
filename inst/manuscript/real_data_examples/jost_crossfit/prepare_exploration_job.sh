#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-explore-prepare-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --partition=defq
#SBATCH --job-name=jost-explore-prep
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
data_path="${JOST_DATA_PATH:-$analysis_root/data/jost_data.rds}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"

Rscript \
  "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/prepare_exploration.R" \
  "$data_path" "$asset_dir"
