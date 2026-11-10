#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-crossfit-launch-%j.out
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --job-name=jost-cf-launch
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
sh "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/submit_exploration.sh"
