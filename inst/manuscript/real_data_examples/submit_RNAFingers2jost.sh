#!/bin/bash
#SBATCH --array=1-19587
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-positive-%A_%a.out
#SBATCH --cpus-per-task=1
#SBATCH --mem=36G
#SBATCH --time=24:00:00
#SBATCH --partition=defq
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
outdir="${JOST_POSITIVE_OUTPUT:-/cv/scratch/u/chub9/susielmm/jost_positive/output}"
mkdir -p "$outdir"
Rscript "$repo_dir/inst/manuscript/real_data_examples/run1y_jost.R" "$SLURM_ARRAY_TASK_ID" "$outdir"
