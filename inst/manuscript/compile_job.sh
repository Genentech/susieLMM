#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=susielmm-manuscript
#SBATCH --output=/cv/home/chub9/scripts/joblogs/susielmm-manuscript-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir="${SUSIELMM_REPO_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
build_dir="/cv/scratch/u/chub9/susielmm/manuscript_build/tex_build_$SLURM_JOB_ID"
bash "$repo_dir/inst/manuscript/build.sh" "$build_dir"
cp "$build_dir"/{main,supp}.pdf "$repo_dir/inst/manuscript/"
