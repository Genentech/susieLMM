#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --job-name=fig6-adopt
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/adopt-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
script_dir="$repo_dir/inst/manuscript/real_data_examples/figure6_revision"
revision_root="${FIGURE6_RESULT_ROOT:-$script_dir/covariance_figure}"
source_summary="${FIGURE6_SOURCE_SUMMARY:-/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/covariance_comparison/summary}"
figure_dir="$repo_dir/inst/manuscript/figures"
archive_dir="/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/figure_archive/$SLURM_JOB_ID"
mkdir -p "$archive_dir"
cp "$figure_dir/Figure6.pdf" "$figure_dir/Figure6.png" "$archive_dir/"
python3 "$script_dir/prepare_covariance_figure.py" "$source_summary" "$revision_root/summary"
Rscript "$script_dir/plot_three_panel.R" "$revision_root" "$figure_dir"
