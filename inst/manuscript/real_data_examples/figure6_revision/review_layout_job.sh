#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --job-name=fig6-layout
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/layout-%j.out
set -euo pipefail
module load poppler/23.09.0-GCC-13.3.0-Python-3.12.3-Boost-1.88.0
repo_dir=/cv/home/chub9/R/dev/susielmm
python3 "$repo_dir/inst/manuscript/real_data_examples/figure6_revision/review_layout.py" \
  "$repo_dir/inst/manuscript" \
  /cv/scratch/u/chub9/susielmm/figure6_revision_20260911/manuscript_review
