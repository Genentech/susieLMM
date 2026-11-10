#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --job-name=fig6-covariance-check
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/covariance-verify-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
Rscript /cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/verify_covariance_outputs.R \
  /cv/scratch/u/chub9/susielmm/figure6_revision_20260911
