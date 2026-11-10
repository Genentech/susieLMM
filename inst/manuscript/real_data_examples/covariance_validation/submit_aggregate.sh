#!/usr/bin/env bash
#SBATCH --job-name=sigma_aggregate
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --output=inst/manuscript/real_data_examples/covariance_validation/logs/aggregate-%j.out

set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
Rscript --vanilla inst/manuscript/real_data_examples/covariance_validation/aggregate.R
