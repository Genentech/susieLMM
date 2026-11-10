#!/usr/bin/env bash
#SBATCH --job-name=sigma_de
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --time=12:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=inst/manuscript/real_data_examples/covariance_validation/logs/de-%A_%a.out

set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
Rscript --vanilla inst/manuscript/real_data_examples/covariance_validation/fit_de_chunk.R
