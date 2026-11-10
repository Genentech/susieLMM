#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:40:00
#SBATCH --job-name=fig6-covariance
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/covariance-prepare-%A_%a.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ "$SLURM_ARRAY_TASK_ID" = 1 ]; then analysis_mode=real; else analysis_mode=validation; fi
Rscript /cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/prepare_covariance.R \
  /cv/scratch/u/chub9/susielmm/figure6_revision_20260911 "$analysis_mode"
