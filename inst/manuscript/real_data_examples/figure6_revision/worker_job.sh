#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --job-name=fig6-ablation
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/fit-%A_%a.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
revision_root=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911
Rscript /cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/worker.R \
  "$SLURM_ARRAY_TASK_ID" "$revision_root/prepared.rds" "$revision_root/${FIG6_OUTPUT_SUBDIR:-results}" "${FIG6_MODE:-full}"
