#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=4
#SBATCH --mem=350G
#SBATCH --time=02:00:00
#SBATCH --job-name=fig6-prepare
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/prepare-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export R_LIBS_USER=/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/official/Rlib:/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript /cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/prepare.R \
  /cv/scratch/u/chub9/susielmm/chemical_pc_comparison/full_sct_raw/processed_data.rds \
  /cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS \
  /cv/scratch/u/chub9/susielmm/figure6_revision_20260911
