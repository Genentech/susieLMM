#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=2
#SBATCH --mem=5G
#SBATCH --time=00:05:00
#SBATCH --job-name=fig6-checks
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/checks-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
script_dir=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision
Rscript "$script_dir/validate_cache.R"
export R_LIBS_USER=/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/official/Rlib:/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib
Rscript "$script_dir/validate_seeded_classifier.R"
