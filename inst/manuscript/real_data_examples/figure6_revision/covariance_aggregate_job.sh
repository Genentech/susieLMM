#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --job-name=fig6-covariance-summary
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/covariance-summary-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
script_dir=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision
revision_root=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911
Rscript "$script_dir/covariance_aggregate.R" "$revision_root"
python3 "$script_dir/score_mappings.py" "$revision_root/covariance_comparison"
