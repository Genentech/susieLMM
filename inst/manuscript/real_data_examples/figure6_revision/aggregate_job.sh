#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --job-name=fig6-aggregate
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/aggregate-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
revision_root=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911
script_dir=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision
Rscript "$script_dir/aggregate.R" "$revision_root"
python3 "$script_dir/score_mappings.py" "$revision_root"
Rscript "$script_dir/plot_descriptive.R" "$revision_root" /cv/home/chub9/R/dev/susielmm/inst/manuscript/figures
Rscript "$script_dir/plot_three_panel.R" "$revision_root" /cv/home/chub9/R/dev/susielmm/inst/manuscript/figures
