#!/bin/bash
# Run from the repository root: sbatch inst/manuscript/render/render_job.sh
# Outputs go to a new scratch directory; checked-in figures are not overwritten.
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=manuscript-figures
#SBATCH --output=manuscript-figures-%j.out
set -euo pipefail
: "${SLURM_JOB_ID:?Submit through Slurm or run inside an allocation}"
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
repo="${SUSIELMM_REPO_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
output="${MANUSCRIPT_FIGURE_OUTPUT:-/cv/scratch/u/$USER/susielmm/manuscript_figures_$SLURM_JOB_ID}"
exec bash "$repo/inst/manuscript/render/render.sh" "$output"
