#!/usr/bin/env bash
#SBATCH --job-name=Replogle_correlations
#SBATCH --account=aibt
#SBATCH --qos=aibt
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
: "${SLURM_JOB_ID:?Submit using reproduce.sh}"
if (( $# != 2 )); then
    echo "Expected bundle input folder and output root; use reproduce.sh" >&2
    exit 2
fi
figure_source="$1"
run_dir="$2/$SLURM_JOB_ID"
mkdir -p "$run_dir/code"
cp "$figure_source/render.R" "$run_dir/code/"
cp -R "$figure_source/inputs" "$run_dir/code/inputs"
cp "$0" "$run_dir/render_job.sh"
module load CEDAR/2024.04 R/cedar_r4.6_bioc3.23-release
export R_LIBS_USER=/cv/home/yeungj3/R/x86-64-v4/cedar_r4.6_bioc3.23-release:/cv/home/yeungj3/environments/rna-fingerprinting/CEDAR-2024.04-R-4.6/Rlib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=Etc/UTC
sha256sum "$run_dir/code/render.R" "$run_dir/code/inputs/"* > "$run_dir/source_sha256.txt"
cd "$run_dir"
Rscript --vanilla code/render.R figures
sha256sum figures/* > output_sha256.txt
printf 'Output directory: %s/figures\n' "$run_dir"
