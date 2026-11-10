#!/bin/sh
#SBATCH --array=0-1599
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/simulations/results/figure3/logs/simulation-%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=02:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=figure3

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir=${SLURM_SUBMIT_DIR:-}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

variance_index=$((SLURM_ARRAY_TASK_ID % 4))
effect_index=$(((SLURM_ARRAY_TASK_ID / 4) % 2))
probability_index=$(((SLURM_ARRAY_TASK_ID / 8) % 2))
seed=$((SLURM_ARRAY_TASK_ID / 16 + 1))

case "$variance_index" in
  0) sigma_g2=0.1 ;;
  1) sigma_g2=1 ;;
  2) sigma_g2=4 ;;
  3) sigma_g2=10 ;;
  *) echo "Unexpected variance index: $variance_index" >&2; exit 1 ;;
esac
case "$effect_index" in
  0) effect_profile=weak ;;
  1) effect_profile=moderate ;;
  *) echo "Unexpected effect index: $effect_index" >&2; exit 1 ;;
esac
case "$probability_index" in
  0) nuisance_probability=0.05; probability_tag=p005 ;;
  1) nuisance_probability=0.10; probability_tag=p010 ;;
  *) echo "Unexpected probability index: $probability_index" >&2; exit 1 ;;
esac

result_root=${FIGURE3_RESULT_ROOT:-"$repo_dir/inst/manuscript/simulations/results/figure3"}
output_dir="$result_root/$probability_tag"
mkdir -p "$output_dir"
cd "$repo_dir"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export FIG3_NUISANCE_PROBABILITY=$nuisance_probability

Rscript inst/manuscript/simulations/figure3/worker.R \
  --seed="$seed" \
  --effect-profile="$effect_profile" \
  --sigma-g2="$sigma_g2" \
  --sigma-e2=1 \
  --output-dir="$output_dir"
