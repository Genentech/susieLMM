#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-crossfit-prepare-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --partition=himem
#SBATCH --job-name=jost-cf-prep
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
data_path="${JOST_DATA_PATH:-$analysis_root/data/jost_data.rds}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
k="${JOST_CROSSFIT_K:-5}"
seed="${JOST_CROSSFIT_SEED:-20260910}"
chunk_size="${JOST_CROSSFIT_CHUNK_SIZE:-20}"
n_reference_genes="${JOST_CROSSFIT_N_REFERENCE_GENES:-NA}"
prepare_positive="${JOST_CROSSFIT_PREPARE_POSITIVE:-false}"

Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/prepare.R" \
  "$data_path" "$asset_dir" "$k" "$seed" "$chunk_size" \
  "$n_reference_genes" "$prepare_positive"
