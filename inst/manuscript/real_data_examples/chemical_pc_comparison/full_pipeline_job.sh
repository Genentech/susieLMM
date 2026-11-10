#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/full-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-rnaf-full

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
processed_data=${CHEM_PROCESSED_DATA:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/data/processed_data.rds}
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}
source_dir="$result_root/rna-fingerprinting"
rnaf_lib="$result_root/Rlib"
expected_commit=4004c8d04c41cdccff22b982411121cc574d5ed1

mkdir -p "$result_root/full_pipeline" "$rnaf_lib"
if [ ! -d "$source_dir/.git" ]; then
  git clone https://github.com/satijalab/rna-fingerprinting.git "$source_dir"
fi
observed_commit=$(git -C "$source_dir" rev-parse HEAD)
if [ "$observed_commit" != "$expected_commit" ]; then
  echo "Unexpected RNA Fingerprinting commit: $observed_commit" >&2
  exit 1
fi

export R_LIBS_USER="$rnaf_lib:$gwps_lib"
R CMD INSTALL --library="$rnaf_lib" "$source_dir"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/full_pipeline.R" \
  "$gwps_lib" \
  "$processed_data" \
  "$result_root/data/pc_data.rds" \
  "$source_dir" \
  "$result_root/full_pipeline/full_pipeline.rds"
