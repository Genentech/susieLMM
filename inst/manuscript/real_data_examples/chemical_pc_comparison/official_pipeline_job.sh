#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/official-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=350GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-rnaf-official

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
processed_data=${CHEM_PROCESSED_DATA:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/data/processed_data.rds}
sciplex_data=${CHEM_SCIPLEX_RDS:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS}
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}
rnaf_source="$result_root/rna-fingerprinting"
rnaf_data_source="$result_root/rna-fingerprinting-data"
official_lib="$result_root/official/Rlib"
official_output="$result_root/official/official_pipeline.rds"
expected_rnaf_commit=4004c8d04c41cdccff22b982411121cc574d5ed1
expected_data_commit=92ac7f5a8dcf35cc4a4d44a14115eb3e78ab429b

mkdir -p "$result_root/official" "$official_lib"
test -s "$processed_data"
test -s "$sciplex_data"
test -f "$gwps_lib/gwps/DESCRIPTION"
test "$(git -C "$rnaf_source" rev-parse HEAD)" = "$expected_rnaf_commit"
test "$(git -C "$rnaf_data_source" rev-parse HEAD)" = "$expected_data_commit"

data_tar="$rnaf_data_source/RNAFingerprintingData_0.1.0.tar.gz"
test -s "$data_tar"
export R_LIBS_USER="$official_lib:$gwps_lib"
R CMD INSTALL --library="$official_lib" "$data_tar"
R CMD INSTALL --library="$official_lib" "$rnaf_source"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/official_pipeline.R" \
  "$official_lib" \
  "$sciplex_data" \
  "$processed_data" \
  "$rnaf_source" \
  "$rnaf_data_source" \
  "$official_output"
