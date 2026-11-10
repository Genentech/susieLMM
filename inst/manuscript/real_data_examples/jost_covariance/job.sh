#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
: "${JOST_COVARIANCE_ROOT:?Missing isolated run directory}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS" MKL_NUM_THREADS="$OMP_NUM_THREADS"
Rscript "$JOST_COVARIANCE_ROOT/code/$1.R"
