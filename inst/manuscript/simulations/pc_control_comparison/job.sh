#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS MKL_NUM_THREADS=$OMP_NUM_THREADS TZ=UTC
cd /cv/home/chub9/R/dev/susielmm
Rscript -e 'invisible(lapply(list.files("inst/manuscript/simulations/pc_control_comparison", pattern="[.]R$", full.names=TRUE), parse))'
figure_num=$1
mode=${2:-worker}
if [ "$mode" = aggregate ]; then
  Rscript inst/manuscript/simulations/pc_control_comparison/aggregate.R "$figure_num"
else
  Rscript "inst/manuscript/simulations/pc_control_comparison/worker${figure_num}.R" "${SLURM_ARRAY_TASK_ID:-1}"
fi
