#!/bin/bash
#SBATCH --account=aibt
#SBATCH --qos=aibt
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --job-name=Gene-toy-figures
#SBATCH --output=inst/manuscript/Gene_toy_example/render-%j.out
set -euo pipefail
workflow="${SLURM_SUBMIT_DIR:-$(pwd)}/inst/manuscript/Gene_toy_example"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
export MPLCONFIGDIR="$(mktemp -d /tmp/gene-toy-mpl.XXXXXX)"
trap 'rm -rf "$MPLCONFIGDIR"' EXIT
"${PYTHON:-python3}" "$workflow/render_saved.py" "${1:?Provide a new output directory}"
