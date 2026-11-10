#!/bin/bash
#SBATCH --account=aibt
#SBATCH --qos=aibt
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --job-name=network-fig-drafts
set -euo pipefail
workflow="$1"; out="$2"; third="${3:-susielmm_native}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
export MPLCONFIGDIR="$(mktemp -d /tmp/draft-figures-mpl.XXXXXX)"
trap 'rm -rf "$MPLCONFIGDIR"' EXIT
if [[ "${4:-all}" != render-only ]]; then
  # Isolate R module environment changes from the Python plotting environment.
  (module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
   Rscript "$out/code/draft_figure_data.R" "$workflow" "$out" "$third")
fi
test -f "$out/DATA_READY"
plot_args=()
if [[ "${5:-all}" == main-only ]]; then plot_args+=(--main-only); fi
python3 "$out/code/draft_figures.py" --workflow "$workflow" --output "$out" "${plot_args[@]}"
