#!/bin/bash
#SBATCH --account=aibt
#SBATCH --qos=aibt
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --job-name=network-reproduce
set -euo pipefail
stage="$1"; workflow="$2"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
export MPLCONFIGDIR="$(mktemp -d /tmp/network-reproduce-mpl.XXXXXX)"
trap 'rm -rf "$MPLCONFIGDIR"' EXIT
base="$workflow/runs/evaluation_20261022_v1"
case "$stage" in
  baseline)
    "${PYTHON:-python3}" "$workflow/simulate.py" --seed 42 --n-cells 1000 --output "$workflow/output"
    ;;
  prepare)
    cp "$workflow/output/edge_weights.csv" "$workflow/output/innovation_covariance.csv" \
      "$workflow/output/sigma_theoretical.csv" "$base/input/"
    bash "$base/code/perturb_job.sh" prepare "$base" 200 20261023
    ;;
  figures)
    for choice in control_covariance two_methods; do
      mkdir -p "$workflow/draft_figures/$choice/code"
      cp "$workflow/draft_figures.py" "$workflow/draft_figure_data.R" \
        "$workflow/draft_figures_job.sh" "$workflow/draft_figures/$choice/code/"
    done
    out="$workflow/draft_figures/control_covariance"
    (module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
     Rscript "$workflow/draft_figure_data.R" "$workflow" "$out" control_cov)
    "${PYTHON:-python3}" "$workflow/draft_figures.py" --workflow "$workflow" --output "$out"
    "${PYTHON:-python3}" "$workflow/reproduce.py" prepare-two-methods "$workflow"
    "${PYTHON:-python3}" "$workflow/draft_figures.py" --workflow "$workflow" \
      --output "$workflow/draft_figures/two_methods" --main-only
    "${PYTHON:-python3}" "$workflow/build_draft_figure_report.py"
    mkdir -p "$workflow/figure_parts"
    for ext in pdf png; do
      cp "$workflow/draft_figures/two_methods/Main_Figure_draft.$ext" "$workflow/figure_parts/Gene_toy_main.$ext"
      cp "$workflow/draft_figures/control_covariance/Sup_Figure_1_draft.$ext" "$workflow/figure_parts/Gene_toy_supplement.$ext"
    done
    touch "$workflow/FIGURES_COMPLETE"
    ;;
  *) echo "Unknown stage: $stage" >&2; exit 1 ;;
esac
