#!/bin/sh

set -eu

module load CEDAR/2024.04
module load poppler/23.09.0-GCC-13.3.0-Python-3.12.3-Boost-1.91.0

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
baseline_dir="${JOST_BASELINE_DIR:-$analysis_root/baseline}"
source_pdf="${JOST_BASELINE_FIGURE:-$repo_dir/inst/manuscript/figures/Figure5_AB_Adobe.pdf}"
source_svg="$baseline_dir/Figure5_AB_baseline.svg"

mkdir -p "$baseline_dir"
pdftocairo -svg "$source_pdf" "$source_svg"
python3 "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/extract_baseline.py" \
  "$source_svg" "$baseline_dir"
