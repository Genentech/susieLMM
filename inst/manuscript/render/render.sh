#!/usr/bin/env bash
set -euo pipefail
code=$(cd "$(dirname "$0")" && pwd)
paper=$(dirname "$code")
output="${1:-$paper/build/figures}"
mkdir -p "$output"
if [ -n "$(ls -A "$output")" ]; then
  echo "Output directory must be empty: $output" >&2
  exit 1
fi
output=$(cd "$output" && pwd)
cd "$paper"
if command -v sha256sum >/dev/null; then
  sha256sum -c render/input_checksums.sha256
else
  shasum -a 256 -c render/input_checksums.sha256
fi

figure1="$output/figure1_work"
mkdir -p "$figure1/panels" "$figure1/inputs"
cp "$code/inputs/figure1/adopted_Figure1.pdf" "$figure1/inputs/"
Rscript --vanilla "$code/figure1_heatmap.R" "$figure1/panels/heatmap"
Rscript --vanilla "$code/figure1_panels.R" "$figure1"
cd "$figure1"
pdflatex -interaction=nonstopmode -halt-on-error -jobname=Figure1 \
  -output-directory="$output" "$code/Figure1.tex" > "$output/figure1-build.log"
Rscript --vanilla "$paper/simulations/fig2.R" "$output"
Rscript --vanilla "$code/figure3.R" "$output"
FIGURE4_SUMMARY="$paper/simulations/figure4/summary.csv" \
  Rscript --vanilla "$paper/simulations/fig4.R" unused "$output/Figure4.pdf"
Rscript --vanilla "$code/figure5.R" "$output"
Rscript --vanilla "$paper/real_data_examples/figure6_revision/plot_three_panel.R" \
  "$code/inputs/figure6" "$output"
Rscript --vanilla "$paper/simulations/covariance_misspecification/plot.R" \
  "$paper/simulations/covariance_misspecification/summary.csv" "$output"
for n in 1 2 3 4 5 6; do
  pdftoppm -r 90 -singlefile -png "$output/Figure$n.pdf" "$output/Figure$n-preview"
  pdftotext "$output/Figure$n.pdf" "$output/Figure$n.txt"
done
Rscript --vanilla -e 'sessionInfo()' > "$output/sessionInfo.txt"
printf 'Rendered all six main figures and covariance misspecification supplement in %s\n' "$output"
