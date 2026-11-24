#!/bin/bash
# Run from the repository root: sbatch inst/manuscript/render/render_job.sh
# Outputs go to a new scratch directory; checked-in figures are not overwritten.
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=manuscript-figures
#SBATCH --output=manuscript-figures-%j.out
set -euo pipefail
: "${SLURM_JOB_ID:?Submit through Slurm or run inside an allocation}"
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TZ=UTC
repo="${SUSIELMM_REPO_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
repo=$(cd "$repo" && pwd)
paper="$repo/inst/manuscript"
code="$paper/render"
output="${MANUSCRIPT_FIGURE_OUTPUT:-/cv/scratch/u/$USER/susielmm/manuscript_figures_$SLURM_JOB_ID}"
mkdir -p "$output"
if [ -n "$(ls -A "$output")" ]; then
  echo "Output directory must be empty: $output" >&2
  exit 1
fi
output=$(cd "$output" && pwd)
cd "$paper"
sha256sum -c render/input_checksums.sha256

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
