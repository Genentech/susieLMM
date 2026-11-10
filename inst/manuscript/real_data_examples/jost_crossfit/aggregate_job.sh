#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-crossfit-aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --partition=defq
#SBATCH --job-name=jost-cf-agg
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
# The R environment already provides compatible Ghostscript and Poppler builds.
# Loading a second Poppler build swaps Boost versions and returns a nonzero status
# under `set -e`, stopping the job before aggregation begins.

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
output_dir="${JOST_CROSSFIT_OUTPUT_DIR:-$analysis_root/output}"
baseline_dir="${JOST_BASELINE_DIR:-$analysis_root/baseline}"
baseline_ntc="${JOST_BASELINE_NTC:-$baseline_dir/ntc_susie_max_pips.csv}"
baseline_topk="${JOST_BASELINE_TOPK:-$baseline_dir/top_k_accuracy.csv}"
raw_figure="${JOST_CROSSFIT_RAW_FIGURE:-$analysis_root/Figure5_AB_crossvalidated.raw.pdf}"
figure_path="${JOST_CROSSFIT_FIGURE:-$repo_dir/inst/manuscript/figures/Figure5_AB_crossvalidated.pdf}"
# The accepted density/Top-K Figure5 is assembled by jost_pip_distribution_tests.
# Keep this older two-panel workflow from replacing it on regeneration.
manuscript_figure="${JOST_MANUSCRIPT_FIGURE:-$repo_dir/inst/manuscript/figures/gwps_2panel_combined.pdf}"
png_path="${JOST_CROSSFIT_PNG:-$repo_dir/inst/manuscript/figures/Figure5_AB_crossvalidated.png}"
summary_path="${JOST_CROSSFIT_SUMMARY:-$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/summary.csv}"

Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/aggregate.R" \
  "$baseline_ntc" "$baseline_topk" "$asset_dir" "$output_dir" \
  "$raw_figure" "$summary_path"

mkdir -p "$(dirname "$figure_path")" "$(dirname "$manuscript_figure")"
gs -q -dSAFER -dBATCH -dNOPAUSE -sDEVICE=pdfwrite \
  -dCompatibilityLevel=1.4 -dPDFSETTINGS=/prepress -dAutoRotatePages=/None \
  -sOutputFile="$figure_path" "$raw_figure"
gs -q -dSAFER -dBATCH -dNOPAUSE -sDEVICE=nullpage "$figure_path"
cp "$figure_path" "$manuscript_figure"
pdftoppm -singlefile -png -r 180 "$figure_path" "${png_path%.png}"
if [ "$png_path" != "${manuscript_figure%.pdf}.png" ]; then
  cp "$png_path" "${manuscript_figure%.pdf}.png"
fi

echo "Final cross-validated figure: $figure_path"
echo "Manuscript figure: $manuscript_figure"
echo "PNG preview: $png_path"
