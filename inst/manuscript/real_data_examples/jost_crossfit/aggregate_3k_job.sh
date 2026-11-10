#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-3k-aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --partition=defq
#SBATCH --job-name=jost-3k-agg
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit_3k_k5}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
crossfit_output_dir="${JOST_CROSSFIT_OUTPUT_DIR:-$analysis_root/output}"
positive_output_dir="${JOST_POSITIVE_OUTPUT_DIR:-$analysis_root/positive_output}"
baseline_dir="${JOST_BASELINE_DIR:-$analysis_root/baseline}"
raw_figure="${JOST_CROSSFIT_RAW_FIGURE:-$analysis_root/Figure5_AB_crossvalidated_3k.raw.pdf}"
figure_path="${JOST_CROSSFIT_FIGURE:-$repo_dir/inst/manuscript/figures/Figure5_AB_crossvalidated_3k.pdf}"
png_path="${JOST_CROSSFIT_PNG:-$repo_dir/inst/manuscript/figures/Figure5_AB_crossvalidated_3k.png}"
comparison_copy="${JOST_COMPARISON_FIGURE:-$repo_dir/inst/manuscript/figures/gwps_2panel_combined_3k.pdf}"
summary_path="${JOST_CROSSFIT_SUMMARY:-$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/summary_3k.csv}"

Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/assemble_3k_baselines.R" \
  "$asset_dir" "$crossfit_output_dir" "$positive_output_dir" "$baseline_dir"

Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/aggregate.R" \
  "$baseline_dir/ntc_susie_max_pips.csv" \
  "$baseline_dir/top_k_accuracy.csv" \
  "$asset_dir" "$crossfit_output_dir" "$raw_figure" "$summary_path"

mkdir -p "$(dirname "$figure_path")" "$(dirname "$comparison_copy")"
gs -q -dSAFER -dBATCH -dNOPAUSE -sDEVICE=pdfwrite \
  -dCompatibilityLevel=1.4 -dPDFSETTINGS=/prepress -dAutoRotatePages=/None \
  -sOutputFile="$figure_path" "$raw_figure"
gs -q -dSAFER -dBATCH -dNOPAUSE -sDEVICE=nullpage "$figure_path"
cp "$figure_path" "$comparison_copy"
pdftoppm -singlefile -png -r 180 "$figure_path" "${png_path%.png}"

echo "Final 3,000-gene figure: $figure_path"
echo "PNG preview: $png_path"
echo "Summary: $summary_path"
