#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_pc_comparison/official-aggregate-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=01:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-rnaf-aggregate

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
mapping_path=${CHEM_OFFICIAL_MAPPING:-$result_root/summary/all_drug_mappings.csv}
summary_dir=${CHEM_OFFICIAL_SUMMARY:-$result_root/official/summary}
figure_path=${CHEM_OFFICIAL_FIGURE:-$repo_dir/inst/manuscript/figures/Figure6A_three_method_comparison.pdf}
combined_figure_path=${CHEM_OFFICIAL_COMBINED_FIGURE:-}

aggregate_args=(
  "$mapping_path"
  "$result_root/official/official_pipeline.rds"
  "$summary_dir"
  "$figure_path"
)
if [ -n "$combined_figure_path" ]; then
  aggregate_args+=("$combined_figure_path")
fi

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_official.R" \
  "${aggregate_args[@]}"
