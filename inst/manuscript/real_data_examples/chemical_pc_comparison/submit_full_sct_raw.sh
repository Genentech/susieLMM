#!/bin/sh

set -eu

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$script_dir/../../../.." && pwd)
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  echo "Could not locate the susieLMM repository" >&2
  exit 1
fi

cd "$repo_dir"
result_root=${CHEM_PC_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_pc_comparison}
processed_data=${CHEM_PROCESSED_DATA:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/data/processed_data.rds}
sciplex_data=${CHEM_SCIPLEX_RDS:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/downloads/GSM4150378_sciPlex3_K562_24hrs.RDS}
gwps_lib=${CHEM_GWPS_RLIB:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}
official_job=${CHEM_OFFICIAL_JOB:-}

test -s "$processed_data"
test -s "$sciplex_data"
test -s "$result_root/summary/all_drug_mappings.csv"
test -d "$gwps_lib/spatstat.utils"

export_values="ALL,CHEM_PC_ROOT=$result_root,CHEM_PROCESSED_DATA=$processed_data,CHEM_SCIPLEX_RDS=$sciplex_data,CHEM_GWPS_RLIB=$gwps_lib"
prepare_job=$(sbatch \
  --parsable \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/prepare_full_sct_raw_job.sh)
fit_job=$(sbatch \
  --parsable \
  --dependency="afterok:$prepare_job" \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/full_sct_raw_array_job.sh)
aggregate_job=$(sbatch \
  --parsable \
  --dependency="afterok:$fit_job" \
  --export="$export_values" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_full_sct_raw_job.sh)

matched_exports="$export_values,CHEM_OFFICIAL_MAPPING=$result_root/full_sct_raw/summary/all_drug_mappings_full_sct_raw.csv,CHEM_OFFICIAL_SUMMARY=$result_root/full_sct_raw/three_method_summary,CHEM_OFFICIAL_FIGURE=$repo_dir/inst/manuscript/figures/Figure6A_three_method_full_sct.pdf,CHEM_OFFICIAL_COMBINED_FIGURE=$repo_dir/inst/manuscript/figures/Figure6.pdf"
if [ -n "$official_job" ]; then
  matched_dependency="afterok:$aggregate_job:$official_job"
elif [ -s "$result_root/official/official_pipeline.rds" ]; then
  matched_dependency="afterok:$aggregate_job"
else
  echo "Set CHEM_OFFICIAL_JOB or first create official/official_pipeline.rds" >&2
  exit 1
fi
matched_job=$(sbatch \
  --parsable \
  --dependency="$matched_dependency" \
  --export="$matched_exports" \
  inst/manuscript/real_data_examples/chemical_pc_comparison/aggregate_official_job.sh)

echo "Submitted full-object SCT preparation job $prepare_job"
echo "Submitted dependent 752-fit raw-method array job $fit_job"
echo "Submitted dependent raw-method aggregation job $aggregate_job"
echo "Submitted preprocessing-matched three-method Figure 6A job $matched_job"
