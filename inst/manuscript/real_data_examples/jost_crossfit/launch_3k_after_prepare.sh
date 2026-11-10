#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-3k-launch-%j.out
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --job-name=jost-3k-launch
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit_3k_k5}"
asset_dir="${JOST_CROSSFIT_ASSET_DIR:-$analysis_root/assets}"
n_ntc_chunks=$(sed -n '1p' "$asset_dir/n_chunks.txt")
n_positive_chunks=$(sed -n '1p' "$asset_dir/n_positive_chunks.txt")

for value in "$n_ntc_chunks" "$n_positive_chunks"; do
  case "$value" in
    ''|*[!0-9]*) echo "Invalid positive integer: $value" >&2; exit 1 ;;
  esac
done

ntc_job=$(sbatch --parsable \
  --array="1-${n_ntc_chunks}" \
  --export=ALL \
  "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/worker_job.sh")
positive_job=$(sbatch --parsable \
  --array="1-${n_positive_chunks}" \
  --export=ALL \
  "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/positive_worker_job.sh")
aggregate_job=$(sbatch --parsable \
  --dependency="afterok:${ntc_job}:${positive_job}" \
  --export=ALL \
  "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/aggregate_3k_job.sh")

echo "3,000-gene NTC array job: $ntc_job"
echo "3,000-gene positive-control array job: $positive_job"
echo "3,000-gene aggregation job: $aggregate_job"
