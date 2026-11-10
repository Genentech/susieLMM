#!/bin/bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
: "${JOST_PC_ROOT:?Set a new isolated scratch directory}"
covariance_root=/cv/scratch/u/chub9/susielmm/jost_covariance_20260928T205222Z_v2
if [[ -e "$JOST_PC_ROOT" ]]; then
  echo "Refusing to reuse an existing analysis directory" >&2
  exit 1
fi
mkdir -p "$JOST_PC_ROOT"/{code,Rlib,logs,assets,baseline,results,summary,figures}
cp "$script_dir"/*.R "$script_dir/job.sh" "$script_dir/README.md" "$JOST_PC_ROOT/code/"
cp -a "$covariance_root/Rlib/susieR" "$JOST_PC_ROOT/Rlib/"
for name in cell_manifest ntc_fold_manifest chunks; do
  cp "$covariance_root/assets/$name.rds" "$JOST_PC_ROOT/assets/"
done
for name in paired_ntc_summary top_k_accuracy ntc_credible_set_comparison; do
  cp "$covariance_root/summary/$name.csv" "$JOST_PC_ROOT/baseline/"
done
sha256sum "$JOST_PC_ROOT/code/"*.R "$JOST_PC_ROOT/baseline/"*.csv "$JOST_PC_ROOT/assets/"*.rds > "$JOST_PC_ROOT/inputs_sha256.txt"
job="$JOST_PC_ROOT/code/job.sh"
printf 'stage\tjob_id\n' > "$JOST_PC_ROOT/submission.tsv"
prepare=$(sbatch --parsable --export=ALL --array=1-6 --cpus-per-task=4 --mem=12G --time=02:00:00 \
  --job-name=jost-pc-prep --output="$JOST_PC_ROOT/logs/prepare-%A_%a.out" "$job" prepare)
printf 'prepare\t%s\n' "$prepare" >> "$JOST_PC_ROOT/submission.tsv"
fits=$(sbatch --parsable --export=ALL --dependency="afterok:$prepare" \
  --array=1-1618 --cpus-per-task=1 --mem=4G --time=04:00:00 \
  --job-name=jost-pc-fit --output="$JOST_PC_ROOT/logs/fit-%A_%a.out" "$job" worker)
printf 'fits\t%s\n' "$fits" >> "$JOST_PC_ROOT/submission.tsv"
aggregate=$(sbatch --parsable --export=ALL --dependency="afterok:$fits" \
  --cpus-per-task=1 --mem=2G --time=00:15:00 \
  --job-name=jost-pc-plot --output="$JOST_PC_ROOT/logs/aggregate-%j.out" "$job" aggregate)
printf 'aggregate\t%s\n' "$aggregate" >> "$JOST_PC_ROOT/submission.tsv"
cat "$JOST_PC_ROOT/submission.tsv"
