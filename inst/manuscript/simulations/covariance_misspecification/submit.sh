#!/bin/bash
set -euo pipefail
code_dir=$(cd "$(dirname "$0")" && pwd)
run_dir=${MISSPEC_RUN_DIR:?Set MISSPEC_RUN_DIR to a fresh scratch directory}
if [ -e "$run_dir/jobs.tsv" ]; then
  echo "Existing submission found; inspect jobs.tsv before resubmitting." >&2
  exit 1
fi
mkdir -p "$run_dir/code" "$run_dir/logs" "$run_dir/results"
cp "$code_dir/"*.R "$code_dir/"*.sh "$code_dir/README.md" "$run_dir/code/"
export MISSPEC_RUN_DIR="$run_dir"
sha256sum "$run_dir/code/"* > "$run_dir/CODE_SHA256SUMS"
pilot=$(sbatch --parsable --array=1,101,201,301 --output="$run_dir/logs/pilot-%A_%a.out" "$run_dir/code/job.sh")
audit=$(sbatch --parsable --dependency="afterok:$pilot" --output="$run_dir/logs/audit-%j.out" "$run_dir/code/job.sh" pilot_audit.R)
full=$(sbatch --parsable --dependency="afterok:$audit" --array=2-100,102-200,202-300,302-400 --output="$run_dir/logs/full-%A_%a.out" "$run_dir/code/job.sh")
finish=$(sbatch --parsable --dependency="afterany:$full" --output="$run_dir/logs/finish-%j.out" "$run_dir/code/finish.sh")
printf 'pilot\t%s\naudit\t%s\nfull\t%s\nfinish\t%s\n' "$pilot" "$audit" "$full" "$finish" > "$run_dir/jobs.tsv"
cat "$run_dir/jobs.tsv"
