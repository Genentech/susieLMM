#!/bin/bash
set -euo pipefail
cd /cv/home/chub9/R/dev/susielmm
script_dir=inst/manuscript/simulations/pc_control_comparison
records="$script_dir/submitted_jobs.tsv"
if [ -e "$records" ]; then
  printf 'Submission record exists: %s; inspect existing jobs before resubmitting.\n' "$records" >&2
  exit 1
fi
printf 'figure\tstage\tjob_id\n' > "$records"
for figure_num in 2 4; do
  logs="inst/manuscript/simulations/results/figure${figure_num}_pc_susie_30/logs"
  mkdir -p "$logs"
  if [ "$figure_num" = 2 ]; then
    cores=1; memory=4G; duration=02:00:00
  else
    cores=4; memory=32G; duration=06:00:00
  fi
  pilot=$(sbatch --parsable --ntasks=1 --cpus-per-task="$cores" --mem="$memory" \
    --time="$duration" --job-name="fig${figure_num}-pc-check" \
    --output="$logs/pilot-%j.out" "$script_dir/job.sh" "$figure_num")
  printf '%s\tpilot\t%s\n' "$figure_num" "$pilot" | tee -a "$records"
  array=$(sbatch --parsable --ntasks=1 --cpus-per-task="$cores" --mem="$memory" \
    --time="$duration" --array="2-100" --dependency="afterok:$pilot" \
    --job-name="fig${figure_num}-pc-susie" --output="$logs/array-%A_%a.out" \
    "$script_dir/job.sh" "$figure_num")
  printf '%s\tarray\t%s\n' "$figure_num" "$array" | tee -a "$records"
  plot=$(sbatch --parsable --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 \
    --dependency="afterok:$array" --job-name="fig${figure_num}-pc-plot" \
    --output="$logs/aggregate-%j.out" "$script_dir/job.sh" "$figure_num" aggregate)
  printf '%s\tplot\t%s\n' "$figure_num" "$plot" | tee -a "$records"
done
