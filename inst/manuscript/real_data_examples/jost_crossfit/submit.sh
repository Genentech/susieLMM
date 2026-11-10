#!/bin/sh
set -eu
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
mkdir -p /cv/home/chub9/scripts/joblogs "$analysis_root/exploration_output"
bootstrap=$(sbatch --parsable "$script_dir/bootstrap_job.sh")
prepare=$(sbatch --parsable --dependency="afterok:$bootstrap" "$script_dir/prepare_job.sh")
launch=$(sbatch --parsable --dependency="afterok:$prepare" "$script_dir/launch_after_prepare.sh")
printf '%s\n' "bootstrap=$bootstrap" "prepare=$prepare" "launch=$launch"
