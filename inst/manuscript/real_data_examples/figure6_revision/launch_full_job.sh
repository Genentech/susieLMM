#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --job-name=fig6-launch
#SBATCH --output=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/logs/launch-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
revision_root=/cv/scratch/u/chub9/susielmm/figure6_revision_20260911
script_dir=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision
Rscript "$script_dir/check_pilot.R" "$revision_root"
: "${FIG6_VALIDATION_ARRAY:?Set the validation array job ID}"
remaining=2-69,71-138,140-207,209-276,278-345,347-414,416-483,485-552,554-621,623-690,692-751
fit_job=$(sbatch --parsable --array="$remaining" "$script_dir/worker_job.sh")
aggregate_job=$(sbatch --parsable --dependency="afterok:$fit_job:$FIG6_VALIDATION_ARRAY" "$script_dir/aggregate_job.sh")
printf '%s\n' "full_fit=$fit_job" "aggregate=$aggregate_job" > "$revision_root/final_jobs.txt"
cat "$revision_root/final_jobs.txt"
