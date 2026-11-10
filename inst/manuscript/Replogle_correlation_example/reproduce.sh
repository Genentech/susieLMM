#!/usr/bin/env bash
# Submit both figures from this self-contained manuscript bundle.
set -euo pipefail
if (( $# )); then
    echo "Usage: bash /path/to/Replogle_correlation_example/reproduce.sh" >&2
    exit 2
fi
bundle_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$bundle_root/logs"
for figure_name in figure48 supplement48; do
    figure_source="$bundle_root/$figure_name"
    [[ -f "$figure_source/render.R" && -f "$figure_source/inputs/manifest.csv" ]]
    figure_job=$(sbatch --parsable --account=aibt --qos=aibt \
        --chdir="$bundle_root" --output="$bundle_root/logs/${figure_name}-%j.log" \
        "$bundle_root/render_job.sh" "$figure_source" "$bundle_root/outputs/$figure_name")
    printf '%s: job %s; outputs: %s/outputs/%s/%s/figures/\n' \
        "$figure_name" "$figure_job" "$bundle_root" "$figure_name" "${figure_job%%;*}"
done
