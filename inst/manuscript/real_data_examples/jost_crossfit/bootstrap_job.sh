#!/bin/sh
#SBATCH --output=/cv/home/chub9/scripts/joblogs/jost-crossfit-bootstrap-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=24:00:00
#SBATCH --partition=himem
#SBATCH --job-name=jost-cf-data
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben

set -eu

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
analysis_root="${JOST_CROSSFIT_ROOT:-/cv/scratch/u/chub9/susielmm/jost_crossfit}"
download_dir="${JOST_DOWNLOAD_DIR:-$analysis_root/downloads}"
data_path="${JOST_DATA_PATH:-$analysis_root/data/jost_data.rds}"
gwps_library="${JOST_GWPS_LIBRARY:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check/Rlib}"

mkdir -p "$download_dir" "$(dirname "$data_path")"

base_url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132080/suppl"
for filename in \
  GSE132080_10X_matrix.mtx.gz \
  GSE132080_10X_barcodes.tsv.gz \
  GSE132080_10X_genes.tsv.gz \
  GSE132080_cell_identities.csv.gz
do
  destination="$download_dir/$filename"
  if [ -s "$destination" ] && gzip -t "$destination"; then
    echo "Validated existing download: $destination"
  else
    temporary="$destination.part"
    curl --fail --location --retry 5 --retry-delay 10 \
      --output "$temporary" "$base_url/$filename"
    gzip -t "$temporary"
    mv "$temporary" "$destination"
  fi
done

Rscript "$repo_dir/inst/manuscript/real_data_examples/jost_crossfit/bootstrap_data.R" \
  "$download_dir" "$gwps_library" "$data_path"
