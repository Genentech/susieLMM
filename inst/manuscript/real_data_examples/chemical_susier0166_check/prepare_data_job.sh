#!/bin/bash
#SBATCH --output=/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/chemical_susier0166_check/prepare-%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128GB
#SBATCH --time=24:00:00
#SBATCH --account=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --qos=fdfm_caris_ben
#SBATCH --job-name=chem-data

set -euo pipefail

module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release

repo_dir=${SLURM_SUBMIT_DIR:-/cv/home/chub9/R/dev/susielmm}
if [ ! -f "$repo_dir/DESCRIPTION" ]; then
  repo_dir=/cv/home/chub9/R/dev/susielmm
fi

result_root=${CHEM_CHECK_ROOT:-/cv/scratch/u/chub9/susielmm/chemical_susier0166_check}
download_dir="$result_root/downloads"
rlib_dir="$result_root/Rlib"
data_dir="$result_root/data"
mkdir -p "$download_dir" "$rlib_dir" "$data_dir" "$result_root/results"

gwps_url=https://github.com/satijalab/rna-fingerprinting-data/releases/download/v1/gwps_0.0.0.9000.tar.gz
sciplex_url=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4150nnn/GSM4150378/suppl/GSM4150378_sciPlex3_K562_24hrs.RDS.gz
gwps_tar="$download_dir/gwps_0.0.0.9000.tar.gz"
sciplex_rds_gz="$download_dir/GSM4150378_sciPlex3_K562_24hrs.RDS.gz"
sciplex_rds="$download_dir/GSM4150378_sciPlex3_K562_24hrs.RDS"

if [ ! -s "$gwps_tar" ]; then
  curl --fail --location --retry 5 --retry-delay 10 --output "$gwps_tar" "$gwps_url"
fi
if [ ! -s "$sciplex_rds_gz" ]; then
  curl --fail --location --retry 5 --retry-delay 10 --output "$sciplex_rds_gz" "$sciplex_url"
fi

test "$(stat -c %s "$gwps_tar")" -gt 1000000000
test "$(stat -c %s "$sciplex_rds_gz")" -eq 555508050
sha256sum "$gwps_tar" "$sciplex_rds_gz" | tee "$data_dir/source_sha256.txt"

# GEO added an outer gzip layer around a file that was already gzipped. The
# second decompression exposes the ordinary R serialization header ("X\n").
if [ ! -s "$sciplex_rds" ]; then
  gzip -cd "$sciplex_rds_gz" | gzip -cd > "$sciplex_rds"
fi

if [ ! -f "$rlib_dir/gwps/DESCRIPTION" ]; then
  R CMD INSTALL --library="$rlib_dir" "$gwps_tar"
fi

Rscript - "$rlib_dir" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
library_path <- args[[1]]
.libPaths(c(library_path, .libPaths()))
needed <- c("spatstat.explore", "spatstat.geom")
missing <- needed[!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing)) {
  install.packages(
    missing,
    lib = library_path,
    repos = "https://cloud.r-project.org",
    Ncpus = 4L
  )
}
RS

Rscript "$repo_dir/inst/manuscript/real_data_examples/chemical_susier0166_check/prepare_data.R" \
  "$rlib_dir" \
  "$sciplex_rds" \
  "$data_dir/processed_data.rds"
