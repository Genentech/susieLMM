#!/bin/bash
#SBATCH --account=fdfm_caris_ben
#SBATCH --qos=fdfm_caris_ben
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=susielmm-manuscript
#SBATCH --output=/cv/home/chub9/scripts/joblogs/susielmm-manuscript-%j.out
set -euo pipefail
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
repo_dir="${SUSIELMM_REPO_DIR:-/cv/home/chub9/R/dev/susielmm}"
build_dir="/cv/scratch/u/chub9/susielmm/manuscript_build/tex_build_$SLURM_JOB_ID"
mkdir -p "$build_dir"
cp "$repo_dir/inst/manuscript/main.tex" "$repo_dir/inst/manuscript/supp.tex" \
   "$repo_dir/inst/manuscript/references.bib" "$repo_dir/inst/manuscript/bc_template.sty" "$build_dir/"
ln -s "$repo_dir/inst/manuscript/figures" "$build_dir/figures"
cd "$build_dir"
pdflatex -interaction=nonstopmode -halt-on-error supp.tex > supp-pass1.txt
bibtex supp > supp-bibtex.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex > main-pass1.txt
bibtex main > main-bibtex.txt
pdflatex -interaction=nonstopmode -halt-on-error supp.tex > supp-pass2.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex > main-pass2.txt
pdflatex -interaction=nonstopmode -halt-on-error supp.tex > supp-pass3.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex > main-pass3.txt
cp main.pdf "$repo_dir/inst/manuscript/main.pdf"
cp supp.pdf "$repo_dir/inst/manuscript/supp.pdf"
printf 'Built manuscript and supplement in %s\n' "$build_dir"
