#!/usr/bin/env bash
set -euo pipefail
paper=$(cd "$(dirname "$0")" && pwd)
build_dir="${1:-$paper/build/paper}"
mkdir -p "$build_dir"
build_dir=$(cd "$build_dir" && pwd)
if [[ "$build_dir" == "$paper" ]]; then
  echo "Choose a build directory separate from the manuscript sources." >&2
  exit 1
fi
cp "$paper/main.tex" "$paper/supp.tex" \
   "$paper/references.bib" "$paper/bc_template.sty" "$build_dir/"
if [[ ! -e "$build_dir/figures" ]]; then
  ln -s "$paper/figures" "$build_dir/figures"
elif [[ ! "$build_dir/figures" -ef "$paper/figures" ]]; then
  echo "Build directory already contains figures from another source." >&2
  exit 1
fi
cd "$build_dir"
pdflatex -interaction=nonstopmode -halt-on-error supp.tex > supp-pass1.txt
bibtex supp > supp-bibtex.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex > main-pass1.txt
bibtex main > main-bibtex.txt
pdflatex -interaction=nonstopmode -halt-on-error supp.tex > supp-pass2.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex > main-pass2.txt
pdflatex -interaction=nonstopmode -halt-on-error supp.tex > supp-pass3.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex > main-pass3.txt
printf 'Built %s/main.pdf and %s/supp.pdf\n' "$build_dir" "$build_dir"
