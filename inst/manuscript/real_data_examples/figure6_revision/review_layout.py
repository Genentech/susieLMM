#!/usr/bin/env python3
"""Render the adopted chemical figures in the compiled manuscript for review."""
import os
from pathlib import Path
import sys
import subprocess

assert os.environ.get("SLURM_JOB_ID"), "Use a Slurm allocation"
manuscript, output = map(Path, sys.argv[1:])
output.mkdir(parents=True, exist_ok=True)
checks = {
    "main": ["susieLMM offers a middle ground between SuSiE and RNA Fingerprinting",
             "Cross-modality perturbation mapping in a chemical screen"],
    "supp": ["Dose-dependent support for previously highlighted drug"]}
for stem, phrases in checks.items():
    pdf = manuscript / f"{stem}.pdf"
    texts = subprocess.check_output(["pdftotext", str(pdf), "-"], text=True).split("\f")
    if not texts[-1].strip():
        texts.pop()
    print(stem, "pages", len(texts))
    pages = set()
    for phrase in phrases:
        hits = [i for i, text in enumerate(texts)
                if phrase in " ".join(text.split())]
        assert len(hits) == 1, (stem, phrase, hits)
        pages.update(hits)
    for i in sorted(pages):
        text = texts[i]
        assert "??" not in text, (stem, i+1, "unresolved reference")
        target = output / f"{stem}_page_{i+1:02d}"
        subprocess.run(["pdftoppm", "-f", str(i+1), "-l", str(i+1), "-singlefile",
                        "-scale-to", "1600", "-png", str(pdf), str(target)], check=True)
        print(target.with_suffix(".png"))
