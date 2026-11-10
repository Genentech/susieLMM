#!/usr/bin/env python3
"""Regenerate the accepted Main/Supplement from checked-in plotting inputs."""
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New output directory')
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists():
        raise SystemExit(f'Use a new output directory: {out}')
    provenance = json.loads((ROOT / 'SOURCE_PROVENANCE.json').read_text())
    for name, expected in provenance['reference_inputs'].items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise SystemExit(f'Frozen input checksum mismatch: {name}')
    shutil.copytree(ROOT / 'reference_inputs', out)
    for name in ('draft_figures.py', 'report_helpers.py', 'build_draft_figure_report.py',
                 'DRAFT_FIGURE_CAPTIONS.md', 'SOURCE_PROVENANCE.json'):
        shutil.copy2(ROOT / name, out / name)
    for choice in ('control_covariance', 'two_methods'):
        command = [sys.executable, str(out / 'draft_figures.py'), '--workflow', str(out),
                   '--output', str(out / 'draft_figures' / choice)]
        if choice == 'two_methods':
            command.append('--main-only')
        subprocess.run(command, check=True)
    subprocess.run([sys.executable, str(out / 'build_draft_figure_report.py')], check=True)
    figures = out / 'figure_parts'
    figures.mkdir()
    for folder, source, dest in [('two_methods', 'Main_Figure_draft', 'Gene_toy_main'),
                                 ('control_covariance', 'Sup_Figure_1_draft', 'Gene_toy_supplement')]:
        for ext in ('png', 'pdf'):
            shutil.copy2(out / 'draft_figures' / folder / f'{source}.{ext}', figures / f'{dest}.{ext}')
    (out / 'render_checksums.json').write_text(json.dumps({
        str(p.relative_to(out)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(figures.iterdir())}, indent=2) + '\n')
    (out / 'FIGURES_COMPLETE').write_text('Regenerated from checksum-verified plotting inputs.\n')
    print(f'Figures: {figures}\nHTML: {out / "draft_figure_report.html"}')


if __name__ == '__main__':
    main()
