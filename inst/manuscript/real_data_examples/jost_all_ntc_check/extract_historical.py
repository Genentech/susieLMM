"""Recover approximate NTC maxima from the preserved original vector figure.

These have no verified cell identifiers: only distributional comparisons with
new fits are permitted. This reads the existing SVG, not the user's screenshot.
"""
import csv
import os
from pathlib import Path
import re
import xml.etree.ElementTree as ET

root = Path(os.environ.get('JOST_ALL_NTC_ROOT', '/cv/scratch/u/chub9/susielmm/jost_all_ntc_check'))
source = Path('/cv/scratch/u/chub9/susielmm/jost_crossfit/baseline/Figure5_AB_baseline.svg')
colors = {'rgb(85.15625%, 37.304688%, 0.799561%)': 'SuSiE',
          'rgb(12.205505%, 47.093201%, 70.506287%)': 'susieLMM'}
values = {method: [] for method in colors.values()}
for element in ET.parse(source).getroot().iter('{http://www.w3.org/2000/svg}path'):
    a = element.attrib
    if (a.get('fill') in colors and a.get('stroke') == a['fill']
            and a.get('fill-opacity') == '0.502' and a.get('stroke-opacity') == '0.502'
            and a.get('stroke-width') == '9.00045' and a.get('d', '').count(' C ') == 4):
        match = re.match(r'M\s+([-0-9.]+)\s+([-0-9.]+)', a['d'])
        assert match is not None
        pip = (float(match.group(2)) - 853.133214) / (2612.048734 - 853.133214)
        values[colors[a['fill']]].append(min(1.0, max(0.0, pip)))
assert all(len(x) == 2110 for x in values.values())
root.mkdir(parents=True, exist_ok=True)
with (root / 'historical_maxima.csv').open('w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['method', 'max_pip'])
    for method, pips in values.items():
        w.writerows((method, pip) for pip in pips)
print('Recovered 2,110 approximate maxima per method from the old vector figure.')
