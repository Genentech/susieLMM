#!/usr/bin/env python3

import csv
import os
import re
import sys
import xml.etree.ElementTree as ET


if len(sys.argv) != 3:
    raise SystemExit("Usage: extract_baseline.py <figure-svg> <output-dir>")

svg_path = os.path.realpath(sys.argv[1])
output_dir = sys.argv[2]
os.makedirs(output_dir, exist_ok=True)

namespace = "{http://www.w3.org/2000/svg}"
root = ET.parse(svg_path).getroot()

orange = "rgb(85.15625%, 37.304688%, 0.799561%)"
blue = "rgb(12.205505%, 47.093201%, 70.506287%)"


def first_xy(path_data):
    match = re.match(r"M\s+([-0-9.]+)\s+([-0-9.]+)", path_data)
    if match is None:
        raise ValueError("Could not extract the first path coordinate")
    return float(match.group(1)), float(match.group(2))


# Panel A uses a linear y scale whose major grid lines at PIP 0 and 1 are
# encoded at these exact pre-transform coordinates in the source figure.
panel_a_y0 = 853.133214
panel_a_y1 = 2612.048734
panel_a_scale = panel_a_y1 - panel_a_y0

susie_max_pips = []
for element in root.iter(namespace + "path"):
    attr = element.attrib
    if (
        attr.get("fill") == orange
        and attr.get("stroke") == orange
        and attr.get("fill-opacity") == "0.502"
        and attr.get("stroke-opacity") == "0.502"
        and attr.get("stroke-width") == "9.00045"
        and attr.get("d", "").count(" C ") == 4
    ):
        _, raw_y = first_xy(attr["d"])
        value = (raw_y - panel_a_y0) / panel_a_scale
        susie_max_pips.append(min(1.0, max(0.0, value)))

if len(susie_max_pips) != 2110:
    raise ValueError(
        f"Expected 2,110 standard-SuSiE NTC points; found {len(susie_max_pips)}"
    )

ntc_path = os.path.join(output_dir, "ntc_susie_max_pips.csv")
with open(ntc_path, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["max_pip_susie"])
    writer.writerows([[f"{value:.12g}"] for value in susie_max_pips])


# Panel B uses major grid lines at accuracy 0 and 0.1 with these exact
# pre-transform coordinates. The long colored paths contain K=1,...,200.
panel_b_y0 = 499.438671
panel_b_y01 = 1288.377263
panel_b_scale = (panel_b_y01 - panel_b_y0) / 0.1

curve_points = {"SuSiE": [], "susieLMM": []}
for element in root.iter(namespace + "path"):
    attr = element.attrib
    path_data = attr.get("d", "")
    if (
        attr.get("fill") in (orange, blue)
        and attr.get("stroke") == attr.get("fill")
        and attr.get("fill-opacity") == "1"
        and attr.get("stroke-opacity") == "1"
        and attr.get("stroke-width") == "9.00045"
        and path_data.count(" C ") == 4
    ):
        numbers = [
            float(value)
            for value in re.findall(
                r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", path_data
            )
        ]
        x_values = numbers[0::2]
        y_values = numbers[1::2]
        center_x = (min(x_values) + max(x_values)) / 2
        center_y = (min(y_values) + max(y_values)) / 2
        method = "SuSiE" if attr["fill"] == orange else "susieLMM"
        curve_points[method].append((center_x, center_y))

# Each method has 200 regularly spaced data points plus one legend point. The
# legend point is the only point that does not lie on the K-coordinate grid.
curve_x0 = 5217.6794955
curve_x200 = 8483.459109
curve_x_step = (curve_x200 - curve_x0) / 199
curves = {}
for method, points in curve_points.items():
    values_by_k = {}
    for center_x, center_y in points:
        k = round((center_x - curve_x0) / curve_x_step) + 1
        expected_x = curve_x0 + (k - 1) * curve_x_step
        if 1 <= k <= 200 and abs(center_x - expected_x) < 1:
            values_by_k[k] = (center_y - panel_b_y0) / panel_b_scale
    if set(values_by_k) != set(range(1, 201)):
        raise ValueError(f"Could not recover all 200 {method} curve points")
    curves[method] = [values_by_k[k] for k in range(1, 201)]

if any(value < 0 or value > 1 for values in curves.values() for value in values):
    raise ValueError("Recovered signal-recovery accuracy lies outside [0, 1]")

topk_path = os.path.join(output_dir, "top_k_accuracy.csv")
with open(topk_path, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["K", "Method", "Accuracy", "n"])
    for method in ("SuSiE", "susieLMM"):
        for k, value in enumerate(curves[method], start=1):
            writer.writerow([k, method, f"{value:.12g}", 14025])

print(f"Wrote {ntc_path}")
print(f"Wrote {topk_path}")
