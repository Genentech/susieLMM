"""Publish only aggregate CI status and coverage, never private source reports."""
import html
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

REPOSITORY = os.environ.get("GITHUB_REPOSITORY", "Genentech/susieLMM")
OUTPUT = Path("docs/badges")


def github_json(endpoint):
    return json.loads(subprocess.check_output(["gh", "api", endpoint], text=True))


def badge(filename, label, message, color):
    left = max(36, round(len(label) * 6.5 + 12))
    right = max(40, round(len(message) * 6.5 + 12))
    width = left + right
    title = html.escape(f"{label}: {message}")
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="20" role="img" aria-label="{title}">
<title>{title}</title>
<linearGradient id="s" x2="0" y2="100%"><stop offset="0" stop-color="#bbb" stop-opacity=".1"/><stop offset="1" stop-opacity=".1"/></linearGradient>
<clipPath id="r"><rect width="{width}" height="20" rx="3" fill="#fff"/></clipPath>
<g clip-path="url(#r)"><path fill="#555" d="M0 0h{left}v20H0z"/><path fill="{color}" d="M{left} 0h{right}v20H{left}z"/><path fill="url(#s)" d="M0 0h{width}v20H0z"/></g>
<g fill="#fff" text-anchor="middle" font-family="Verdana,Geneva,DejaVu Sans,sans-serif" font-size="11">
<text x="{left / 2}" y="15" fill="#010101" fill-opacity=".3">{html.escape(label)}</text>
<text x="{left / 2}" y="14">{html.escape(label)}</text>
<text x="{left + right / 2}" y="15" fill="#010101" fill-opacity=".3">{html.escape(message)}</text>
<text x="{left + right / 2}" y="14">{html.escape(message)}</text>
</g></svg>
'''
    (OUTPUT / filename).write_text(svg)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    badge("docs.svg", "docs", "latest", "#007ec6")
    prefix = f"repos/{REPOSITORY}/actions/workflows"
    # Display the current main-branch check, including failures and in-progress runs.
    checks = github_json(f"{prefix}/R-CMD-check.yaml/runs?branch=main&event=push&per_page=1")["workflow_runs"]
    check = checks[0] if checks else None
    if not check:
        message, color = "not run", "#9f9f9f"
    elif check["status"] != "completed":
        message, color = "running", "#007ec6"
    elif check["conclusion"] == "success":
        message, color = "passing", "#4c1"
    else:
        message, color = check["conclusion"] or "unknown", "#e05d44"
    badge("checks.svg", "build", message, color)

    # Coverage represents the latest successful measurement on main. Detailed
    # HTML/source coverage stays in the private artifact, not in the Pages site.
    runs = github_json(f"{prefix}/test-coverage.yaml/runs?branch=main&event=push&status=success&per_page=1")["workflow_runs"]
    coverage = runs[0] if runs else None
    percentage = None
    if coverage:
        with tempfile.TemporaryDirectory(prefix="susielmm-badge-") as directory:
            subprocess.run([
                "gh", "run", "download", str(coverage["id"]),
                "--repo", REPOSITORY, "--name", "coverage-report", "--dir", directory,
            ], check=True)
            summary = (Path(directory) / "summary.md").read_text()
        match = re.search(r"Overall coverage:\s*\*\*([0-9]+(?:\.[0-9]+)?)%\*\*", summary)
        if not match:
            raise ValueError("Coverage artifact has no measured percentage")
        percentage = float(match.group(1))
        if not 0 <= percentage <= 100:
            raise ValueError("Invalid coverage percentage")
        color = "#4c1" if percentage >= 80 else "#dfb317"
        badge("coverage.svg", "coverage", f"{percentage:.2f}%", color)
    else:
        badge("coverage.svg", "coverage", "not measured", "#9f9f9f")
    # Small provenance record lets the published figures be traced to their runs.
    metadata = {
        "checks": {key: check.get(key) for key in ("html_url", "head_sha", "status", "conclusion")} if check else None,
        "coverage": {"percent": percentage, "run_url": coverage["html_url"], "commit": coverage["head_sha"]} if coverage else None,
    }
    (OUTPUT / "status.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata))


if __name__ == "__main__":
    main()
