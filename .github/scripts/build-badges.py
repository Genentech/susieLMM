"""Publish aggregate CI status and coverage to the documentation site."""
import html
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

REPOSITORY = os.environ.get("GITHUB_REPOSITORY", "Genentech/susieLMM")
OUTPUT = Path("docs/badges")


def github_json(endpoint):
    return json.loads(subprocess.check_output(["gh", "api", endpoint], text=True))


def latest_run(workflow, filters=""):
    endpoint = f"repos/{REPOSITORY}/actions/workflows/{workflow}.yaml/runs"
    runs = github_json(f"{endpoint}?branch=main&event=push&per_page=1{filters}")["workflow_runs"]
    return runs[0] if runs else None


def wait_for_push_run(workflow, sha):
    print(f"Waiting for {workflow} on {sha}", flush=True)
    while True:
        run = latest_run(workflow, f"&head_sha={sha}")
        if run and run["status"] == "completed":
            return run
        time.sleep(30)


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
    if os.environ.get("GITHUB_EVENT_NAME") == "push":
        sha = os.environ["GITHUB_SHA"]
        check = wait_for_push_run("R-CMD-check", sha)
        coverage = wait_for_push_run("test-coverage", sha)
    else:
        check = latest_run("R-CMD-check")
        coverage = None
    if not check:
        message, color = "not run", "#9f9f9f"
    elif check["status"] != "completed":
        message, color = "running", "#007ec6"
    elif check["conclusion"] == "success":
        message, color = "passing", "#4c1"
    else:
        message, color = check["conclusion"] or "unknown", "#e05d44"
    badge("checks.svg", "build", message, color)

    # Keep the last successful measurement if this commit's coverage run failed.
    if not coverage or coverage["conclusion"] != "success":
        coverage = latest_run("test-coverage", "&status=success")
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
