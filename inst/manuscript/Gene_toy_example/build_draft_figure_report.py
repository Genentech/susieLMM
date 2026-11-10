#!/usr/bin/env python3
"""Offline review page for the initial main and supplementary figure candidates."""
import csv
import html
import markdown
from report_helpers import ROOT, CSS, figure, download, ASSETS


def main():
    out=ROOT/"draft_figures/two_methods"
    supp_out=ROOT/"draft_figures/control_covariance"
    if not all((folder/"FIGURES_READY").exists() for folder in (out,supp_out)):
        raise RuntimeError("Render the selected figure candidates first")
    captions=markdown.markdown((ROOT/"DRAFT_FIGURE_CAPTIONS.md").read_text())
    captions=captions.replace("<h1>","<h2>").replace("</h1>","</h2>")
    main_figure=figure(out/"Main_Figure_draft.png","Main Figure draft: A, three-module network; B, known and empirical covariance in a 2 × 2 grid; C, false discoveries among calibrated target calls.")
    supp=figure(supp_out/"Sup_Figure_1_draft.png","Supplementary Figure 1 draft (unchanged): A, baseline variation; B, additive mean shift with unchanged covariance; C, correct calls and null credible sets; D, the 3 × 3 recovery grid.")
    links=download(out/"main_metrics.csv","Main C metrics","text/csv;charset=utf-8")
    links+=download(supp_out/"recovery_curves.csv","Supplementary recovery curves","text/csv;charset=utf-8")
    links+=download(ROOT/"DRAFT_FIGURE_CAPTIONS.md","Figure captions","text/plain;charset=utf-8")
    page=f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Draft main and supplementary gene-network figures</title><style>{CSS}</style></head>
<body><header><div class="eyebrow">Initial manuscript figures · 22 October 2026</div><h1>Network covariance and perturbation inference</h1>
<p>Main Figure C: Pearson and SuSiE. Supplementary Figure 1 retains the original control-covariance comparison.</p></header>
<nav aria-label="Review navigation"><a href="#main">Main Figure</a><a href="#supp">Supplementary Figure 1</a><a href="#captions">Captions &amp; definitions</a></nav>
<main><aside class="note">These are draft candidates. Main C uses the same target-call definition for both methods;
false discoveries are counted among calls on the fixed 6:1 perturbed:null evaluation mix. The axis is labeled
“Network-driven gene–gene correlation”; its numerical parameter is h, not a pairwise correlation coefficient.</aside>
<section id="main">{main_figure}</section><section id="supp">{supp}</section><section id="captions">{captions}</section>
<div class="downloads">{links}</div><details><summary>Embedded asset checksums</summary><pre>{html.escape(chr(10).join(f'{v}  {k}' for k,v in sorted(ASSETS.items())))}</pre></details>
<footer>Standalone offline review: figures and PDF downloads are embedded. Existing manuscript figures are unchanged.</footer></main></body></html>'''
    path=ROOT/"draft_figure_report.html";path.write_text(page)
    print(f"Wrote {path} ({path.stat().st_size:,} bytes)")


if __name__=="__main__":main()
