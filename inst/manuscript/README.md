# Reproducing the susieLMM paper

[main.tex](main.tex) contains the paper and [supp.tex](supp.tex) contains the supplement.
The [figure PDFs](figures/) and [table of chemical perturbation results](Supplementary_Table_1_All_Drugs.csv) are ready to view.

Run the commands below from `inst/manuscript`.

| To | Run | Output |
|---|---|---|
| Build the paper and supplement using the included figures | `bash build.sh` | `build/paper/main.pdf` and `supp.pdf` in the same directory |
| Redraw Figures 1–6 and the covariance-misspecification figure from the included summaries | `bash render/render.sh` | `build/figures/` |

The paper build needs Bash and a LaTeX installation with pdfLaTeX and BibTeX.
The figure command also needs R and the plotting dependencies listed in the [figure guide](render/README.md).
Both commands work from a shell on a workstation or a cluster.

## How the results were produced

The [simulation workflows](simulations/) cover Figures 2–4. The analyses of experimental data are in [real_data_examples/](real_data_examples/), including the [Jost CRISPRi analysis](real_data_examples/jost_crossfit/) for Figure 5 and the [chemical screen](real_data_examples/figure6_revision/) for Figure 6. Rerunning model fits requires the original inputs and package versions described in those workflows. Some historical batch scripts use the authors’ cluster settings.
