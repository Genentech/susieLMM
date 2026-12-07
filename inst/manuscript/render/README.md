# Redrawing the figures

From `inst/manuscript`, run `bash render/render.sh`. It writes the six main figures and the covariance-misspecification supplement to `build/figures/`. For another run, supply a new output directory, for example `bash render/render.sh build/second-render`.

You need Bash, R with Cairo graphics support, TeX with pdfLaTeX (standalone, TikZ, graphicx and Helvetica), Poppler (`pdftoppm` and `pdftotext`), and either `sha256sum` or `shasum` for checking the inputs. The paper figures were rendered with R 4.5.2. Install the plotting packages in R with:

```r
install.packages(c("ggplot2", "gtable", "patchwork", "ggrepel", "scales", "dplyr", "tidyr"))
```

| Figure | What supplies the plotted values |
|---|---|
| 1 | [Network and heatmap inputs](inputs/figure1/). Panels D and E reuse the original simulated PIP plots as vector graphics. |
| 2 | [Four-method simulation summary](../simulations/figure2/summary.csv) and [example covariance matrices](inputs/figure2/). |
| 3 | [Five-method simulation summary](inputs/figure3/summary.csv), including PC-SuSiE. |
| 4 | [Power and FDR across sample sizes](../simulations/figure4/summary.csv). The script draws panel A from the block sizes and correlations in the simulation design. |
| 5 | [Maximum-PIP densities, credible-set histogram, and target rankings](inputs/figure5/). Each histogram row counts controls with a given number of returned sets for one method. These counts determine both the bars and the method totals in the legend. |
| 6 | [Drug-pair retrieval, dose outcomes, and recurrent genes](inputs/figure6/summary/). |
| Covariance misspecification | [Simulation summary across covariance perturbations](../simulations/covariance_misspecification/summary.csv). |

The [input manifest](input_provenance.json) records where the summaries came from. For the remaining supplementary figures, see the [five-drug plot](../real_data_examples/figure6_revision/plot_five_drugs.R), [covariance validation](../real_data_examples/covariance_validation/), and [control correlation plots](../real_data_examples/plot_control_correlations.R).
