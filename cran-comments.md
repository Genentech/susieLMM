## First submission

This is the first CRAN submission of susieLMM (version 0.0.21). It extends
the Sum of Single Effects framework to correlated observations using a
supplied covariance matrix. It estimates sparse regression effects and
variance components and provides predictions and row-level attribution
diagnostics.

## Check results

We built `susieLMM_0.0.21.tar.gz` on Ubuntu with R 4.6.2 on 2026-12-18.
We ran `R CMD check --as-cran` on the same source archive in each environment,
with incoming checks, suggested dependencies, and PDF manuals enabled.

| Environment | Errors | Warnings | NOTEs |
|---|---:|---:|---:|
| Ubuntu 26.04.1, R 4.6.2 | 0 | 0 | 1 |
| Ubuntu 26.04.1, R-devel (2026-12-15 r91103) | 0 | 0 | 1 |
| Windows Server 2022, R-devel (2026-12-17 r91109 ucrt) | 0 | 0 | 1 |

The only NOTE in each environment was “New submission”.

All 193 test expectations passed in each environment, along with the examples,
PDF manual generation, and HTML help validation.

Supplemental checks without PDF manuals also passed on macOS and Windows
with R release and on Linux with R oldrel-1.

## Package contents and support

The source package includes function documentation, a runnable example,
and a citation for the preprint. The website hosts the tutorials. The GitHub
README, manuscript materials, and analysis data are excluded from the archive.
All dependencies are available from CRAN or included with R.

- Documentation at <https://genentech.github.io/susieLMM/>
- Bug reports at <https://github.com/Genentech/susieLMM/issues>
