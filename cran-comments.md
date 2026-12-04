## Submission

These notes record checks for the 0.0.18 candidate for the first CRAN submission.
Update the results for the selected tarball before submission.

The package extends the Sum of Single Effects framework to correlated
observations using a supplied covariance matrix, with variance-component
estimation, predictions, and row-level attribution diagnostics.

## Check results

Checked on 2026-11-25 using one source tarball built with R 4.6.2 on Ubuntu.
All three environments ran R CMD check --as-cran with incoming checks,
suggested dependencies, and PDF-manual generation enabled:

| Environment | Errors | Warnings | NOTEs |
|---|---:|---:|---:|
| Ubuntu 26.04.1, R 4.6.2 | 0 | 0 | 1 |
| Ubuntu 26.04.1, R-devel (2026-11-24 r90980) | 0 | 0 | 1 |
| Windows Server 2022, R-devel (2026-11-17 r90926 ucrt) | 0 | 0 | 1 |

The only NOTE in each environment is:

    New submission

All 166 test expectations pass, and PDF-manual creation and HTML-help
validation pass in each environment. The example takes approximately
0.02 seconds on Linux R release.

Supplemental CI checks also pass on macOS R release, Windows R release, and
Linux R oldrel-1. These supplemental checks omit PDF-manual generation.

There are no CRAN reverse dependencies because this is a new package.

## Package contents and support

Documentation and support information are available at
<https://genentech.github.io/susieLMM/>. Package dependencies are available
from CRAN or included with R.

Website articles, the GitHub README, manuscript materials, and analysis data
are excluded from the source package. Function documentation and a runnable
example are included. Bug reports can be sent to the maintainer using the
email contact on the public support page.
