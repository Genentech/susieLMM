# CRAN release preparation

The CRAN-preflight workflow builds and checks a candidate tarball. The maintainer
submits the selected tarball to CRAN separately.

## Build and check the candidate

Run the **CRAN-preflight** workflow on the intended release commit. It builds the
source package on current R release and checks the same SHA-256-verified tarball
on Linux (R release and R-devel) and Windows (R-devel). Incoming checks, all
suggested dependencies, and PDF-manual generation are enabled. The regular
R-CMD-check workflow additionally covers macOS and the previous R release.

Download the `cran-source` artifact for the source tarball, SHA-256,
file manifest, and build environment. The `cran-check-*` artifacts contain the
check logs, PDF manual, and check environments. Artifacts are retained for
90 days; preserve the selected candidate and reports locally before submitting.
Inspect all NOTEs even if the workflow is green: errors and warnings fail the
workflow, but NOTEs need human review.

For a local check with R, CRAN dependencies, and LaTeX installed:

```sh
R CMD build .
R CMD check --as-cran susieLMM_0.0.21.tar.gz
```

Run the check in a separate working directory to keep its output outside the
package. Rebuild and recheck the candidate whenever the version or a packaged
file changes.

## Packaging decisions

- DESCRIPTION links to the package website and GitHub Issues. It cites the
  original SuSiE method and the susieLMM preprint.
- GitHub reads `CITATION.cff` from the repository. The source archive excludes
  that file and includes `inst/CITATION` so `citation("susieLMM")` returns the
  preprint with its DOI. The preflight build checks both paths.
- The archive includes function help and a runnable example. Tutorials remain
  on the website. The build excludes the README, manuscript, analysis data,
  CI configuration, website outputs, and submission notes.
- Authors@R credits Benjamin Chu as author and maintainer and Genentech, Inc.
  as copyright holder, matching LICENSE.

## Release candidate

See [cran-comments.md](../cran-comments.md) for the check results to include
with the submission.

[Preflight run 50360444127](https://github.com/Genentech/susieLMM/actions/runs/50360444127)
built `susieLMM_0.0.21.tar.gz` from the package files in `aa96853`.
The SHA-256 of the checked archive is

```text
4ae12416c8c1ea181f108804452e2967eab2f6d5caf2c2e3f062aa6d77372e60
```

## Before actual submission

1. Confirm the final version, contributor credits, permission to distribute the
   package, and that the maintainer email can receive CRAN correspondence.
2. Recheck name availability if submission is delayed. On 2026-12-18 no
   case-insensitive conflict was found in the current CRAN package index, CRAN
   archive, or Bioconductor 3.24 and 3.25 software, annotation, experiment,
   and workflow indexes.
3. Select the exact checked tarball and update `cran-comments.md` with its check
   results. Review every NOTE and any changed public URLs before submission.
4. Optionally run Win-builder after authorizing its external source upload.
   GitHub's Windows R-devel check is useful but is not a Win-builder result.
5. When ready to publish the package, upload the tarball and submission comments
   through the CRAN form, then confirm the maintainer email.

References: [CRAN policies](https://cran.r-project.org/web/packages/policies.html),
[submission checklist](https://cran.r-project.org/web/packages/submission_checklist.html).
