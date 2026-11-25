# CRAN release preparation

The repository can remain private. CRAN submission would separately authorize
public distribution of the submitted source package; no submission is performed
by these workflows.

## Build and check the candidate

Run the **CRAN-preflight** workflow on the intended release commit. It builds the
source package on current R release and checks the same SHA-256-verified tarball
on Linux (R release and R-devel) and Windows (R-devel). Incoming checks, all
suggested dependencies, and PDF-manual generation are enabled. The regular
R-CMD-check workflow additionally covers macOS and the previous R release.

Download the private `cran-source` artifact for the source tarball, SHA-256,
file manifest, and build environment. The `cran-check-*` artifacts contain the
check logs, PDF manual, and check environments. Artifacts are retained for
90 days; preserve the selected candidate and reports locally before submitting.
Inspect all NOTEs even if the workflow is green: errors and warnings fail the
workflow, but NOTEs need human review.

For a local check with R, CRAN dependencies, and LaTeX installed:

```sh
R CMD build .
R CMD check --as-cran susieLMM_0.0.18.tar.gz
```

Run the check in a separate working directory to keep its output outside the
package. The release version is currently 0.0.18; a change to the version or any
packaged file requires rebuilding and rechecking the candidate.

## Packaging decisions

- DESCRIPTION links to public documentation and an email-based support section.
- The GitHub README retains its badge table and private Actions links, but is
  excluded from the source tarball to avoid inaccessible URLs in CRAN checks.
- Tutorials remain public website articles. Function help and a runnable fitting
  example are included in the package; a bundled vignette is optional.
- Manuscripts, analysis data, CI configuration, website outputs, and submission
  notes are excluded. The build job checks these exclusions.
- Authors@R credits Benjamin Chu as author/maintainer and Genentech, Inc. as
  copyright holder, matching LICENSE. The Description cites the original SuSiE
  method. R can generate the package citation from this metadata.
- No NEWS page is added.

## Before actual submission

1. Confirm the final version, contributor credits, permission to distribute the
   package, and that the maintainer email can receive CRAN correspondence.
2. Recheck name availability if submission is delayed. On 2026-11-25 no
   case-insensitive conflict was found in the current CRAN package index, CRAN
   archive, or Bioconductor 3.23 software, annotation, experiment, and workflow
   indexes.
3. Select the exact checked tarball and update `cran-comments.md` with its check
   results. Review every NOTE and any changed public URLs before submission.
4. Optionally run Win-builder after authorizing its external source upload.
   GitHub's Windows R-devel check is useful but is not a Win-builder result.
5. When ready to publish the package, upload the tarball and submission comments
   through the CRAN form, then confirm the maintainer email. Repository visibility
   is a separate choice.

References: [CRAN policies](https://cran.r-project.org/web/packages/policies.html),
[submission checklist](https://cran.r-project.org/web/packages/submission_checklist.html).
