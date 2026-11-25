# Keep detailed source coverage in private Actions artifacts.
dir.create("coverage", showWarnings = FALSE)
cov <- covr::package_coverage(quiet = FALSE)
print(cov)
covr::to_cobertura(cov, filename = "coverage/cobertura.xml")
covr::report(cov, file = "coverage/index.html", browse = FALSE)
lines <- covr::tally_coverage(cov)
by_file <- split(lines$value, lines$filename)
file_rows <- vapply(names(by_file), function(filename) {
  values <- by_file[[filename]]
  sprintf("| `%s` | %.2f%% | %d / %d |", filename,
          100 * mean(values > 0), sum(values > 0), length(values))
}, character(1))
summary <- c(
  "## Test coverage",
  "",
  sprintf("Overall coverage: **%.2f%%**", covr::percent_coverage(cov)),
  "",
  "| File | Coverage | Covered lines |",
  "| --- | ---: | ---: |",
  file_rows,
  "",
  "Download the **coverage-report** artifact for the HTML report and Cobertura XML."
)
writeLines(summary, "coverage/summary.md")
summary_path <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(summary_path)) cat(paste(summary, collapse = "\n"), "\n", file = summary_path, append = TRUE)
