# Keep detailed source coverage in private Actions artifacts.
dir.create("coverage", showWarnings = FALSE)
cov <- covr::package_coverage(quiet = FALSE)
print(cov)
covr::to_cobertura(cov, filename = "coverage/cobertura.xml")
covr::report(cov, file = "coverage/index.html", browse = FALSE)
summary <- c(
  "## Test coverage",
  "",
  sprintf("Overall coverage: **%.2f%%**", covr::percent_coverage(cov)),
  "",
  "```text",
  capture.output(print(cov)),
  "```",
  "",
  "Download the **coverage-report** artifact for the HTML report and Cobertura XML."
)
writeLines(summary, "coverage/summary.md")
summary_path <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(summary_path)) cat(paste(summary, collapse = "\n"), "\n", file = summary_path, append = TRUE)
