# R/reporting.R
# HTML report generation
# Author: Shivani Patel

generate_report <- function(outdir, config) {
  rmd_file <- "scripts/report_template.Rmd"
  if (!file.exists(rmd_file)) {
    message("  Report template not found — skipping HTML report.")
    return(invisible(NULL))
  }
  tryCatch({
    rmarkdown::render(
      rmd_file,
      output_file = file.path(outdir, "hts_analysis_report.html"),
      params = list(outdir = outdir, config = config),
      quiet  = TRUE
    )
    cat("  Report written to:", file.path(outdir, "hts_analysis_report.html"), "\n")
  }, error = function(e) {
    message("  Report generation failed: ", e$message)
  })
}
