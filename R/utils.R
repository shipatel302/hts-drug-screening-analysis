# R/utils.R
# Shared utility functions
# Author: Shivani Patel

#' Check and install required packages
check_packages <- function() {
  required <- c("drc", "DESeq2", "ggplot2", "pheatmap", "dplyr",
                "tidyr", "readr", "ggrepel", "RColorBrewer",
                "optparse", "yaml", "scales", "tibble")
  bioc <- c("DESeq2", "apeglm", "BiocParallel")

  cran_missing <- setdiff(required, rownames(installed.packages()))
  bioc_missing <- setdiff(bioc, rownames(installed.packages()))

  if (length(cran_missing) > 0) {
    message("Installing CRAN packages: ", paste(cran_missing, collapse = ", "))
    install.packages(cran_missing, repos = "https://cloud.r-project.org")
  }

  if (length(bioc_missing) > 0) {
    message("Installing Bioconductor packages: ", paste(bioc_missing, collapse = ", "))
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(bioc_missing, ask = FALSE)
  }
}

#' Pretty print a section header
section <- function(title) {
  cat("\n", strrep("─", 55), "\n", sep = "")
  cat(" ", title, "\n")
  cat(strrep("─", 55), "\n", sep = "")
}

#' Save ggplot with consistent settings
save_plot <- function(p, path, width = 8, height = 6) {
  ggplot2::ggsave(path, plot = p, width = width, height = height,
                  device = tools::file_ext(path))
}
