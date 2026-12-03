# =============================================================================
# 00_install_packages.R — install the R packages required by scripts 01–05
# Usage: Rscript scripts/00_install_packages.R
# =============================================================================
cran <- c("vegan", "circlize", "dplyr", "tidyr", "tibble", "readr",
          "ggplot2", "patchwork")
missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran))
  install.packages(missing_cran, repos = "https://cloud.r-project.org")

if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("ComplexHeatmap", update = FALSE, ask = FALSE)
}

for (p in c(cran, "ComplexHeatmap"))
  message(sprintf("%-15s %s", p, as.character(packageVersion(p))))
