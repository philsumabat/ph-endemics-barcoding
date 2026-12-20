# One-time package setup for ph-endemics-barcoding
cran_pkgs <- c("dplyr", "tidyr", "stringr", "readr", "rentrez", "httr2", "jsonlite", "rredlist", "rvest", "xml2", "remotes", "ggplot2", "scales", "patchwork")
missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("rWCVP", quietly = TRUE)) {
  remotes::install_github("matildabrown/rWCVP")
}
if (!requireNamespace("rWCVPdata", quietly = TRUE)) {
  remotes::install_github("matildabrown/rWCVPdata")
}
