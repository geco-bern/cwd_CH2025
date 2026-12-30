# Install all R packages needed to run the complete analysis (on UBELIX or locally)

use_pkgs <- c(
  "here",                       # paths relative to the project root
  "jsonlite",                   # CH2025 download (STAC API)
  "digest",                     # checksums of downloaded files
  "ncdf4",                      # NetCDF files
  "terra",                      # rasters and vectors
  "meteoland",                  # shortwave radiation at the top of the atmosphere
  "ranger",                     # random forests for Rg and Rn
  "dplyr",                      # data handling
  "ggplot2",                    # figures
  "scales",                     # axis labels
  "readr", "stringr", "tidyr",  # station overview (R/stations_overview_local.R)
  "ggrepel", "geodata",
  "remotes"                     # installation of cwd from GitHub
)

new_pkgs <- use_pkgs[!(use_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs, repos = "https://cloud.r-project.org")

# cwd R package for snow, PET and PCWD (Stocker, 2026)
if (!requireNamespace("cwd", quietly = TRUE)) remotes::install_github("geco-bern/cwd")
