#!/usr/bin/env Rscript
#SBATCH --job-name=get_data_CH2025
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker
#SBATCH --partition=cpu-invest
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=6G
#SBATCH --output=ubelix_logs/get_CH2025_%j.log

# Download the Climate CH2025 files via the STAC API into <working directory>/data-raw/CH2025/
#   DAILY_GRIDDED/  all NetCDF files (DAILY-GRIDDED)
#   DAILY_LOCAL/    csv files (DAILY-LOCAL) of the stations used for the radiation models, and the station metadata
# every file is checked against its sha256 checksum; files already on disk are skipped
# outputs: data-raw/CH2025/DAILY_GRIDDED/, data-raw/CH2025/DAILY_LOCAL/

library(jsonlite)
options(timeout = 7200)     # seconds allowed per download

stations <- c(
  "abo", "aig", "alt", "bas", "ber", "bus", "cdf", "cgi", "cha", "chu",
  "cim", "com", "cov", "dav", "dis", "dol", "eng", "evo", "fah", "fre",
  "gla", "grh", "gsb", "gue", "gut", "gve", "int", "klo", "lug", "luz",
  "mag", "mls", "mve", "nap", "neu", "otl", "pay", "pil", "pio", "plf",
  "puy", "reh", "rob", "roe", "rue", "sae", "sam", "sbe", "sbo", "scu", "sha",
  "sio", "sma", "stg", "tae", "ulr", "vad", "vis", "wae", "wfj", "wyn", 
  "zer"
)

# all file urls of a collection. listing is split into pages
list_urls <- function(collection) {
  url  <- paste0("https://data.geo.admin.ch/api/stac/v0.9/collections/ch.meteoschweiz.",
                 collection, "/items")
  urls <- character(0)
  while (!is.null(url)) {
    resp <- fromJSON(url, simplifyVector = FALSE)
    urls <- c(urls, unlist(lapply(resp$features, function(f) lapply(f$assets, `[[`, "href"))))
    nxt  <- Filter(function(l) l$rel == "next", resp$links)
    url  <- if (length(nxt) > 0) nxt[[1]]$href
  }
  unname(urls)
}

# download to .part file, keep it only if checksum matches; returns failed urls
download_all <- function(urls, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  message(length(urls), " files for ", dir)
  failed <- character(0)
  for (url in urls) {
    dest <- file.path(dir, basename(url))
    tmp  <- paste0(dest, ".part")
    if (file.exists(dest)) next
    message("Downloading ", basename(url))
    ok <- tryCatch({
      download.file(url, tmp, mode = "wb", method = "libcurl", quiet = TRUE)
      sha <- sub(" .*", "", system2("sha256sum", shQuote(tmp), stdout = TRUE))
      any(grepl(paste0("^x-amz-meta-sha256: *", sha), curlGetHeaders(url), ignore.case = TRUE))
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) file.rename(tmp, dest) else failed <- c(failed, url)
  }
  failed
}

gridded <- grep("\\.nc$", list_urls("ogd-climate-scenarios-ch2025-grid"), value = TRUE)
local   <- grep(paste0("ch2025_(", paste(stations, collapse = "|"), ")_.*\\.csv$"),
                list_urls("ogd-climate-scenarios-ch2025"), value = TRUE)
meta    <- "https://rgw.cscs.ch/mchogd:cscs.meteoswiss.ogd.climate/ogd-climate-scenarios-ch2025/ogd-climate-scenarios-ch2025_meta_stations.csv"

failed <- c(download_all(gridded, file.path("data-raw", "CH2025", "DAILY_GRIDDED")),
            download_all(c(local, meta), file.path("data-raw", "CH2025", "DAILY_LOCAL")))

if (length(failed) > 0) stop(length(failed), " failed, resubmit:\n", paste(failed, collapse = "\n"))
message("Done.")
