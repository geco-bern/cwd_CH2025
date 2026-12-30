#!/usr/bin/env Rscript
#SBATCH --job-name=elevation
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker
#SBATCH --partition=cpu-invest
#SBATCH --time=01:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --output=ubelix_logs/elevation_%j.log

# Download DHM25 and resample elevation (LV03, 200 m) to CH2025 DAILY-GRIDDED files (LV95, 1 km)
# quality check: grid cells with climate data but no elevation
# outputs: data/elevation/elevation_1k_grid.tif (one layer "elv", elevation in m),
#          figures/mismatch_climate_vs_elevation.jpg, tables/mismatch_climate_vs_elevation.csv

library(terra)

# Paths
zip_url  <- "https://data.geo.admin.ch/ch.swisstopo.digitales-hoehenmodell_25/data.zip"
dir_dhm  <- file.path("data-raw", "DHM25")
dhm_file <- file.path(dir_dhm, "DHM200.asc")
pr_file  <- file.path("data-raw", "CH2025", "DAILY_GRIDDED",
                      "ogd-climate-scenarios-ch2025-grid_ch_pr_clmcom-cclm4-cccma_gwl1.5.nc")
out_file <- file.path("data", "elevation", "elevation_1k_grid.tif")
fig_file <- file.path("figures", "mismatch_climate_vs_elevation.jpg")
csv_file <- file.path("tables", "mismatch_climate_vs_elevation.csv")

for (d in c(dir_dhm, dirname(c(out_file, fig_file, csv_file)))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# Download and unzip DHM25
if (!file.exists(dhm_file)) {
  zip_file <- file.path(dir_dhm, "data.zip")
  download.file(zip_url, zip_file, mode = "wb", method = "libcurl", quiet = TRUE)
  sha <- sub(" .*", "", system2("sha256sum", shQuote(zip_file), stdout = TRUE))
  stopifnot("DHM25 checksum mismatch" = any(grepl(paste0("^x-amz-meta-sha256: *", sha),
                                                  curlGetHeaders(zip_url), ignore.case = TRUE)))
  unzip(zip_file, exdir = dir_dhm)
  unlink(zip_file)
}

# Read DHM25
dem_raw <- rast(dhm_file)
crs(dem_raw) <- "EPSG:21781"       # ASCII grid carries no CRS: DHM25 is in LV03
dem_raw[dem_raw < -100] <- NA      # nodata: values below lowest point in Switzerland

# Resample to CH2025 grid
# CRS LV03 -> LV95, mean of the 200 m cells within each 1 km cell
r0 <- rast(nrows = 240, ncols = 370, xmin = 2474000, xmax = 2844000,
           ymin = 1064000, ymax = 1304000, crs = "EPSG:2056")
dem <- project(dem_raw, r0, method = "average")
names(dem) <- "elv"

print(global(dem, c("min", "max", "mean"), na.rm = TRUE))  # expect ~200-4500 m
writeRaster(dem, out_file, overwrite = TRUE)

# Quality check
# cells with CH2025 data (first layer of a CH2025 file) but no elevation
ok_pr    <- !is.na(rast(pr_file, lyrs = 1))
mismatch <- ok_pr & is.na(dem)
write.csv(data.frame(n_cells = global(mismatch, "sum")$sum), csv_file, row.names = FALSE)

# coverage map: 1 = elevation only, 2 = CH2025 data and elevation, 3 = CH2025 data, no elevation
cover <- ifel(mismatch, 3, ifel(ok_pr, 2, ifel(is.na(dem), NA, 1)))
cols  <- c("grey80", "lightgreen", "firebrick")

jpeg(fig_file, width = 1800, height = 1300, res = 200, type = "cairo")
plot(cover, main = "CH2025 data vs. elevation coverage (CH2025, 1 km grid)",
     type = "classes", col = cols, legend = FALSE)
legend("topleft", inset = 0.02, fill = cols, bty = "n",
       legend = c("Elevation only", "CH2025 data and elevation", "CH2025 data, no elevation"))
dev.off()
