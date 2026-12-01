# Canton of Bern on the CH2025 1 km grid, from swissBOUNDARIES3D (swisstopo), release 2026-01
# (current boundary: Moutier belongs to the canton of Jura since 1 January 2026)
# a cell belongs to the canton if its centre lies inside the canton (incl. exclaves), e.g.
#   in_be <- in_canton_be()                       # one value per cell, in the order of the NetCDF files
#   x <- matrix(ncvar_get(nc, "pcwd_annmax"), ncol = n_years)[in_be, ]
# needs: library(terra), library(here) and R/nc_grid_ch.R (E_vals, N_vals)

# shapefile in LV95 (EPSG:2056) from data.geo.admin.ch, sha256 of the zip file
sb3d_url    <- "https://data.geo.admin.ch/ch.swisstopo.swissboundaries3d/swissboundaries3d_2026-01/swissboundaries3d_2026-01_2056_5728.shp.zip"
sb3d_sha256 <- "a467d7eec8395d746253c68095c75a2540b52064bc83a6b35cf101efb625733d"

# Read the canton of Bern (KANTONSNUM 2); downloads the canton layer on first use
# returns a SpatVector in LV95 with one (multi)polygon
read_canton_be <- function(dir = here("data-raw", "swissboundaries3d")) {
  shp <- file.path(dir, "swissBOUNDARIES3D_1_5_TLM_KANTONSGEBIET.shp")

  if (!file.exists(shp)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    zip_file <- file.path(dir, basename(sb3d_url))
    download.file(sb3d_url, zip_file, mode = "wb", method = "libcurl", quiet = TRUE)
    stopifnot("swissBOUNDARIES3D checksum mismatch" =
                digest::digest(zip_file, algo = "sha256", file = TRUE) == sb3d_sha256)
    unzip(zip_file, files = grep("KANTONSGEBIET", unzip(zip_file, list = TRUE)$Name, value = TRUE),
          exdir = dir)                            # only the canton layer
    unlink(zip_file)
  }

  v <- suppressWarnings(vect(shp))                # warning: Z coordinates ignored
  v[v$KANTONSNUM == 2, ]
}

# Cells of the CH2025 grid in the canton of Bern
# returns a logical vector with one value per cell, in the order of the NetCDF files
# (E x N, E fastest, N south to north), i.e. the order of matrix(ncvar_get(...), ncol = n_layers)
in_canton_be <- function(...) {
  xy <- as.matrix(expand.grid(E = E_vals, N = N_vals))   # cell centres
  is.related(vect(xy, crs = "EPSG:2056"), read_canton_be(...), "intersects")
}
