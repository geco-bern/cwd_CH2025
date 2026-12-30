#!/usr/bin/env Rscript
#SBATCH --job-name=simulate_Rn
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker
#SBATCH --partition=cpu-invest
#SBATCH --array=1-128%16
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --output=ubelix_logs/simulate_Rn_%A_%a.log

# Simulate daily net radiation (Rn) on the CH2025 1 km grid with the two-step random forest of script 05
# Tmin, Tmax, Prec, Rsw-cc, elevation -> Rg (step 1, model of the chain) -> Rn (step 2, one model for all chains)
# one array task per model chain and period; finished files are skipped
# outputs per model chain and period:
#   data/netradiation_sim/grid_ch_rn_<model>_<period>.nc      daily Rn ($rn)

library(here)
library(terra)
library(ncdf4)
library(ranger)
source(here("R", "nc_grid_ch.R"))                 # grid layout, n_days, create_nc(), write_block()

# Settings
in_dir     <- here("data-raw", "CH2025", "DAILY_GRIDDED")
out_dir    <- here("data", "netradiation_sim")
dir_model  <- here("data", "radiation_models")
block_rows <- 10                                  # rows of grid processed at once
n_threads  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

# Model chain and period of array task, taken from file names
parts  <- strsplit(sub("\\.nc$", "", list.files(in_dir, pattern = "_tasmin_.*\\.nc$")), "_")
task   <- parts[[as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))]]
model  <- task[4]
period <- task[5]

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(out_dir, sprintf("grid_ch_rn_%s_%s.nc", model, period))
tmp_file <- paste0(out_file, ".tmp")              # renamed to out_file once complete
if (file.exists(out_file)) {
  message("Already done: ", out_file)
  quit(save = "no")
}

# Inputs: climate grids and Rsw-cc (named as the model predictors), elevation, models
nc_path <- function(var) {
  file.path(in_dir, sprintf("ogd-climate-scenarios-ch2025-grid_ch_%s_%s_%s.nc", var, model, period))
}
r <- c(lapply(c(tasmin = "tasmin", tasmax = "tasmax", pr = "pr"), function(v) rast(nc_path(v))),
       list(rsw_cc = rast(here("data", "rsw-cc", "meteoland_grid_ch_rswcc.nc"))))   # Rsw-cc: 365 days
elv <- rast(here("data", "elevation", "elevation_1k_grid.tif"))
stopifnot(sapply(c(r[-1], elv), function(x) compareGeom(r$tasmin, x)), nlyr(r$tasmin) == n_days)
elv_vals <- values(elv)[, 1]                      # grid order, north to south

rg_file <- file.path(dir_model, paste0("rg_model_rf_", toupper(model), ".rds"))   # Rg model of this chain
if (!file.exists(rg_file)) stop("No Rg model for model chain ", model, ": ", rg_file)
rg_model <- readRDS(rg_file)$model
rn_model <- readRDS(file.path(dir_model, "rn_model_rf.rds"))$model

# Two-step prediction for one block of rows
# returns a matrix: cells of the block x days (NA outside Switzerland)
process_block <- function(s) {
  v <- lapply(r, function(x) {
    readStart(x); on.exit(readStop(x))
    readValues(x, row = s, nrows = min(block_rows, nrow(x) - s + 1), mat = TRUE)
  })
  rn_blk <- matrix(NA_real_, nrow = nrow(v$tasmin), ncol = n_days)
  idx    <- which(!is.na(v$tasmin[, 1]))          # cells with data
  elev   <- rep(elv_vals[(s - 1) * ncol(r$tasmin) + idx], times = 365)

  # one year (365 days) at a time to keep data frame small; every year starts on
  # day 1 of 365_day calendar, so year's days match 365 Rsw-cc layers
  for (y in seq(0, n_days - 1, by = 365)) {
    days <- y + 1:365
    d  <- data.frame(lapply(v[c("tasmin", "tasmax", "pr")], function(m) as.vector(m[idx, days])),
                     rsw_cc = as.vector(v$rsw_cc[idx, ]), elev = elev)
    ok <- complete.cases(d)
    d  <- d[ok, ]
    # step 1: Rg with the model of this chain (clipped at 0, as in 05)
    d$rg <- pmax(predict(rg_model, d, num.threads = n_threads)$predictions, 0)
    # step 2: Rn (one model for all chains)
    rn <- rep(NA_real_, length(ok))
    rn[ok] <- predict(rn_model, d, num.threads = n_threads)$predictions
    rn_blk[idx, days] <- rn
  }
  rn_blk
}

# Create the Rn NetCDF file, coordinates taken from tasmin input
nc_ll <- nc_open(nc_path("tasmin"))
create_nc(tmp_file, "rn", "W m-2", "Daily mean net radiation", dim_time,
          lon = ncvar_get(nc_ll, "lon"), lat = ncvar_get(nc_ll, "lat"),
          chunks   = c(length(E_vals), block_rows, 365),   # one chunk = one block of rows x one year
          var_atts = list(standard_name = "surface_net_downward_radiative_flux",
                          method = "Two-step random forest: Rg ~ Tmin + Tmax + Prec + Rsw-cc + elevation, one model per model chain (CH2025 DAILY_LOCAL), Rn ~ Rg + Tmin + Tmax + Prec + Rsw-cc, trained with the Rg simulated by each chain's Rg model on observed weather (SwissMetNet ALT, MAG, PAY, TAE)"),
          glob_atts = list(title                 = "Daily net radiation simulated from Climate CH2025 DAILY-GRIDDED (tasmin, tasmax, pr)",
                           GWL                   = toupper(period),
                           modelchain            = toupper(model),
                           frequency             = "day",
                           qm_calibration_period = "1991-2020",
                           CORDEX_domain         = "EUR11"),
          source = "analysis/06_simulate_Rn_UBELIX.R")
nc_close(nc_ll)

# Run over all blocks of rows with cells with data
has_data <- rowSums(as.matrix(!is.na(r$tasmin[[1]]), wide = TRUE)) > 0   # per grid row
for (s in seq(1, nrow(r$tasmin), by = block_rows)) {
  if (!any(has_data[s:min(s + block_rows - 1, length(has_data))])) next
  message("block starting at row ", s, " (", Sys.time(), ")")
  write_block(tmp_file, "rn", process_block(s), s)
}
file.rename(tmp_file, out_file)
message("Done: ", out_file)
