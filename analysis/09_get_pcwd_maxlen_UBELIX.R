#!/usr/bin/env Rscript
#SBATCH --job-name=pcwd_maxlen
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker
#SBATCH --partition=cpu-invest
#SBATCH --array=1-128%32
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --output=ubelix_logs/pcwd_maxlen_%A_%a.log

# Calculate maximum PCWD event length within each year for every cell on CH2025 1 km grid
# from event table of script07 (cwd::cwd()$inst): length = whole event (consecutive days with PCWD > 0),
# each event is assigned to year of its peak (idx_max_deficit)
# event crossing 31 December is not split and can be longer than 365 days
# cells in domain without event peaking in a year get 0, cells outside domain stay NA
# one array task per model chain and period; finished files are skipped
# outputs per model chain and period:
#   data/pcwd_maxlen/grid_ch_pcwd_maxlen_<model>_<period>.nc      maximum PCWD event length ($pcwd_maxlen)

library(here)
library(terra)
library(ncdf4)
source(here("R", "nc_grid_ch.R"))                 # grid layout, create_nc(), write_block()

# Settings
in_dir     <- here("data-raw", "CH2025", "DAILY_GRIDDED")
chunk_rows <- 10                 # rows of grid per chunk of the output file
n_years    <- n_days / 365       # 30 years, 365_day calendar

# Model chain and period of array task, taken from file names (same order as script 07)
parts  <- strsplit(sub("\\.nc$", "", list.files(in_dir, pattern = "_tas_.*\\.nc$")), "_")
task   <- parts[[as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))]]
model  <- task[4]
period <- task[5]

pcwd_file <- here("data", "pcwd", sprintf("grid_ch_pcwd_%s_%s.nc", model, period))
ev_file   <- here("data", "pcwd", sprintf("grid_ch_pcwd_events_%s_%s.rds", model, period))
out_dir   <- here("data", "pcwd_maxlen")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file  <- file.path(out_dir, sprintf("grid_ch_pcwd_maxlen_%s_%s.nc", model, period))
tmp_file  <- paste0(out_file, ".tmp")             # renamed to out_file once complete

if (file.exists(out_file)) {
  message("Already done: ", out_file)
  quit(save = "no")
}

# Inputs: event table, domain (cells with PCWD on day 1) from daily file
events    <- readRDS(ev_file)
r_pcwd    <- rast(pcwd_file, subds = "pcwd")
stopifnot(nlyr(r_pcwd) == n_days, ncol(r_pcwd) == length(E_vals), nrow(r_pcwd) == length(N_vals))
in_domain <- !is.na(values(r_pcwd[[1]])[, 1])     # terra cell order, north first

nc_in       <- nc_open(pcwd_file)                 # coordinates and method for output file
lon         <- ncvar_get(nc_in, "lon")            # E x N
lat         <- ncvar_get(nc_in, "lat")
pcwd_method <- ncatt_get(nc_in, "pcwd", "method")$value
nc_close(nc_in)

# Maximum event length per cell and year of event peak
ann <- dplyr::summarise(
  dplyr::mutate(events, year = (idx_max_deficit - 1L) %/% 365L + 1L),
  maxlen = max(len), .by = c(E, N, year))

# matrix: cells (terra order: row 1 = north) x years, 0 in domain, NA outside
cell   <- (match(ann$N, rev(N_vals)) - 1L) * length(E_vals) + match(ann$E, E_vals)
stopifnot(!anyNA(cell), in_domain[cell], ann$year %in% seq_len(n_years))
maxlen <- matrix(NA_real_, nrow = length(in_domain), ncol = n_years)
maxlen[in_domain, ] <- 0
maxlen[cbind(cell, ann$year)] <- ann$maxlen

# Years: CH2025 placeholder years 0001-0030 (365_day calendar, no Feb 29)
# one time step per year, on its first day (same units and calendar as daily files)
dim_year <- ncdim_def("time", "days since 1-1-1 00:00:00", (seq_len(n_years) - 1) * 365,
                      calendar = "365_day", longname = "time (first day of each year)")

# Create maximum event length NetCDF file and write whole grid at once
create_nc(tmp_file, "pcwd_maxlen", "days", "Maximum length of a potential cumulative water deficit event peaking in the year", dim_year,
          lon = lon, lat = lat,
          chunks   = c(length(E_vals), chunk_rows, n_years),   # one chunk = chunk_rows rows x all years
          var_atts = list(method      = "longest whole event (consecutive days with daily PCWD > 0, len of cwd::cwd()$inst) among the events whose peak (idx_max_deficit) lies in the year of 365 days; events are not split at the end of the year, 0 = no event peaking in that year",
                          pcwd_method = pcwd_method,
                          events      = basename(ev_file)),
          glob_atts = list(title      = "Maximum PCWD event length from Climate CH2025 DAILY-GRIDDED (tas, pr) and simulated net radiation",
                           GWL        = toupper(period),
                           modelchain = toupper(model),
                           frequency  = "year",
                           years      = "placeholder years 0001-0030 of the CH2025 365_day calendar, not calendar years"),
          source = "analysis/09_get_pcwd_maxlen_UBELIX.R")

write_block(tmp_file, "pcwd_maxlen", maxlen, 1)
file.rename(tmp_file, out_file)
message("Done: ", out_file)
