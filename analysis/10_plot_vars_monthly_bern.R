# run 06_simulate_Rn_UBELIX.R and 07_apply_pcwd_UBELIX.R first (for both periods of `model`)
# daily values of liquid water to the soil, PET and PCWD for the grid cell of Bern-Zollikofen,
# for one exemplary placeholder year (`year_sel`) of each period: one panel per variable, one line per period;
# reference period in blue, GWL in orange (as in 12_plot_pcwd_ens_doy_bern.R)
# liquid water to the soil and PET are not saved by 07, so they are recomputed here for the cell
# in the same way as in 07:
#   liquid_to_soil: pr as snow on days with tas < temp_snow, cwd::simulate_snow() (rain + snow melt)
#   PET:            cwd::pet(Rn, tas, patm), Priestley-Taylor with the simulated Rn of 06 and
#                   air pressure from the elevation of the cell
# PCWD is read from the output of 07; snow and PCWD depend on the previous days, so all 30 years
# are computed and the selected year is taken afterwards
# the placeholder years are different simulated years in every period, so year 15 of the reference
# period and year 15 of the GWL are not the same year
# the plot is shown and saved to figures/

library(here)
library(ncdf4)
library(terra)                                    # needed by R/nc_grid_ch.R and for the elevation
library(ggplot2)
source(here("R", "nc_grid_ch.R"))                 # grid layout (E_vals, N_vals, n_days)

# ---- 1. Settings ----------------------------------------------------------
model     <- "clmcom-cclm4-cccma"
site      <- "Bern-Zollikofen"
site_E    <- 2601934                              # CH1903+ / LV95
site_N    <- 1204410
year_sel  <- 15                                   # placeholder year 1-30 to plot
temp_snow <- 0                                    # deg C: precipitation below this falls as snow (as in 07)

# one row per period: label and line colour
periods <- data.frame(
  period = c("ref91-20", "gwl1.5"),
  label  = c("Reference 1991-2020", "GWL 1.5"),
  col    = c("#0d366b", "#7a2a0c"))

# one row per variable (panel order); units of the daily values
vars <- data.frame(
  var   = c("liquid_to_soil", "pet", "pcwd"),
  label = c("Liquid water to soil (mm day-1)", "PET (mm day-1)", "PCWD (mm)"))

dir_grid <- here("data-raw", "CH2025", "DAILY_GRIDDED")
var_file <- function(var, period) switch(var,
  pcwd = here("data", "pcwd", sprintf("grid_ch_pcwd_%s_%s.nc", model, period)),
  rn   = here("data", "netradiation_sim", sprintf("grid_ch_rn_%s_%s.nc", model, period)),
  file.path(dir_grid, sprintf("ogd-climate-scenarios-ch2025-grid_ch_%s_%s_%s.nc", var, model, period)))

# ---- 2. Daily values of the cell that contains the site -----------------------------
iE <- which.min(abs(E_vals - site_E))             # all files: E x N (south to north) x time
iN <- which.min(abs(N_vals - site_N))

n_years <- n_days / 365
stopifnot(year_sel %in% seq_len(n_years))
month       <- rep(1:12, times = c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31))  # 365_day calendar
month_start <- match(1:12, month)                 # day of year of the 1st of each month (x axis)

# dates of the placeholder years 0001-0030 (365_day calendar, no Feb 29), as in 07
dates <- seq(as.Date("0001-01-01"), as.Date("0030-12-31"), by = "day")
dates <- dates[format(dates, "%m-%d") != "02-29"]
stopifnot(length(dates) == n_days)

# elevation of the cell and air pressure from elevation (Pa), as in 07
elv  <- rast(here("data", "elevation", "elevation_1k_grid.tif"))
elev <- values(elv)[(length(N_vals) - iN) * length(E_vals) + iE, 1]   # terra order: row 1 = north
stopifnot(!is.na(elev))
calc_patm <- function(elv) {
  101325 * (1 - 0.0065 * elv / 298.15)^(9.80665 * 28.963e-3 / (8.31446262 * 0.0065))
}

read_cell <- function(file, var) {
  nc <- nc_open(file)
  on.exit(nc_close(nc))
  x <- ncvar_get(nc, var, start = c(iE, iN, 1), count = c(1, 1, -1))
  stopifnot(length(x) == n_days, !anyNA(x))
  x
}

# all 30 years of one period: liquid water to the soil, PET (mm day-1) and PCWD (mm) per day
read_period <- function(period) {
  tas <- read_cell(var_file("tas", period), "tas")
  pr  <- read_cell(var_file("pr", period), "pr")
  rn  <- read_cell(var_file("rn", period), "rn")
  is_snow <- tas < temp_snow
  snow <- cwd::simulate_snow(data.frame(date = dates, tas = tas, rain = pr * !is_snow, snow = pr * is_snow),
                             varnam_temp = "tas", varnam_prec = "rain", varnam_snow = "snow")
  data.frame(year           = rep(seq_len(n_years), each = 365),
             doy            = rep(1:365, times = n_years),
             liquid_to_soil = snow$liquid_to_soil,
             pet            = cwd::pet(netrad = rn, tc = tas, patm = calc_patm(elev)) * 86400,  # mm s-1 -> mm day-1
             pcwd           = read_cell(var_file("pcwd", period), "pcwd"))
}

# ---- 3. Daily values of the selected year -----------------------------------------
d <- do.call(rbind, lapply(seq_len(nrow(periods)), function(i) {
  x <- read_period(periods$period[i])
  x <- x[x$year == year_sel, ]                     # 365 days
  data.frame(period   = periods$label[i],
             variable = rep(vars$label, each = nrow(x)),
             doy      = x$doy,
             value    = unlist(x[vars$var], use.names = FALSE))
}))

d$variable <- factor(d$variable, levels = vars$label)          # panel order as in vars
d$period   <- factor(d$period, levels = periods$label)         # legend order as in periods

# ---- 4. Plot ---------------------------------------------------------------
p <- ggplot(d, aes(doy, value, colour = period)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~variable, ncol = 1, scales = "free_y", strip.position = "top") +
  scale_x_continuous(breaks = month_start, labels = month.abb,
                     limits = c(1, 365), expand = expansion(add = 2)) +
  scale_colour_manual(values = setNames(periods$col, periods$label), name = NULL) +
  labs(title    = sprintf("Daily values at %s, %s, for an exemplary year", site, toupper(model)),
       subtitle = sprintf(paste0("%s, placeholder year %d of %d for an exemplary year ",
                                 "(different simulated years, not a calendar year); grid cell E %d / N %d (LV95)"),
                          paste(periods$label, collapse = " and "), year_sel, n_years,
                          E_vals[iE], N_vals[iN]),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92"),
        strip.text       = element_text(hjust = 0, face = "bold"),
        plot.subtitle    = element_text(colour = "#52514e"),
        legend.position  = "top",
        legend.text      = element_text(size = 9))

print(p)

# ---- 5. Save ---------------------------------------------------------------
dir.create(here("figures"), showWarnings = FALSE)
ggsave(here("figures", sprintf("vars_daily_bern_%s_%s_year%02d.jpg", model,
                               paste(periods$period, collapse = "_"), year_sel)),
       p, width = 9, height = 8.5, dpi = 300, bg = "white")
