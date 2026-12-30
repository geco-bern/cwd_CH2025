# Compare potential evapotranspiration (PET) at Bern-Zollikofen from two methods:
#   FAO PET: Penman-Monteith (FAO-56), computed by MeteoSwiss from station observations
#            (PET_FAO_MeteoSwiss in data-raw/bern_drought_monitor/Bern_pcwd_daily.csv, 4 of the days imputed)
#   PT PET:  Priestley-Taylor as used in script 07: cwd::pet() with simulated Rn of script 06, tas and
#            air pressure from elevation, for CH2025 reference period of every model chain
# mean PET per day of year (figure), and monthly and annual sums (table)
# outputs: tables/pet_comp_bern_monthly.csv, figures/pet_comp_bern_doy.jpg

library(here)
library(ncdf4)
library(terra)                                    # needed by R/nc_grid_ch.R
library(dplyr)
library(ggplot2)
source(here("R", "nc_grid_ch.R"))                 # grid layout (E_vals, N_vals, n_days)

# Settings
site      <- "Bern-Zollikofen"
site_E    <- 2601934                              # CH1903+ / LV95
site_N    <- 1204410
period    <- "ref91-20"                           # CH2025 reference period 
years_obs <- 1991:2020                            # years of the observations
dir_grid  <- here("data-raw", "CH2025", "DAILY_GRIDDED")
col_fao   <- "grey15"
col_pt    <- "#0d366b"

# Day of year on 365_day calendar (Feb 29 of the observations is dropped)
md_365      <- format(seq(as.Date("2025-01-01"), by = "day", length.out = 365), "%m-%d")
month       <- as.integer(substr(md_365, 1, 2))   # month of each day of year
month_start <- match(1:12, month)                 # day of year of the 1st of each month

# Air pressure from elevation (Pa), as in 07
calc_patm <- function(elv) {
  101325 * (1 - 0.0065 * elv / 298.15)^(9.80665 * 28.963e-3 / (8.31446262 * 0.0065))
}

# FAO PET: mean per day of year of the observations 1991-2020
fao <- read.csv(here("data-raw", "bern_drought_monitor","Bern_pcwd_daily.csv"))
fao <- fao[fao$year %in% years_obs, ]
fao$doy <- match(substr(fao$date, 6, 10), md_365) # NA on Feb 29
fao <- fao[!is.na(fao$doy), ]
stopifnot(!anyNA(fao$PET_FAO_MeteoSwiss), nrow(fao) == 365 * length(years_obs))
fao_doy <- fao |> summarise(pet = mean(PET_FAO_MeteoSwiss), .by = doy) |> arrange(doy)

# Priestley-Taylor PET of grid cell of Bern-Zollikofen, per model chain
iE   <- which.min(abs(E_vals - site_E))           # files: E x N (south to north) x time
iN   <- which.min(abs(N_vals - site_N))
elv  <- rast(here("data", "elevation", "elevation_1k_grid.tif"))
elev <- values(elv)[(length(N_vals) - iN) * length(E_vals) + iE, 1]   # terra order: row 1 = north
stopifnot(!is.na(elev))

read_cell <- function(file, var) {
  nc <- nc_open(file)
  on.exit(nc_close(nc))
  x <- ncvar_get(nc, var, start = c(iE, iN, 1), count = c(1, 1, -1))
  stopifnot(length(x) == n_days, !anyNA(x))
  x
}

rn_files <- list.files(here("data", "netradiation_sim"), full.names = TRUE,
                       pattern = sprintf("^grid_ch_rn_.*_%s\\.nc$", period))
chains   <- vapply(strsplit(basename(rn_files), "_"), `[`, "", 4)
stopifnot(length(rn_files) > 0)

pt <- bind_rows(lapply(seq_along(rn_files), function(i) {
  message("Priestley-Taylor PET: ", chains[i])
  tas <- read_cell(file.path(dir_grid, sprintf("ogd-climate-scenarios-ch2025-grid_ch_tas_%s_%s.nc",
                                               chains[i], period)), "tas")
  rn  <- read_cell(rn_files[i], "rn")
  pet <- cwd::pet(netrad = rn, tc = tas, patm = calc_patm(elev)) * 86400   # mm s-1 -> mm day-1
  data.frame(chain = chains[i], doy = 1:365, pet = rowMeans(matrix(pet, nrow = 365)))
}))

# ensemble over model chains: mean and range of 30-year means per day of year
pt_doy <- pt |> summarise(min = min(pet), max = max(pet), pet = mean(pet), .by = doy) |> arrange(doy)

# Monthly and annual sums (mm)
# Priestley-Taylor: ensemble mean and range of sums of single model chains
sums     <- function(pet) c(tapply(pet, month, sum), sum(pet))        # pet: days of year 1-365
pt_chain <- sapply(split(pt$pet, pt$chain), sums)                    # months + year x chains
tab <- data.frame(month  = c(month.abb, "Year"),
                  fao    = sums(fao_doy$pet),
                  pt     = rowMeans(pt_chain),
                  pt_min = apply(pt_chain, 1, min),
                  pt_max = apply(pt_chain, 1, max))
tab$diff  <- tab$pt - tab$fao                     # Priestley-Taylor - FAO, mm
tab$ratio <- tab$pt / tab$fao
dir.create(here("tables"), showWarnings = FALSE)
write.csv(mutate(tab, across(where(is.numeric), \(x) round(x, 2))),
          here("tables", "pet_comp_bern_monthly.csv"), row.names = FALSE)
print(tab, digits = 3)

# Figure: mean PET per day of year
lab_fao <- "Penman-Monteith FAO-56 (MeteoSwiss), observed"
lab_pt  <- "Priestley-Taylor (this project), ensemble mean"
lab_rng <- "Priestley-Taylor, range of the model chains"
yr      <- tab[tab$month == "Year", ]

p <- ggplot(mapping = aes(doy)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_ribbon(data = pt_doy, aes(ymin = min, ymax = max, fill = lab_rng), alpha = 0.25) +
  geom_line(data = fao_doy, aes(y = pet, colour = lab_fao), linewidth = 0.6) +
  geom_line(data = pt_doy,  aes(y = pet, colour = lab_pt),  linewidth = 0.9) +
  scale_colour_manual(values = setNames(c(col_fao, col_pt), c(lab_fao, lab_pt)),
                      breaks = c(lab_fao, lab_pt), name = NULL) +
  scale_fill_manual(values = setNames(col_pt, lab_rng), name = NULL) +
  guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  scale_x_continuous(breaks = month_start, labels = month.abb,
                     limits = c(1, 365), expand = expansion(add = 2)) +
  labs(title    = sprintf("Daily PET at %s, mean per day of year 1991-2020", site),
       subtitle = sprintf(paste0("FAO: station observations %d-%d; Priestley-Taylor: CH2025 reference period, %d model chains, ",
                                 "grid cell E %d / N %d (LV95)\nAnnual sum: FAO %.0f mm, Priestley-Taylor %.0f mm ",
                                 "(model chains %.0f-%.0f mm), difference %+.0f mm (%+.0f %%)"),
                          min(years_obs), max(years_obs), length(chains), E_vals[iE], N_vals[iN],
                          yr$fao, yr$pt, yr$pt_min, yr$pt_max, yr$diff, 100 * (yr$ratio - 1)),
       x = NULL, y = "PET (mm day-1)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92"),
        plot.subtitle    = element_text(colour = "#52514e", size = 9),
        legend.position  = "bottom",
        legend.text      = element_text(size = 9))

print(p)
dir.create(here("figures"), showWarnings = FALSE)
ggsave(here("figures", "pet_comp_bern_doy.jpg"), p, width = 10, height = 5.5, dpi = 300, bg = "white")
