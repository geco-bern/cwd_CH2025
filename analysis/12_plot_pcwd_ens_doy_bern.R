# daily PCWD against day of year for the grid cell of Bern-Zollikofen, model chain ensemble:
# shows what PCWD can occur in individual years: per period and day of year, all years of all
# model chains are pooled (30 years x 26 chains = 780 values per day, 720 for GWL 3.0) and
# summarised by their median (line), interquartile range (dark band) and full range, minimum
# to maximum (light band); the bands contain both the variability from year to year and the
# spread between the model chains
# one figure with all periods stacked, same y axis in all panels: on top the observed PCWD at
# the station 1991-2020 (PCWD_FAO_MeteoSwiss from data-raw/bern_drought_monitor/Bern_pcwd_daily.csv,
# same statistics over its 30 values per day), then the model reference period and GWL 1.5 to 3.0;
# the other panels also show the median of the model reference period (dashed), all panels the
# observed PCWD of 2026 at the station (dotted)
# the daily PCWD per model chain and year at the site is saved to tables/, the figure to figures/

library(here)
library(ncdf4)
library(terra)                                    # needed by R/nc_grid_ch.R
library(ggplot2)
library(parallel)
source(here("R", "nc_grid_ch.R"))                 # grid layout (E_vals, N_vals, n_days)

# ---- 1. Settings ----------------------------------------------------------
site    <- "Bern-Zollikofen"
site_E  <- 2601934                                # CH1903+ / LV95
site_N  <- 1204410
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

periods <- c("ref91-20", "gwl1.5", "gwl2.0", "gwl2.5", "gwl3.0")
labels  <- c("ref91-20" = "Reference 1991-2020 (CH2025 Grid)",
             "gwl1.5"   = "GWL 1.5 °C (CH2025 Grid)",
             "gwl2.0"   = "GWL 2.0 °C (CH2025 Grid)",
             "gwl2.5"   = "GWL 2.5 °C (CH2025 Grid)",
             "gwl3.0"   = "GWL 3.0 °C (CH2025 Grid)")
cols    <- c("ref91-20" = "grey55",               # reference grey, GWLs yellow to dark red
             "gwl1.5"   = "#d4a537",              # (as in 13_plot_pcwd_annmax.R)
             "gwl2.0"   = "#e07b39",
             "gwl2.5"   = "#c8432b",
             "gwl3.0"   = "#7f1d1d")
col_ref <- "grey40"                               # dashed reference median in the other panels, a bit darker than the reference bands

obs_file  <- here("data-raw", "bern_drought_monitor", "Bern_pcwd_daily.csv")
obs_year  <- 2026                                 # observed year shown in all panels
obs_years <- 1991:2020                            # observed period of the top panel, as the CH2025 reference
obs_per   <- "obs91-20"                           # id of the top panel
obs_strip <- "Observed 1991-2020 (station)"
col_obs   <- "#2b5c8a"                            # blue, apart from the grey-to-red model periods

# ---- 2. Inventory of the PCWD files: grid_ch_pcwd_<model chain>_<period>.nc ---------
pcwd_dir <- here("data", "pcwd")
files    <- list.files(pcwd_dir, pattern = "^grid_ch_pcwd_.*\\.nc$", full.names = TRUE)
parts    <- do.call(rbind, strsplit(sub("\\.nc$", "", basename(files)), "_"))
inv      <- data.frame(path = files, chain = parts[, 4], period = parts[, 5])
inv      <- inv[inv$period %in% periods, ]
print(table(inv$period))                          # 26 model chains per period (24 for GWL 3.0)

# ---- 3. Daily PCWD at the site, per model chain and period (all 30 years) -----------
iE <- which.min(abs(E_vals - site_E))             # E_vals, N_vals are cell centres
iN <- which.min(abs(N_vals - site_N))
n_years <- n_days / 365

read_cell <- function(i) {
  nc   <- nc_open(inv$path[i])
  pcwd <- ncvar_get(nc, "pcwd", start = c(iE, iN, 1), count = c(1, 1, -1))
  nc_close(nc)
  stopifnot(length(pcwd) == n_days, !anyNA(pcwd))
  data.frame(chain = inv$chain[i], period = inv$period[i],
             year  = rep(1:n_years, each = 365), doy = rep(1:365, times = n_years),  # 365_day calendar
             pcwd  = pcwd)
}

res <- mclapply(seq_len(nrow(inv)), read_cell, mc.cores = n_cores)
stopifnot(vapply(res, is.data.frame, NA))         # a failed worker returns an error object
chains <- do.call(rbind, res)

dir.create(here("tables"), showWarnings = FALSE)
saveRDS(chains, here("tables", "pcwd_doy_bern_chain_years.rds"))   # ~1.4 million rows, too big for csv

# ---- 4. Statistics over all years of all model chains, per period and day of year ----
doy_stats <- function(x)                          # x: data frame with period, doy, pcwd of one day
  data.frame(period = x$period[1], doy = x$doy[1],
             median = median(x$pcwd),
             vmin   = min(x$pcwd),
             q25    = quantile(x$pcwd, 0.25, names = FALSE),
             q75    = quantile(x$pcwd, 0.75, names = FALSE),
             vmax   = max(x$pcwd))

ens <- do.call(rbind, lapply(split(chains, list(chains$period, chains$doy), drop = TRUE), doy_stats))
ens_ref <- ens[ens$period == "ref91-20", ]

# ---- 4b. Observed PCWD at the station (MeteoSwiss FAO PET) ----------------------------
md_365      <- format(seq(as.Date("2025-01-01"), by = "day", length.out = 365), "%m-%d")
obs_all     <- read.csv(obs_file)
obs_all     <- data.frame(year = obs_all$year, date = obs_all$date,
                          doy  = match(substr(obs_all$date, 6, 10), md_365),   # 365_day calendar, drops Feb 29
                          pcwd = obs_all$PCWD_FAO_MeteoSwiss)
obs_all     <- obs_all[!is.na(obs_all$doy), ]

# observed 1991-2020: same statistics per day of year as the model chains (30 values per day)
obs_ref     <- obs_all[obs_all$year %in% obs_years, ]
stopifnot(nrow(obs_ref) == 365 * length(obs_years), !anyNA(obs_ref$pcwd))
obs_ref$period <- obs_per
ens <- rbind(do.call(rbind, lapply(split(obs_ref, obs_ref$doy), doy_stats)), ens)

# observed year obs_year: daily values, shown as a line in all panels
obs     <- obs_all[obs_all$year == obs_year & !is.na(obs_all$pcwd), ]
stopifnot(nrow(obs) > 0)
obs_end <- as.Date(max(obs$date))
obs_lab <- sprintf("Observed %d (until %d %s)", obs_year,
                   as.integer(format(obs_end, "%d")), month.abb[as.integer(format(obs_end, "%m"))])

y_max <- max(ens$vmax, obs$pcwd)                  # same y axis in all panels

# ---- 5. All periods stacked in one figure ----------------------------------------
month_start <- cumsum(c(1, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30))   # doy of the 1st
dir.create(here("figures"), showWarnings = FALSE)

# panels: observed 1991-2020 on top, then the model periods in the order of `periods`
per_avail <- c(obs_per, periods[periods %in% ens$period])
strip     <- c(setNames(obs_strip, obs_per), labels)[per_avail]
cols_all  <- c(setNames(col_obs, obs_per), cols)

ens$panel <- factor(strip[ens$period], levels = strip)
ens$col   <- unname(cols_all[ens$period])

# median of the model reference period repeated in every other panel (observed and GWLs)
ref_lines <- do.call(rbind, lapply(setdiff(per_avail, "ref91-20"), function(per)
  data.frame(ens_ref[c("doy", "median")], panel = strip[[per]])))
ref_lines$panel <- factor(ref_lines$panel, levels = strip)

# observed year repeated in every panel
obs_lines <- do.call(rbind, lapply(per_avail, function(per)
  data.frame(obs[c("doy", "pcwd")], panel = strip[[per]])))
obs_lines$panel <- factor(obs_lines$panel, levels = strip)

lab_med <- "Median"
lab_ref <- "Median of the model chains, reference 1991-2020"
lt_vals <- setNames(c("solid", "dashed", "dotted"), c(lab_med, lab_ref, obs_lab))

p_all <- ggplot(ens, aes(doy)) +
  geom_ribbon(aes(ymin = vmin, ymax = vmax, fill = col, alpha = "Full range (min-max)")) +
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = col, alpha = "Interquartile range")) +
  geom_line(aes(y = median, colour = col, linetype = lab_med), linewidth = 0.8) +
  geom_line(data = ref_lines, aes(y = median, linetype = lab_ref),
            colour = col_ref, linewidth = 0.5) +
  geom_line(data = obs_lines, aes(y = pcwd, linetype = obs_lab), colour = "black", linewidth = 0.7) +
  facet_wrap(~panel, ncol = 1) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_alpha_manual(values = c("Interquartile range" = 0.45, "Full range (min-max)" = 0.25),
                     name = NULL) +
  scale_linetype_manual(values = lt_vals, breaks = names(lt_vals), name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour    = c("grey20", col_ref, "black"),
                                                     linewidth = c(0.8, 0.5, 0.7)), order = 1),
         alpha    = guide_legend(override.aes = list(fill = "grey30"), order = 2)) +
  scale_x_continuous(breaks = month_start, labels = month.abb,
                     limits = c(1, 365), expand = expansion(add = 2)) +
  scale_y_continuous(limits = c(0, y_max * 1.05), expand = c(0, 0)) +
  labs(title = sprintf("Daily PCWD at %s, station observations and CH2025 model chains", site),
       x = NULL, y = "PCWD (mm)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major   = element_line(colour = "grey92"),
        panel.spacing      = unit(0.8, "lines"),
        strip.text         = element_text(hjust = 0, face = "bold"),
        legend.position    = "bottom",
        legend.box         = "vertical",          # lines and bands on separate rows
        legend.spacing.y   = unit(0, "lines"),
        legend.text        = element_text(size = 9))

ggsave(here("figures", "pcwd_doy_bern_ensemble_all.jpg"),
       p_all, width = 9, height = 2.3 * length(per_avail) + 1.5, dpi = 300, bg = "white")
message("Saved stacked figure")
