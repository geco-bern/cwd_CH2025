# run 09_get_pcwd_maxlen_UBELIX.R first to create the yearly maximum PCWD event lengths of all model chains and periods
# maximum PCWD event length over Switzerland, one violin per period (same methods as 13_plot_pcwd_annmax.R):
#   1. per file (model chain x period): mean of the yearly maximum event length over all cells of the domain,
#      for each of the 30 years
#   2. per period: all 30 years of all model chains pooled in one violin
#      (the placeholder years 0001-0030 are different simulated years in every model chain,
#      so they are not compared year by year)
# reference grey, GWLs yellow to dark red; grey dashed line: median of the reference period;
# inner box: median and interquartile range, whiskers up to 1.5 x IQR (ggplot2 default)
# second figure: the violins once per biogeographical region (R/biogeoregio_ch.R); the Central
# Plateau panel also shows the observed maximum event length of 2026 at the station Bern-Zollikofen
# (black dashed, from PCWD_FAO_MeteoSwiss in data-raw/bern_drought_monitor/Bern_pcwd_daily.csv)

library(here)
library(ncdf4)
library(terra)                                    # needed by R/biogeoregio_ch.R
library(ggplot2)
source(here("R", "nc_grid_ch.R"))                 # grid layout, needed by biogeoregio_nc()
source(here("R", "biogeoregio_ch.R"))             # biogeoregio_nc(), by_region()

# ---- 1. Settings ----------------------------------------------------------
periods <- c("ref91-20", "gwl1.5", "gwl2.0", "gwl2.5", "gwl3.0")
labels  <- c("ref91-20" = "Reference\n1991-2020",
             "gwl1.5"   = "GWL 1.5 °C",
             "gwl2.0"   = "GWL 2.0 °C",
             "gwl2.5"   = "GWL 2.5 °C",
             "gwl3.0"   = "GWL 3.0 °C")
cols    <- c("ref91-20" = "grey55",               # reference grey, GWLs yellow to dark red
             "gwl1.5"   = "#d4a537",
             "gwl2.0"   = "#e07b39",
             "gwl2.5"   = "#c8432b",
             "gwl3.0"   = "#7f1d1d")
ylab    <- "Max. PCWD event length (days)"
obs_year   <- 2026                                # observed year, station Bern-Zollikofen ...
obs_region <- "Central Plateau"                   # ... shown in the panel of its region
obs_file   <- here("data-raw", "bern_drought_monitor", "Bern_pcwd_daily.csv")

# ---- 2. Inventory of the files: grid_ch_pcwd_maxlen_<model chain>_<period>.nc --------
files <- list.files(here("data", "pcwd_maxlen"), pattern = "^grid_ch_pcwd_maxlen_.*\\.nc$", full.names = TRUE)
if (length(files) == 0) stop("No maximum event length files in ", here("data", "pcwd_maxlen"),
                             "\nCheck that here() points to cwd_CH2025 and that 09_get_pcwd_maxlen_UBELIX.R has run.")
parts <- do.call(rbind, strsplit(sub("\\.nc$", "", basename(files)), "_"))
inv   <- data.frame(path = files, chain = parts[, 5], period = parts[, 6])
inv   <- inv[inv$period %in% periods, ]
print(table(inv$period))                          # 26 model chains per period (24 for GWL 3.0)

# ---- 3. Mean maximum event length over the domain, per year --------------------------
# cells outside the domain are NA and not counted, so every cell of the domain has the same weight
read_maxlen <- function(i) {
  nc <- nc_open(inv$path[i])
  x  <- ncvar_get(nc, "pcwd_maxlen", collapse_degen = FALSE)   # E x N x years
  nc_close(nc)
  x  <- matrix(x, ncol = dim(x)[3])                            # cells x years
  data.frame(chain = inv$chain[i], period = inv$period[i], year = seq_len(ncol(x)),
             maxlen = colMeans(x, na.rm = TRUE))
}
d <- do.call(rbind, lapply(seq_len(nrow(inv)), read_maxlen))

dir.create(here("tables"), showWarnings = FALSE)
write.csv(d, here("tables", "pcwd_maxlen_years_ch.csv"), row.names = FALSE)

# ---- 4. Violin plot per period over all years and model chains -------------------------
# outline: distribution of all years and model chains (kernel density estimate), all violins
# with the same maximum width (scale = "width") and cut at the smallest and largest value (trim);
# inner box: median and interquartile range
d$period_lab <- factor(labels[d$period], levels = labels[periods])
n_val   <- aggregate(maxlen ~ period_lab, d, length)                # values per violin
ref_med <- median(d$maxlen[d$period == "ref91-20"])

p_violin <- ggplot(d, aes(period_lab, maxlen, fill = cols[period], colour = cols[period])) +
  geom_hline(yintercept = ref_med, colour = cols[["ref91-20"]], linetype = "dashed", linewidth = 0.6) +
  geom_violin(alpha = 0.45, linewidth = 0.6, width = 0.8, scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.12, fill = "white", alpha = 1, linewidth = 0.5, outlier.shape = NA) +
  geom_text(data = n_val, aes(period_lab, 0, label = paste0("n = ", maxlen)),
            inherit.aes = FALSE, vjust = -0.5, size = 3.2, colour = "grey30") +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_y_continuous(limits = c(0, NA), breaks = seq(0, 360, by = 30),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = ylab) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey65", linetype = "dashed", linewidth = 0.4),
        axis.title.y       = element_text(face = "bold"),
        axis.text          = element_text(colour = "black"))

print(p_violin)
dir.create(here("figures"), showWarnings = FALSE)
ggsave(here("figures", "pcwd_maxlen_violin_ch.jpg"), p_violin, width = 7, height = 5, dpi = 300, bg = "white")

# ---- 5. Mean maximum event length per biogeographical region, per year --------------------
# same as section 3, but the mean is taken over the cells of each region instead of the whole domain;
# every cell takes the region that contains its centre (cells outside Switzerland are not counted)
read_maxlen_rast <- function(path) {
  r <- rast(path, subds = "pcwd_maxlen")
  crs(r) <- "EPSG:2056"                           # same CRS as the regions, also if it is not read from the file
  r
}
zones <- biogeoregio_nc()                         # region of every cell, from data/biogeoregio/grid_ch_biogeoregio.nc

read_maxlen_region <- function(i) {
  x <- by_region(read_maxlen_rast(inv$path[i]), zones, "mean")
  data.frame(chain = inv$chain[i], period = inv$period[i], region = x$region,
             n_cells = x$n_cells, year = x$layer, maxlen = x$value)
}
dr <- do.call(rbind, lapply(seq_len(nrow(inv)), read_maxlen_region))
write.csv(dr, here("tables", "pcwd_maxlen_years_region_ch.csv"), row.names = FALSE)

# ---- 6. Violin plot per period, one panel per biogeographical region ---------------------
# same as section 4; all panels have the same y axis; grey dashed line: median of the reference
# period of each region; black dashed line (Central Plateau only): observed maximum event length of obs_year
dr$period_lab <- factor(labels[dr$period], levels = labels[periods])
n_val_r   <- aggregate(maxlen ~ region + period_lab, dr, length)     # values per violin
ref_med_r <- aggregate(maxlen ~ region, dr[dr$period == "ref91-20", ], median)

# observed maximum event length of obs_year at the station, in the panel of obs_region only
# events as in 09: a run of consecutive days with PCWD > 0, assigned to the year of its peak; an event
# also ends where the deficit is reset (07: 50 mm below the event peak), which in the daily series
# shows as a drop of more than 50 mm from one day to the next (e.g. 314.4 mm -> 0.1 mm on 3 Dec 2026)
obs   <- read.csv(obs_file)
obs   <- obs[!is.na(obs$PCWD_FAO_MeteoSwiss), c("date", "year", "PCWD_FAO_MeteoSwiss")]
stopifnot(all(diff(as.Date(obs$date)) == 1))     # one row per day, no gaps
pcwd  <- obs$PCWD_FAO_MeteoSwiss
pos   <- pcwd > 0
reset <- c(FALSE, diff(pcwd) < -50)
start <- pos & (c(TRUE, !pos[-length(pos)]) | reset)  # first day of every event
id    <- ifelse(pos, cumsum(start), NA)
ev    <- do.call(rbind, lapply(split(seq_along(id), id), function(i)
  data.frame(len = length(i), peak_year = obs$year[i[which.max(pcwd[i])]])))
stopifnot(any(ev$peak_year == obs_year), obs_region %in% dr$region)
obs_line <- data.frame(region = obs_region, maxlen = max(ev$len[ev$peak_year == obs_year]),
                       label  = sprintf("Observed %d (BER)", obs_year))   # BER: MeteoSwiss abbreviation of Bern-Zollikofen

p_violin_r <- ggplot(dr, aes(period_lab, maxlen, fill = cols[period], colour = cols[period])) +
  geom_hline(data = ref_med_r, aes(yintercept = maxlen), colour = cols[["ref91-20"]],
             linetype = "dashed", linewidth = 0.6) +
  geom_hline(data = obs_line, aes(yintercept = maxlen), colour = "black",
             linetype = "dashed", linewidth = 0.6) +
  geom_violin(alpha = 0.45, linewidth = 0.6, width = 0.8, scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.12, fill = "white", alpha = 1, linewidth = 0.5, outlier.shape = NA) +
  # label after the violins, so the x axis is already discrete (0.5 = left edge of the panel)
  geom_text(data = obs_line, aes(0.5, maxlen, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = -0.5, size = 3.2) +
  geom_text(data = n_val_r, aes(period_lab, 0, label = paste0("n = ", maxlen)),
            inherit.aes = FALSE, vjust = -0.5, size = 3.2, colour = "grey30") +
  # "free" only to draw the axes in every panel; the limits below keep the same scale in all panels
  facet_wrap(~region, ncol = 2, scales = "free") +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_y_continuous(limits = c(0, max(dr$maxlen, obs_line$maxlen) * 1.06),   # room for the label of the observed line
                     breaks = seq(0, 360, by = 30),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = ylab) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey65", linetype = "dashed", linewidth = 0.4),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", size = 14, hjust = 0.5),
        axis.title.y       = element_text(face = "bold"),
        axis.text          = element_text(colour = "black"),
        panel.spacing      = unit(1.5, "lines"))

print(p_violin_r)
ggsave(here("figures", "pcwd_maxlen_violin_region_ch.jpg"), p_violin_r,
       width = 11, height = 12, dpi = 300, bg = "white")
