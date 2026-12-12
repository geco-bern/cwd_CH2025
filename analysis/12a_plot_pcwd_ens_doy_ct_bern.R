# run 07_apply_pcwd_UBELIX.R first
# daily PCWD against day of year for the canton of Bern, model chain ensemble:
#   1. per model chain, period and day: mean PCWD over all cells of the canton
#      (cell centre inside the canton of Bern, swissBOUNDARIES3D 2026-01, R/canton_be.R;
#      cells without data, e.g. lakes, are not counted)
#   2. per period and day of year: all years of all model chains are pooled (30 years x 26
#      chains = 780 canton means per day, 720 for GWL 3.0) and summarised by their mean (line),
#      interquartile range (dark band) and 5-95% quantile range (light band); the bands contain
#      both the variability from year to year and the spread between the model chains
# shows what PCWD can occur in individual years, averaged over the canton (single cells can
# reach much higher deficits than the canton mean)
# one figure per period (reference period and the four GWLs), all with the same y axis;
# the GWL figures also show the ensemble mean of the reference period (dashed) for comparison;
# one more figure with all periods stacked (reference on top, then GWL 1.5 to 3.0)
# the daily canton mean per model chain and year is saved to tables/, the figures to figures/

library(here)
library(ncdf4)
library(terra)                                    # needed by R/nc_grid_ch.R and R/canton_be.R
library(ggplot2)
library(parallel)
source(here("R", "nc_grid_ch.R"))                 # grid layout (E_vals, N_vals, n_days)
source(here("R", "canton_be.R"))                  # in_canton_be()

# ---- 1. Settings ----------------------------------------------------------
region  <- "canton of Bern"
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

periods <- c("ref91-20", "gwl1.5", "gwl2.0", "gwl2.5", "gwl3.0")
labels  <- c("ref91-20" = "Reference 1991-2020",
             "gwl1.5"   = "GWL 1.5 °C",
             "gwl2.0"   = "GWL 2.0 °C",
             "gwl2.5"   = "GWL 2.5 °C",
             "gwl3.0"   = "GWL 3.0 °C")
cols    <- c("ref91-20" = "grey55",               # reference grey, GWLs yellow to dark red
             "gwl1.5"   = "#d4a537",              # (as in 13_plot_pcwd_annmax.R)
             "gwl2.0"   = "#e07b39",
             "gwl2.5"   = "#c8432b",
             "gwl3.0"   = "#7f1d1d")
col_ref <- cols[["ref91-20"]]                     # reference period, also its dashed line in the GWL figures

# ---- 2. Inventory of the PCWD files: grid_ch_pcwd_<model chain>_<period>.nc ---------
pcwd_dir <- here("data", "pcwd")
files    <- list.files(pcwd_dir, pattern = "^grid_ch_pcwd_.*\\.nc$", full.names = TRUE)
parts    <- do.call(rbind, strsplit(sub("\\.nc$", "", basename(files)), "_"))
inv      <- data.frame(path = files, chain = parts[, 4], period = parts[, 5])
inv      <- inv[inv$period %in% periods, ]
print(table(inv$period))                          # 26 model chains per period (24 for GWL 3.0)

# ---- 3. Daily mean PCWD over the canton, per model chain and period (all 30 years) ----
# only the bounding box of the canton is read, one year (365 days = one chunk of the files)
# at a time, so a file never has to fit into memory as a whole
in_be <- matrix(in_canton_be(), nrow = length(E_vals))   # E x N (south to north), as in the files
box_E <- range(which(rowSums(in_be) > 0))                # bounding box of the canton
box_N <- range(which(colSums(in_be) > 0))
in_box <- as.vector(in_be[box_E[1]:box_E[2], box_N[1]:box_N[2]])   # canton cells within the box
n_years <- n_days / 365
message(sum(in_box), " cells in the canton of Bern")

read_canton <- function(i) {
  nc <- nc_open(inv$path[i])
  on.exit(nc_close(nc))
  pcwd <- unlist(lapply(seq_len(n_years), function(y) {
    x <- ncvar_get(nc, "pcwd", start = c(box_E[1], box_N[1], (y - 1) * 365 + 1),
                   count = c(diff(box_E) + 1, diff(box_N) + 1, 365), collapse_degen = FALSE)
    x <- matrix(x, ncol = 365)[in_box, , drop = FALSE]   # cells of the canton x days
    colMeans(x, na.rm = TRUE)                            # every cell with data has the same weight
  }))
  stopifnot(length(pcwd) == n_days, !anyNA(pcwd))
  data.frame(chain = inv$chain[i], period = inv$period[i],
             year  = rep(1:n_years, each = 365), doy = rep(1:365, times = n_years),  # 365_day calendar
             pcwd  = pcwd)
}

res <- mclapply(seq_len(nrow(inv)), read_canton, mc.cores = n_cores)
stopifnot(vapply(res, is.data.frame, NA))         # a failed worker returns an error object
chains <- do.call(rbind, res)

dir.create(here("tables"), showWarnings = FALSE)
saveRDS(chains, here("tables", "pcwd_doy_be_chain_years.rds"))     # ~1.4 million rows, too big for csv

# ---- 4. Statistics over all years of all model chains, per period and day of year ----
ens <- do.call(rbind, lapply(split(chains, list(chains$period, chains$doy), drop = TRUE), function(x)
  data.frame(period = x$period[1], doy = x$doy[1],
             n_chains = length(unique(x$chain)), n_values = nrow(x),
             mean = mean(x$pcwd),
             q05  = quantile(x$pcwd, 0.05, names = FALSE),
             q25  = quantile(x$pcwd, 0.25, names = FALSE),
             q75  = quantile(x$pcwd, 0.75, names = FALSE),
             q95  = quantile(x$pcwd, 0.95, names = FALSE))))

y_max  <- max(ens$q95)                            # same y axis in all figures
ens_ref <- ens[ens$period == "ref91-20", ]

# ---- 5. One figure per period -------------------------------------------------
month_start <- cumsum(c(1, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30))   # doy of the 1st
dir.create(here("figures"), showWarnings = FALSE)

for (per in periods) {
  e   <- ens[ens$period == per, ]
  if (nrow(e) == 0) { message("No files for ", per); next }
  col <- cols[[per]]

  p <- ggplot(e, aes(doy)) +
    geom_ribbon(aes(ymin = q05, ymax = q95, fill = "5-95% range"), alpha = 0.25) +
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = "Interquartile range"), alpha = 0.45) +
    geom_line(aes(y = mean, colour = "Ensemble mean", linetype = "Ensemble mean"), linewidth = 1)

  if (per != "ref91-20") {
    p <- p + geom_line(data = ens_ref, aes(y = mean, colour = "Ensemble mean, reference 1991-2020",
                                           linetype = "Ensemble mean, reference 1991-2020"),
                       linewidth = 0.6)
  }

  p <- p +
    scale_fill_manual(values = c("5-95% range" = col, "Interquartile range" = col),
                      breaks = c("Interquartile range", "5-95% range"), name = NULL) +
    scale_colour_manual(values = c("Ensemble mean" = col, "Ensemble mean, reference 1991-2020" = col_ref),
                        name = NULL) +
    scale_linetype_manual(values = c("Ensemble mean" = "solid", "Ensemble mean, reference 1991-2020" = "dashed"),
                          name = NULL) +
    guides(fill = guide_legend(override.aes = list(alpha = c(0.45, 0.25)), order = 2),
           colour = guide_legend(order = 1), linetype = guide_legend(order = 1)) +
    scale_x_continuous(breaks = month_start, labels = month.abb,
                       limits = c(1, 365), expand = expansion(add = 2)) +
    scale_y_continuous(limits = c(0, y_max * 1.05), expand = c(0, 0)) +
    labs(title    = sprintf("Daily PCWD, mean over the %s, %s", region, labels[per]),
         subtitle = sprintf("Mean over all cells of the canton per day; all %d years of %d model chains pooled (%d values per day); deficit reset 50 mm below the event peak",
                            n_years, e$n_chains[1], e$n_values[1]),
         x = NULL, y = "PCWD (mm)") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major   = element_line(colour = "grey92"),
          plot.subtitle      = element_text(colour = "#52514e", size = 9),
          legend.position    = "bottom",
          legend.text        = element_text(size = 9))

  ggsave(here("figures", sprintf("pcwd_doy_be_ensemble_%s.jpg", per)),
         p, width = 10, height = 5.5, dpi = 300, bg = "white")
  message("Saved figure for ", per)
}

# ---- 6. All periods stacked in one figure ----------------------------------------
# panel labels with the number of model chains, panels in the order of `periods`
per_avail <- periods[periods %in% ens$period]
n_ch      <- sapply(per_avail, function(per) ens$n_chains[ens$period == per][1])
strip     <- setNames(sprintf("%s (%d model chains)", labels[per_avail], n_ch), per_avail)

ens$panel <- factor(strip[ens$period], levels = strip)
ens$col   <- unname(cols[ens$period])

# reference ensemble mean repeated in every GWL panel
ref_lines <- do.call(rbind, lapply(setdiff(per_avail, "ref91-20"), function(per)
  data.frame(ens_ref[c("doy", "mean")], panel = strip[[per]])))
ref_lines$panel <- factor(ref_lines$panel, levels = strip)

p_all <- ggplot(ens, aes(doy)) +
  geom_ribbon(aes(ymin = q05, ymax = q95, fill = col, alpha = "5-95% range")) +
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = col, alpha = "Interquartile range")) +
  geom_line(aes(y = mean, colour = col, linetype = "Ensemble mean"), linewidth = 0.8) +
  geom_line(data = ref_lines, aes(y = mean, linetype = "Ensemble mean, reference 1991-2020"),
            colour = col_ref, linewidth = 0.5) +
  facet_wrap(~panel, ncol = 1) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_alpha_manual(values = c("Interquartile range" = 0.45, "5-95% range" = 0.25),
                     name = NULL) +
  scale_linetype_manual(values = c("Ensemble mean" = "solid", "Ensemble mean, reference 1991-2020" = "dashed"),
                        name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = c("grey20", col_ref)), order = 1),
         alpha    = guide_legend(override.aes = list(fill = "grey30"), order = 2)) +
  scale_x_continuous(breaks = month_start, labels = month.abb,
                     limits = c(1, 365), expand = expansion(add = 2)) +
  scale_y_continuous(limits = c(0, y_max * 1.05), expand = c(0, 0)) +
  labs(title    = sprintf("Daily PCWD, mean over the %s, model chain ensemble", region),
       subtitle = sprintf("Mean over all cells of the canton per day; all %d years of all model chains pooled per day of year; deficit reset 50 mm below the event peak",
                          n_years),
       x = NULL, y = "PCWD (mm)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major   = element_line(colour = "grey92"),
        panel.spacing      = unit(0.8, "lines"),
        strip.text         = element_text(hjust = 0, face = "bold"),
        plot.subtitle      = element_text(colour = "#52514e", size = 9),
        legend.position    = "bottom",
        legend.text        = element_text(size = 9))

ggsave(here("figures", "pcwd_doy_be_ensemble_all.jpg"),
       p_all, width = 9, height = 2.3 * length(per_avail) + 1.5, dpi = 300, bg = "white")
message("Saved stacked figure")
