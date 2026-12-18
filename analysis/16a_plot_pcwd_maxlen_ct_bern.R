# run 09_get_pcwd_maxlen_UBELIX.R first to create the yearly maximum PCWD event lengths of all model chains and periods
# maximum PCWD event length in the canton of Bern, one violin per period, two figures
# (same methods as 13a_plot_pcwd_annmax_ct_bern.R):
#   1. mean maximum event length: per file (model chain x period) and year, the mean of the yearly
#      maximum event length over all cells of the canton
#   2. longest maximum event length: per file and year, the longest yearly maximum event length of
#      any cell of the canton
# cells of the canton: cell centre inside the canton of Bern, swissBOUNDARIES3D 2026-01
# (current boundary, without Moutier; R/canton_be.R)
# per period, all 30 years of all model chains are pooled in one violin
# (the placeholder years 0001-0030 are different simulated years in every model chain,
# so they are not compared year by year)
# reference grey, GWLs yellow to dark red; dashed line: median of the reference period;
# inner box: median and interquartile range, whiskers up to 1.5 x IQR (ggplot2 default)

library(here)
library(ncdf4)
library(terra)                                    # needed by R/nc_grid_ch.R and R/canton_be.R
library(ggplot2)
source(here("R", "nc_grid_ch.R"))                 # grid layout (E_vals, N_vals)
source(here("R", "canton_be.R"))                  # in_canton_be()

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

# ---- 2. Inventory of the files: grid_ch_pcwd_maxlen_<model chain>_<period>.nc --------
files <- list.files(here("data", "pcwd_maxlen"), pattern = "^grid_ch_pcwd_maxlen_.*\\.nc$", full.names = TRUE)
if (length(files) == 0) stop("No maximum event length files in ", here("data", "pcwd_maxlen"),
                             "\nCheck that here() points to cwd_CH2025 and that 09_get_pcwd_maxlen_UBELIX.R has run.")
parts <- do.call(rbind, strsplit(sub("\\.nc$", "", basename(files)), "_"))
inv   <- data.frame(path = files, chain = parts[, 5], period = parts[, 6])
inv   <- inv[inv$period %in% periods, ]
print(table(inv$period))                          # 26 model chains per period (24 for GWL 3.0)

# ---- 3. Mean and longest maximum event length over the canton of Bern, per year ----------
# only the cells of the canton; cells without data (NA, e.g. lakes) are not counted,
# so every cell with data has the same weight
in_be <- in_canton_be()                           # one value per cell, in the order of the files
message(sum(in_be), " cells in the canton of Bern")

read_maxlen <- function(i) {
  nc <- nc_open(inv$path[i])
  x  <- ncvar_get(nc, "pcwd_maxlen", collapse_degen = FALSE)   # E x N x years
  nc_close(nc)
  x  <- matrix(x, ncol = dim(x)[3])                            # cells x years
  stopifnot(nrow(x) == length(in_be))
  x  <- x[in_be, , drop = FALSE]                               # cells of the canton x years
  data.frame(chain = inv$chain[i], period = inv$period[i], year = seq_len(ncol(x)),
             maxlen     = colMeans(x, na.rm = TRUE),
             maxlen_max = apply(x, 2, max, na.rm = TRUE))
}
d <- do.call(rbind, lapply(seq_len(nrow(inv)), read_maxlen))
d$period_lab <- factor(labels[d$period], levels = labels)      # x axis in the order of `periods`

dir.create(here("tables"), showWarnings = FALSE)
write.csv(d[c("chain", "period", "year", "maxlen", "maxlen_max")],
          here("tables", "pcwd_maxlen_years_ct_be.csv"), row.names = FALSE)

# ---- 4. Violin plot per period over all years and model chains -------------------------
# outline: distribution of all years and model chains (kernel density estimate), all violins
# with the same maximum width (scale = "width") and cut at the smallest and largest value (trim);
# inner box: median and interquartile range; dashed line: median of the reference period;
# n = number of years x model chains per period
plot_violin <- function(var, ylab) {
  ref_med <- median(d[[var]][d$period == "ref91-20"])
  n_val   <- aggregate(d[var], d["period_lab"], length)
  ggplot(d, aes(period_lab, .data[[var]], fill = cols[period], colour = cols[period])) +
    geom_hline(yintercept = ref_med, colour = cols[["ref91-20"]], linetype = "dashed", linewidth = 0.6) +
    geom_violin(alpha = 0.45, linewidth = 0.6, width = 0.8, scale = "width", trim = TRUE) +
    geom_boxplot(width = 0.12, fill = "white", alpha = 1, linewidth = 0.5, outlier.shape = NA) +
    geom_text(data = n_val, aes(period_lab, 0, label = paste0("n = ", .data[[var]])),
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
}

dir.create(here("figures"), showWarnings = FALSE)

# ---- 5. Figure 1: mean maximum event length over the canton of Bern ------------------------
p_violin <- plot_violin("maxlen", "Max. PCWD event length (days)")
print(p_violin)
ggsave(here("figures", "pcwd_maxlen_violin_ct_be.jpg"), p_violin, width = 7, height = 5, dpi = 300, bg = "white")

# ---- 6. Figure 2: longest maximum event length over the canton of Bern ---------------------
p_violin_max <- plot_violin("maxlen_max", "Longest max. PCWD event length (days)")
print(p_violin_max)
ggsave(here("figures", "pcwd_maxlen_max_violin_ct_be.jpg"), p_violin_max, width = 7, height = 5, dpi = 300, bg = "white")
