#!/usr/bin/env Rscript
#SBATCH --job-name=model_Rn
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker
#SBATCH --partition=cpu-invest
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=2G
#SBATCH --output=ubelix_logs/model_Rn_%j.log

# Train the two-step random forest for net radiation (Rn)
# step 1: one global radiation (Rg) random forest per model chain on the CH2025 DAILY-LOCAL data
# step 2: one Rn random forest at four SwissMetNet stations on the Rg simulated by the step 1 models
# both are evaluated with leave-one-station-out cross-validation (CV)
# outputs: data/radiation_models/ (training subset, rg_model_rf_<chain>.rds, rn_model_rf.rds),
#          tables/rg_*.csv and tables/rn_*.csv (CV errors), figures/rg_cv_*.jpg and figures/rn_cv_obs_vs_pred.jpg

# Step 1: Train one Rg random forest per model chain on the CH2025 DAILY-LOCAL data

library(here)
library(dplyr)
library(ggplot2)

# Step 1.1: Settings
dir_in_local <- here("data-raw", "CH2025", "DAILY_LOCAL")
dir_in_rsw   <- here("data", "rsw-cc")
dir_model    <- here("data", "radiation_models")
file_train   <- file.path(dir_model, "rg_training.rds")
vars         <- c("pr", "tasmin", "tasmax", "rsds")
n_per_group  <- 100            # days per station x period x chain (each chain model sees only its own rows)
n_trees      <- 100
seed         <- 1
n_threads    <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
x_vars       <- c("pr", "tasmin", "tasmax", "rsw_cc", "elev")
fml          <- reformulate(x_vars, response = "rsds")
for (d in c(dir_model, here("tables"), here("figures"))) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Step 1.2: Helper functions
# reader for one CH2025 csv (table starts at line "DATE;")
read_ch2025 <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  out   <- read.delim(text = lines[which(startsWith(lines, "DATE;"))[1]:length(lines)],
                      sep = ";", check.names = FALSE, na.strings = c("", "NA", "NaN"))
  out$DATE <- as.Date(out$DATE)
  attr(out, "elev") <- as.numeric(sub("^STATION_HEIGHT;", "", lines[startsWith(lines, "STATION_HEIGHT;")][1]))
  out
}

# day of year on 365_day calendar (Feb 29 takes Feb 28)
md_365  <- format(seq(as.Date("2025-01-01"), by = "day", length.out = 365), "%m-%d")
doy_365 <- function(date) match(sub("02-29", "02-28", format(date, "%m-%d")), md_365)

# join Rsw-cc of station by day of year
add_rsw <- function(d) {
  rsw <- bind_rows(lapply(unique(d$station), function(s) {
    x <- read.csv(file.path(dir_in_rsw, paste0("meteoland_", tolower(s), "_rswcc.csv")))
    stopifnot(nrow(x) == 365)
    data.frame(station = s, doy = x$doy, rsw_cc = x$rsw_cc)
  }))
  d <- left_join(mutate(d, doy = doy_365(date)), rsw, by = c("station", "doy"))
  stopifnot(!anyNA(d$rsw_cc))
  d
}

# random forest; min = 0 clips Rg predictions (Rn can be negative)
fit_rf <- function(d, formula) {
  set.seed(seed)
  ranger::ranger(formula, data = d, num.trees = n_trees, num.threads = n_threads)
}
predict_rf <- function(fit, newdata, min = -Inf) {
  pmax(predict(fit, newdata, num.threads = n_threads)$predictions, min)
}

# error table of columns obs and pred, grouped by ..., written to tables/[name].csv
save_summ <- function(d, name, ...) {
  out <- d |> group_by(...) |>
    summarise(MAE = mean(abs(pred - obs)), RMSE = sqrt(mean((pred - obs)^2)), Bias = mean(pred - obs),
              R2 = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2))
  write.csv(out, here("tables", paste0(name, ".csv")), row.names = FALSE)
  invisible(out)
}

# figures
save_fig <- function(name, p, width = 6, height = 6) {
  ggsave(here("figures", paste0(name, ".jpg")), p + theme_bw(), width = width, height = height, dpi = 200)
}
plot_obs_pred <- function(d, var) {
  ggplot(d, aes(obs, pred)) + geom_bin2d(bins = 60) + geom_abline(colour = "red") +
    scale_fill_viridis_c(trans = "log10") + coord_equal() +
    labs(x = paste("Observed", var, "(W m-2)"), y = paste("Predicted", var, "(W m-2)"), fill = "n")
}

# Step 1.3: File inventory
files <- list.files(dir_in_local, recursive = TRUE, full.names = TRUE,
                    pattern = "^ogd-climate-scenarios-ch2025_[A-Za-z0-9]+_[a-z]+_.+\\.csv$")
parts <- do.call(rbind, strsplit(sub("\\.csv$", "", basename(files)), "_"))
inv   <- data.frame(path = files, station = toupper(parts[, 2]), var = parts[, 3], period = parts[, 4])
inv   <- inv[inv$var %in% vars, ]

# Step 1.4: Training subset of n_per_group random complete days per station x period x chain
build_training <- function(inv) {
  set.seed(seed)
  sets <- unique(inv[, c("station", "period")])
  bind_rows(lapply(seq_len(nrow(sets)), function(i) {
    sub <- inv[inv$station == sets$station[i] & inv$period == sets$period[i], ]
    x   <- lapply(setNames(vars, vars), function(v) read_ch2025(sub$path[sub$var == v]))
    chains <- Reduce(intersect, lapply(x, function(d) setdiff(names(d), "DATE")))
    bind_rows(lapply(chains, function(ch) {
      d   <- as.data.frame(lapply(x, function(v) v[[ch]]))
      idx <- which(complete.cases(d))
      idx <- idx[sample.int(length(idx), min(n_per_group, length(idx)))]
      data.frame(station = sets$station[i], elev = attr(x$pr, "elev"),
                 period = sets$period[i], chain = ch, date = x$pr$DATE[idx], d[idx, ])
    }))
  }))
}

# rebuilt if stations are missing or n_per_group changed
train <- if (file.exists(file_train)) readRDS(file_train)
if (is.null(train) || !all(unique(inv$station) %in% train$station) ||
    !identical(attr(train, "n_per_group"), n_per_group)) {
  train <- build_training(inv)
  attr(train, "n_per_group") <- n_per_group
  saveRDS(train, file_train)
}
train <- add_rsw(train[train$station %in% unique(inv$station), ])

# Step 1.5: Final random forest per model chain on all stations: rg_model_rf_[chain].rds
chains  <- sort(unique(train$chain))
rg_fits <- lapply(setNames(chains, chains), function(ch) {
  message("Rg model: ", ch)
  fit <- fit_rf(train[train$chain == ch, ], fml)
  saveRDS(list(model = fit, predictors = x_vars, chain = ch),
          file.path(dir_model, paste0("rg_model_rf_", ch, ".rds")))
  fit
})

# Step 1.6: Leave-one-station-out CV within each model chain
# with one model per chain, the bias of each chain should be close to zero
cv <- bind_rows(lapply(chains, function(ch) {
  message("CV: ", ch)
  d <- train[train$chain == ch, ]
  bind_rows(lapply(sort(unique(d$station)), function(st) {
    tst <- d[d$station == st, ]
    data.frame(tst[c("station", "elev", "chain")], obs = tst$rsds,
               pred = predict_rf(fit_rf(d[d$station != st, ], fml), tst, min = 0))
  }))
}))
cv$band <- cut(cv$elev, c(0, 500, 1000, 1500, 2000, Inf),
               labels = c("<500", "500-1000", "1000-1500", "1500-2000", ">2000"))

save_summ(cv, "rg_cv_overall")
by_station <- save_summ(cv, "rg_cv_station", station, elev)
save_summ(cv, "rg_cv_elevation", band)
save_summ(cv, "rg_cv_chain", chain)
by_chain_station <- save_summ(cv, "rg_cv_chain_station", chain, station)

# Step 1.7: Figures
save_fig("rg_cv_obs_vs_pred", plot_obs_pred(cv, "rsds"))
save_fig("rg_cv_rmse_by_elevation",
         ggplot(by_station, aes(elev, RMSE)) + geom_point() +
           labs(x = "Station elevation (m)", y = "RMSE (W m-2)"), height = 4)
save_fig("rg_cv_bias_by_chain",
         ggplot(by_chain_station, aes(Bias, reorder(chain, Bias, median))) +
           geom_vline(xintercept = 0, colour = "red") + geom_boxplot(outlier.size = 0.8) +
           labs(x = "Bias per station (W m-2, predicted - observed)", y = NULL),
         width = 7, height = 0.3 * length(chains) + 1.5)


# Step 2: Train one Rn random forest on the four SwissMetNet stations that measure all four components
# (incoming shortwave, reflected shortwave, incoming longwave, outgoing longwave)
# Rn ~ Rg + Tmin + Tmax + Prec + Rsw-cc, trained with the Rg simulated by each chain's step 1 model
# on the observed SwissMetNet weather (all chains stacked): one Rn model for all chains,
# the chain specific signal enters through the Rg of each chain's step 1 model

# Step 2.1: Settings
dir_in_smn   <- here("data-raw", "swissmetnet")
smn_url      <- "https://data.geo.admin.ch/ch.meteoschweiz.ogd-smn"
smn_stations <- c("ALT", "MAG", "PAY", "TAE")   # only stations measuring all four components
x_vars_rn    <- c("rg", "tasmin", "tasmax", "pr", "rsw_cc")   # rg: simulated by step 1, in training and in 06
fml_rn       <- reformulate(x_vars_rn, response = "rn")
dir.create(dir_in_smn, showWarnings = FALSE, recursive = TRUE)
stopifnot(smn_stations %in% train$station)

# Step 2.2: Download and read historical daily csv of the four stations, derive observed Rn
# Rn = global radiation (gre000d0) - reflected shortwave (osr000d0)
#      + incoming longwave (oli000d0) - outgoing longwave (olo000d0)   (all in W m-2, daily means)
# elevation comes from training data, the four stations are all Rg model stations
read_smn <- function(s) {
  f <- file.path(dir_in_smn, paste0("ogd-smn_", tolower(s), "_d_historical.csv"))
  if (!file.exists(f)) {
    download.file(file.path(smn_url, tolower(s), basename(f)), paste0(f, ".part"),
                  mode = "wb", method = "libcurl", quiet = TRUE)
    file.rename(paste0(f, ".part"), f)
  }
  x <- read.delim(f, sep = ";", na.strings = c("", "NA"))
  data.frame(station = s, date = as.Date(x$reference_timestamp, "%d.%m.%Y"),
             elev   = train$elev[match(s, train$station)],
             pr     = x$rre150d0, tasmin = x$tre200dn, tasmax = x$tre200dx,
             rg_obs = x$gre000d0,
             rn     = x$gre000d0 - x$osr000d0 + x$oli000d0 - x$olo000d0)
}
smn <- bind_rows(lapply(smn_stations, read_smn))
smn <- add_rsw(smn[complete.cases(smn), ])

# Step 2.3: Simulated Rg of each chain's step 1 model on the observed SwissMetNet weather
# (clipped at 0, as in 06); one row per chain x station x day, observed Rg kept only for the check
smn_chain <- bind_rows(lapply(chains, function(ch)
  data.frame(chain = ch, smn, rg = predict_rf(rg_fits[[ch]], smn, min = 0))))
save_summ(mutate(smn_chain, obs = rg_obs, pred = rg), "rg_check_smn", chain, station)

# Step 2.4: Leave-one-station-out CV over the four stations on the simulated Rg
# (no clipping, Rn can be negative)
cv_rn <- bind_rows(lapply(smn_stations, function(st) {
  message("CV Rn: ", st)
  tst <- smn_chain[smn_chain$station == st, ]
  data.frame(tst[c("chain", "station", "elev", "date")], obs = tst$rn,
             pred = predict_rf(fit_rf(smn_chain[smn_chain$station != st, ], fml_rn), tst))
}))
save_summ(cv_rn, "rn_cv_overall")
save_summ(cv_rn, "rn_cv_station", station, elev)
save_summ(cv_rn, "rn_cv_chain", chain)
save_summ(cv_rn, "rn_cv_chain_station", chain, station)

# Step 2.5: Final Rn random forest on all four stations and all chains
saveRDS(list(model = fit_rf(smn_chain, fml_rn), predictors = x_vars_rn),
        file.path(dir_model, "rn_model_rf.rds"))

# Step 2.6: Figures
save_fig("rn_cv_obs_vs_pred", plot_obs_pred(cv_rn, "Rn") + facet_wrap(~station), width = 8, height = 8)
