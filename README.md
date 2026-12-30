# Drought Projections for Switzerland

The aim of this project is to quantify how drought, expressed as the potential cumulative water deficit (PCWD), changes across Switzerland at different global warming levels (GWLs) in the CH2025 climate projections (MeteoSwiss and ETH Zurich, 2025). In particular, changes in temporal and spatial patterns of future drought events are investigated and compared to a reference period of 1991-2020.

## Project overview

Contains data and code for creating:

- Daily PCWD for every cell of the 1 km grid over Switzerland, model chain and global warming level, and from it the annual maximum PCWD and the maximum PCWD event length per year.
- Visualisation and summary of how drought changes with warming, for the site Bern-Zollikofen, the canton of Bern, the biogeographical regions and all of Switzerland.

## Workflow

The scripts in `analysis/` are numbered in the order they are run.

0. `Rscript analysis/00_setup_UBELIX.R` installs all required R packages, including the cwd R package (Stocker, 2026). Run it once before the first job.
1. `sbatch analysis/01_get_data_CH2025_UBELIX.R` downloads the CH2025 DAILY-GRIDDED and DAILY-LOCAL files from the MeteoSwiss STAC API to `data-raw/CH2025/`. Files already on disk are skipped.
2. `sbatch analysis/02_eliminate_NA_CH2025_UBELIX.R` fills missing values in the gridded files with the monthly mean of the same cell and reports the number of filled values per file in `tables/`.
3. `sbatch analysis/03_calc_rsw-cc_UBELIX.R` calculates the daily shortwave radiation at the top of the atmosphere (Rsw-cc) for the stations and the grid with meteoland (De Cáceres et al., 2018).
4. `sbatch analysis/04_elevation_UBELIX.R` downloads DHM25, resamples it to the CH2025 1 km grid and checks for grid cells with climate data but no elevation.
5. `sbatch analysis/05_model_Rn_UBELIX.R` trains one random forest for global radiation (Rg) per model chain on the CH2025 stations, and one random forest for net radiation (Rn) on four SwissMetNet stations. Both are evaluated with leave-one-station-out cross-validation.
6. `sbatch analysis/06_simulate_Rn_UBELIX.R` applies both models to the gridded data to simulate daily Rn.
7. `sbatch analysis/07_apply_pcwd_UBELIX.R` calculates daily PET (Priestley and Taylor, 1972), snow melt and PCWD on the grid with the cwd R package, and writes the daily PCWD and a table of all PCWD events.
8. `sbatch analysis/08_get_pcwd_annmax_UBELIX.R` takes the annual maximum PCWD of every grid cell.
9. `sbatch analysis/09_get_pcwd_maxlen_UBELIX.R` takes the maximum PCWD event length per year of every grid cell.
10. `Rscript analysis/10_plot_vars_daily_bern.R` plots the daily liquid water to the soil, PET and PCWD at Bern-Zollikofen for one example year (one model chain, GWL 3.0).
11. `Rscript analysis/11_plot_pcwd_sing_doy_bern.R` plots the daily PCWD of every year at Bern-Zollikofen for one model chain and GWL.
12. `Rscript analysis/12_plot_pcwd_ens_doy_bern.R` plots the daily PCWD at Bern-Zollikofen over all model chains per period, compared with the observed PCWD 1991-2020 and 2026.
    - `Rscript analysis/12a_plot_pcwd_ens_doy_ct_bern.R` does the same for the mean over the canton of Bern.
13. `Rscript analysis/13_plot_pcwd_annmax.R` plots the annual maximum PCWD per period for Switzerland and per biogeographical region.
    - `Rscript analysis/13a_plot_pcwd_annmax_ct_bern.R` does the same for the canton of Bern.
14. `Rscript analysis/14_plot_pcwd_median_annmax_map.R` maps the median annual maximum PCWD per period.
    - `Rscript analysis/14a_plot_pcwd_median_annmax_map_ct_bern.R` does the same for the canton of Bern.
15. `Rscript analysis/15_plot_pcwd_max_annmax_map.R` maps the largest annual maximum PCWD per period.
    - `Rscript analysis/15a_plot_pcwd_max_annmax_map_ct_bern.R` does the same for the canton of Bern.
16. `Rscript analysis/16_plot_pcwd_maxlen.R` plots the maximum PCWD event length per year and period for Switzerland and per biogeographical region.
    - `Rscript analysis/16a_plot_pcwd_maxlen_ct_bern.R` does the same for the canton of Bern.
17. `Rscript analysis/17_plot_pet_comp.R` compares the Priestley-Taylor PET of the reference period with the observations-based FAO PET at Bern-Zollikofen.
18. `Rscript analysis/18_plot_NA_CH2025.R` plots the number of missing values filled in step 2, per variable, model chain, period and year.

The following helper functions are stored in `R/`:

- `biogeoregio_ch.R`: downloads the biogeographical regions of Switzerland (FOEN), assigns each grid cell to a region and summarises values per region.
- `canton_be.R`: downloads the boundary of the canton of Bern (swissBOUNDARIES3D) and selects the grid cells inside the canton.
- `nc_grid_ch.R`: layout of the CH2025 1 km grid (CH1903+ / LV95) and functions to create and write NetCDF files on this grid.
- `pcwd_colours.R`: shared colour classes for the PCWD maps, so that the same value has the same colour in every map.
- `stations_overview_local.R`: standalone script that plots an overview of the CH2025 stations (available variables, map and elevation).

## Data

The following data were obtained from external sources and are stored in `data-raw/`. Because of their size they are not included in this repository. The CH2025 files can be downloaded with `analysis/01_get_data_CH2025_UBELIX.R`, DHM25 with `analysis/04_elevation_UBELIX.R` and the SwissMetNet radiation with `analysis/05_model_Rn_UBELIX.R`. The biogeographical regions, the boundary of the canton of Bern and the national border are downloaded by the scripts that use them. The observed PCWD at Bern-Zollikofen in `data-raw/bern_drought_monitor/` can be generated by running the [bern_drought_monitor](https://github.com/geco-bern/bern_drought_monitor) repository.

### Climate CH2025

- DAILY-GRIDDED: daily mean, minimum and maximum temperature (tas, tasmin, tasmax) and precipitation (pr) on a 1 km grid. There is one NetCDF file per variable, model chain and GWL, each covering 30 years in a 365-day calendar (MeteoSwiss and ETH Zurich, 2025).
- DAILY-LOCAL: the same variables plus daily global radiation (rsds) at stations. Rsds is used to train the Rg model (MeteoSwiss and ETH Zurich, 2025).

### SwissMetNet radiation

- Daily measurements of incoming and outgoing shortwave and longwave radiation at Altdorf, Magadino, Payerne and Aadorf, the four stations that measure all four components. Observed Rn is derived from these and used to train the Rn model (MeteoSwiss, n.d.).

### Elevation

- DHM25, the digital height model of swisstopo with a grid size of 200 m. It is resampled to the 1 km grid to calculate atmospheric pressure (swisstopo, n.d.).

### Bern drought monitor

- `Bern_pcwd_daily.csv`: daily PET (FAO-56 Penman-Monteith) and PCWD calculated from the observations at the MeteoSwiss station Bern-Zollikofen. It is generated by `analysis/01_calc_pcwd.R` in the [bern_drought_monitor](https://github.com/geco-bern/bern_drought_monitor) repository (stored there in `data/`) and used to compare the projections with observed PCWD and PET.

## Project structure

```
├── README.md                <- The top-level README includes instructions to use this repository
│
├── LICENSE                  <- CC BY-SA 4.0 license text
│
├── cwd_CH2025.Rproj         <- R project file
│
├── .gitignore               <- file indicating which files should be ignored when pushing
│
├── analysis/                <- R scripts of the workflow, numbered in the order they are run
│
├── R/                       <- helper functions sourced by the scripts in analysis/, and the
│                               station overview script
│
├── data-raw/                <- data from external sources
│   ├── CH2025/              <- CH2025 DAILY-GRIDDED and DAILY-LOCAL files
│   ├── DHM25/               <- digital height model of swisstopo
│   ├── swissmetnet/         <- SwissMetNet radiation measurements
│   ├── bern_drought_monitor/ <- observed PET and PCWD at Bern-Zollikofen
│   ├── biogeoregio/         <- biogeographical regions of Switzerland
│   ├── swissboundaries3d/   <- boundary of the canton of Bern
│   └── gadm/                <- national border of Switzerland (station map)
│
├── data/                    <- data produced by the workflow
│   ├── elevation/           <- elevation on the CH2025 1 km grid
│   ├── rsw-cc/              <- shortwave radiation at top of the atmosphere for stations and the grid
│   ├── radiation_models/    <- trained random forests for Rg and Rn
│   ├── netradiation_sim/    <- simulated daily Rn on the grid
│   ├── pcwd/                <- daily PCWD and PCWD event tables on the grid
│   ├── pcwd_annmax/         <- annual maximum PCWD on the grid
│   ├── pcwd_maxlen/         <- maximum PCWD event length per year on the grid
│   └── biogeoregio/         <- biogeographical regions on the CH2025 1 km grid
│
├── figures/                 <- figures produced by the workflow
│
├── tables/                  <- tables produced by the workflow
│
└── ubelix_logs/             <- SLURM log files of UBELIX jobs
```

## Dependencies

All required R packages are installed by `analysis/00_setup_UBELIX.R`, on UBELIX or locally:

``` r
use_pkgs <- c(
  "here",                       # paths relative to the project root
  "jsonlite",                   # CH2025 download (STAC API)
  "digest",                     # checksums of downloaded files
  "ncdf4",                      # NetCDF files
  "terra",                      # rasters and vectors
  "meteoland",                  # shortwave radiation at the top of the atmosphere
  "ranger",                     # random forests for Rg and Rn
  "dplyr",                      # data handling
  "ggplot2",                    # figures
  "scales",                     # axis labels
  "readr", "stringr", "tidyr",  # station overview (R/stations_overview_local.R)
  "ggrepel", "geodata",
  "remotes"                     # installation of cwd from GitHub
)

new_pkgs <- use_pkgs[!(use_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs, repos = "https://cloud.r-project.org")

# cwd R package for snow, PET and PCWD (Stocker, 2026)
if (!requireNamespace("cwd", quietly = TRUE)) remotes::install_github("geco-bern/cwd")
```

## License

This is published under a [CC BY-SA license](https://creativecommons.org/licenses/by-sa/4.0/).

## References

De Cáceres, M., Martin-StPaul, N., Turco, M., Cabon, A., and Granda, V.: Estimating daily meteorological data and downscaling climate models over landscapes, Environmental Modelling & Software, 108, 186–196, <https://doi.org/10.1016/j.envsoft.2018.08.003>, 2018.

MeteoSwiss: Automatic weather stations (SwissMetNet): daily measurement values, MeteoSwiss Open Data, last access: 10 October 2026, n.d.

MeteoSwiss and ETH Zurich: Climate CH2025 – Daily Datasets, Federal Office of Meteorology and Climatology MeteoSwiss, Zurich [data set], <https://doi.org/10.18751/climate/scenarios/ch2025/data/1.0>, 2025.

Priestley, C. H. B. and Taylor, R. J.: On the assessment of surface heat flux and evaporation using large-scale parameters, Monthly Weather Review, 100, 81–92, <https://doi.org/10.1175/1520-0493(1972)100<0081:OTAOSH>2.3.CO;2>, 1972.

Stocker, B.: cwd v3.0.2: R package for cumulative water deficit calculation, Zenodo, <https://doi.org/10.5281/zenodo.21679200>, 2026.

swisstopo: DHM25, <https://www.swisstopo.admin.ch/en/height-model-dhm25>, last access: 3 October 2026, n.d.
