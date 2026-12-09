# ============================================================
# CMIP6 Monsoon Precipitation: Spatial Scale and Observational 
#                      Product Dependence
# 02b_observation_qc.R

# Hannah Lacey
# Advisor: Dr. Ryan Sriver
# ATMS596
# University of Illinois Urbana-Champaign
# December 2026
#
# Purpose:
#   Check whether the ERA5-APHRODITE precipitation offset is
#   likely to be a real product difference rather than the result of a
#   processing issue.
#
# Main checks:
#   1. APHRODITE valid-day coverage by year over land MSEA
#   2. ERA5 vs APHRODITE land footprint / valid-area check
#   3. Spatial comparison for a selected year (i.e., 2011)
#   4. 2005-2008 transition check around V1101 -> EXR1 switch
# ============================================================

source("C:/Users/hanna/Documents/CMIP6_Monsoon/scripts/01_setup.R")

library(terra)
library(tidyverse)
library(lubridate)

# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

qc_year <- 2011
monsoon_months <- 5:10

qc_output_dir <- file.path(outputs_dir, "observation_qc")
qc_figure_dir <- file.path(figures_dir, "observation_qc")

dir.create(qc_output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_figure_dir, recursive = TRUE, showWarnings = FALSE)

# Broad ERA5 source file used in 02_observations.R
era5_file <- file.path(
  era5_dir,
  "era5_tp_90-143E_-13-29.5N_1985-2014.nc"
)

# APHRODITE directories
aphro_v1101_dir <- file.path(raw_dir, "APHRODITE", "V1101")
aphro_exr1_dir  <- file.path(raw_dir, "APHRODITE", "V1101EX_R1")

v1101_files <- list.files(
  aphro_v1101_dir,
  pattern = "\\.nc$",
  full.names = TRUE
)

v1101_files <- v1101_files[
  grepl(
    paste0("\\.(", paste(1985:2006, collapse = "|"), ")\\.nc$"),
    v1101_files
  )
]

exr1_files <- list.files(
  aphro_exr1_dir,
  pattern = "\\.nc$",
  full.names = TRUE
)

exr1_files <- exr1_files[
  grepl(
    paste0("\\.(", paste(2007:2014, collapse = "|"), ")\\.nc$"),
    exr1_files
  )
]

aphro_files <- sort(c(v1101_files, exr1_files))

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

extract_year_from_filename <- function(file) {
  as.integer(
    stringr::str_extract(
      basename(file),
      "(?<!\\d)\\d{4}(?=\\.nc$)"
    )
  )
}

read_aphro_year <- function(file) {

  year <- extract_year_from_filename(file)

  r <- terra::rast(
    file,
    subds = "precip"
  )

  dates <- seq(
    as.Date(paste0(year, "-01-01")),
    as.Date(paste0(year, "-12-31")),
    by = "day"
  )

  stopifnot(length(dates) == nlyr(r))
  terra::time(r) <- dates

  list(
    year = year,
    raster = r,
    dates = dates
  )
}

# ------------------------------------------------------------
# APHRODITE missing-data / valid-day check
# ------------------------------------------------------------

check_aphro_valid_days <- function(file) {

  x <- read_aphro_year(file)

  year <- x$year
  r <- x$raster
  dates <- x$dates

  monsoon_idx <- month(dates) %in% monsoon_months
  r_monsoon <- r[[which(monsoon_idx)]]

  # Restrict to the same land-MSEA polygon used in the analysis
  r_msea <- extract_land_domain(
    r_monsoon,
    land_msea
  )

  expected_days <- sum(monsoon_idx)

  # Number of non-missing daily values at every grid cell
  valid_day_count <- app(
    !is.na(r_msea),
    sum,
    na.rm = TRUE
  )
  
  # Reapply the land mask so cells outside MSEA remain NA
  valid_day_count <- mask(
    valid_day_count,
    land_msea,
    touches = FALSE
  )

  vals <- values(valid_day_count, na.rm = TRUE)

  tibble(
    year = year,
    expected_days = expected_days,
    min_valid_days = min(vals),
    median_valid_days = median(vals),
    mean_valid_days = mean(vals),
    max_valid_days = max(vals),
    pct_cells_complete = 100 * mean(vals == expected_days),
    pct_cells_missing_any = 100 * mean(vals < expected_days)
  )
}

cat("\nChecking APHRODITE valid-day coverage...\n")

aphro_valid_day_summary <- purrr::map_dfr(
  aphro_files,
  check_aphro_valid_days
)

print(aphro_valid_day_summary, n = Inf)

write_csv(
  aphro_valid_day_summary,
  file.path(qc_output_dir, "aphrodite_valid_day_summary.csv")
)

# Flag anything suspicious
aphro_valid_day_summary %>%
  filter(pct_cells_complete < 99.9 | min_valid_days < expected_days) %>%
  print(n = Inf)

# ------------------------------------------------------------
# Build 2011 May-Oct total maps
# ------------------------------------------------------------

cat("\nBuilding spatial comparison for ", qc_year, "...\n", sep = "")

# ERA5

era5 <- rast(era5_file)

era5_dates <- seq(as.Date("1985-01-01"), as.Date("2014-12-01"), by = "month")

stopifnot(length(era5_dates) == nlyr(era5))
time(era5) <- era5_dates

era5_idx <- year(era5_dates) == qc_year &
  month(era5_dates) %in% monsoon_months

era5_qc <- era5[[which(era5_idx)]]

# Convert monthly mean rate (mm/day) to monthly total
for (i in seq_len(nlyr(era5_qc))) {
  d <- time(era5_qc)[i]
  era5_qc[[i]] <- era5_qc[[i]] * days_in_month(d)
}

era5_total <- sum(era5_qc, na.rm = TRUE)

era5_msea <- extract_land_domain(era5_total, land_msea)

# APHRODITE

aphro_qc_file <- aphro_files[
  vapply(aphro_files, extract_year_from_filename, integer(1)) == qc_year
]

stopifnot(length(aphro_qc_file) == 1)

aphro_qc <- read_aphro_year(aphro_qc_file)

aphro_idx <- month(aphro_qc$dates) %in% monsoon_months

aphro_total <- sum(
  aphro_qc$raster[[which(aphro_idx)]],
  na.rm = TRUE
)

aphro_msea <- extract_land_domain(
  aphro_total,
  land_msea
)

# ------------------------------------------------------------
# Compare valid land footprint / area
# ------------------------------------------------------------

era5_area <- cellSize(era5_msea, unit = "km")
aphro_area <- cellSize(aphro_msea, unit = "km")

era5_valid_area_km2 <- global(
  (!is.na(era5_msea)) * era5_area,
  "sum",
  na.rm = TRUE
)[1, 1]

aphro_valid_area_km2 <- global(
  (!is.na(aphro_msea)) * aphro_area,
  "sum",
  na.rm = TRUE
)[1, 1]

footprint_summary <- tibble(
  dataset = c("ERA5", "APHRODITE"),
  valid_cells = c(
    global(!is.na(era5_msea), "sum", na.rm = TRUE)[1, 1],
    global(!is.na(aphro_msea), "sum", na.rm = TRUE)[1, 1]
  ),
  valid_area_km2 = c(
    era5_valid_area_km2,
    aphro_valid_area_km2
  )
)

cat("\nValid land footprint comparison:\n")
print(footprint_summary)

write_csv(
  footprint_summary,
  file.path(
    qc_output_dir,
    paste0("land_footprint_", qc_year, ".csv")
  )
)

# ------------------------------------------------------------
# Compare spatial precipitation patterns
# ------------------------------------------------------------

# Put APHRODITE onto ERA5 grid ONLY for cell-by-cell diagnostic comparison
# NOT used for the main precipitation analysis
aphro_on_era5 <- resample(
  aphro_msea,
  era5_msea,
  method = "bilinear"
)

difference_map <- era5_msea - aphro_on_era5

# Summary of the spatial difference
difference_values <- values(difference_map, na.rm = TRUE)

difference_summary <- tibble(
  year = qc_year,
  mean_difference_mm = mean(difference_values),
  median_difference_mm = median(difference_values),
  pct_land_cells_era5_wetter = 100 * mean(difference_values > 0),
  pct_land_cells_aphro_wetter = 100 * mean(difference_values < 0)
)

cat("\nSpatial ERA5 - APHRODITE difference summary:\n")
print(difference_summary)

write_csv(
  difference_summary,
  file.path(
    qc_output_dir,
    paste0("spatial_difference_summary_", qc_year, ".csv")
  )
)

# Save spatial maps
png(
  file.path(
    qc_figure_dir,
    paste0("era5_may_oct_total_", qc_year, ".png")
  ),
  width = 1000,
  height = 750
)

plot(
  era5_msea,
  main = paste0(
    "ERA5 May-October precipitation, ",
    qc_year,
    "\nMainland Southeast Asia"
  )
)

dev.off()

png(
  file.path(
    qc_figure_dir,
    paste0("aphrodite_may_oct_total_", qc_year, ".png")
  ),
  width = 1000,
  height = 750
)

plot(
  aphro_msea,
  main = paste0(
    "APHRODITE May-October precipitation, ",
    qc_year,
    "\nMainland Southeast Asia"
  )
)

dev.off()

png(
  file.path(
    qc_figure_dir,
    paste0("era5_minus_aphrodite_", qc_year, ".png")
  ),
  width = 1000,
  height = 750
)

plot(
  difference_map,
  main = paste0(
    "ERA5 minus APHRODITE May-October precipitation, ",
    qc_year,
    "\nPositive values = ERA5 wetter"
  )
)

dev.off()

# ------------------------------------------------------------
# Check V1101 -> EXR1 transition
# ------------------------------------------------------------

cat("\nChecking 2005-2008 APHRODITE transition...\n")

transition_years <- 2005:2008

transition_summary <- purrr::map_dfr(
  transition_years,
  function(y) {

    file_y <- aphro_files[
      vapply(aphro_files, extract_year_from_filename, integer(1)) == y
    ]

    stopifnot(length(file_y) == 1)

    x <- read_aphro_year(file_y)

    idx <- month(x$dates) %in% monsoon_months

    seasonal_total <- sum(
      x$raster[[which(idx)]],
      na.rm = TRUE
    )

    seasonal_msea <- extract_land_domain(
      seasonal_total,
      land_msea
    )

    tibble(
      year = y,
      product = if_else(y <= 2006, "V1101", "EXR1"),
      msea_mean_mm = area_weighted_mean(seasonal_msea)
    )
  }
)

print(transition_summary)

write_csv(
  transition_summary,
  file.path(qc_output_dir, "aphrodite_2005_2008_transition.csv")
)

p_transition <- ggplot(
  transition_summary,
  aes(
    x = year,
    y = msea_mean_mm,
    group = 1
  )
) +
  geom_line() +
  geom_point(size = 2.5) +
  geom_vline(
    xintercept = 2006.5,
    linetype = "dashed"
  ) +
  labs(
    title = "APHRODITE May-October precipitation around V1101-EXR1 transition",
    subtitle = "Dashed line marks transition between 2006 and 2007",
    x = NULL,
    y = "Mainland Southeast Asia precipitation (mm)"
  ) +
  theme_bw()

ggsave(
  file.path(
    qc_figure_dir,
    "aphrodite_2005_2008_transition.png"
  ),
  p_transition,
  width = 8,
  height = 5,
  dpi = 300
)
