# ============================================================
# CMIP6 Monsoon Precipitation: Spatial Scale and Observational 
#                      Product Dependence
# 02_observations.R
#
# Hannah Lacey
# Advisor: Dr. Ryan Sriver
# ATMS596
# University of Illinois Urbana-Champaign
# December 2026
#
# Climatology period: 1985-2014
# Monsoon season: May-October
#
# Domains:
#   1. Ayutthaya
#   2. Chao Phraya Basin
#   3. Thailand
#   4. Mainland Southeast Asia
#
# All domains are land-masked before spatial averaging. ERA5 is read from
# a broad source grid, then cropped and land-masked in R for each domain.
#
# GPCP was initially evaluated as a third observational product but was
# excluded from the final analysis because it agreed with ERA5
# over the larger land-masked domains where its 2.5-degree resolution
# was appropriate:
#   - Thailand: ERA5-GPCP bias = -1.48%, RMSE = 60.9 mm, r = 0.814
#   - Mainland Southeast Asia: bias = +7.04%, RMSE = 121 mm, r = 0.798
# The final observational comparison therefore focuses on the larger
# differences between ERA5 and APHRODITE and their implications for model 
# evaluation.
# ============================================================

# ------------------------------------------------------------
# Load project setup
# ------------------------------------------------------------

source("C:/Users/hanna/Documents/CMIP6_Monsoon/scripts/01_setup.R")

# Land-masked rectangular domains for Ayutthaya, Chao Phraya Basin, and Thailand
# Mainland Southeast Asia is handled separately as a polygon
final_rectangular_domains <- domains[c("ayutthaya", "chao_phraya_basin", "thailand")]

stopifnot(
  length(final_rectangular_domains) == 3,
  !any(vapply(final_rectangular_domains, is.null, logical(1)))
)

final_domain_order <- c("ayutthaya", "chao_phraya_basin", "thailand", "land_msea")

# ------------------------------------------------------------
# ERA5 monthly rate -> May-October seasonal total
# ------------------------------------------------------------

make_era5_seasonal <- function(r, domain_name) {
  dates <- terra::time(r)

  stopifnot(length(dates) == terra::nlyr(r))

  # ERA5 precipitation from KNMI is monthly mean rate (mm/day)
  # Convert each monthly layer to a monthly total before spatial averaging
  r_monthly_mm <- r

  for (i in seq_len(terra::nlyr(r_monthly_mm))) {
    r_monthly_mm[[i]] <-
      r_monthly_mm[[i]] *
      lubridate::days_in_month(dates[i])
  }

  monthly_mean <- area_weighted_mean(r_monthly_mm)

  tibble(
    date = dates,
    year = lubridate::year(dates),
    month = lubridate::month(dates),
    precip_mm = monthly_mean
  ) %>%
    filter(month %in% monsoon_months) %>%
    group_by(year) %>%
    summarise(
      precip = sum(precip_mm, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      domain = domain_name,
      dataset = "ERA5"
    ) %>%
    select(year, domain, dataset, precip)
}

# ============================================================
# ERA5
# ============================================================

# ------------------------------------------------------------
# Load one broad ERA5 source grid
# ------------------------------------------------------------

# Use one broad 0.25-degree ERA5 field as the source for every domain
# All domain selection, land masking and spatial averaging are done in R
# so the ERA5 workflow is spatially consistent across the analysis
era5_source_file <- file.path(
  era5_dir,
  "era5_tp_90-143E_-13-29.5N_1985-2014.nc"
)

era5_source <- terra::rast(era5_source_file)

# ------------------------------------------------------------
# Assign ERA5 dates explicitly
# ------------------------------------------------------------

era5_dates <- seq(as.Date("1985-01-01"), as.Date("2014-12-01"), by = "month")
stopifnot(length(era5_dates) == terra::nlyr(era5_source))
terra::time(era5_source) <- era5_dates

# ------------------------------------------------------------
# Apply final land-masked domains
# ------------------------------------------------------------

era5_ayutthaya <- extract_land_masked_extent(era5_source, final_rectangular_domains$ayutthaya)
era5_basin <- extract_land_masked_extent(era5_source, final_rectangular_domains$chao_phraya_basin)
era5_thailand <- extract_land_masked_extent(era5_source, final_rectangular_domains$thailand)

# Mainland Southeast Asia is defined directly by the land-only polygon
era5_land_msea <- extract_land_domain(era5_source, land_msea)

# ------------------------------------------------------------
# Calculate ERA5 seasonal totals
# ------------------------------------------------------------

era5_ayutthaya_seasonal <- make_era5_seasonal(era5_ayutthaya, "ayutthaya")
era5_basin_seasonal <- make_era5_seasonal(era5_basin, "chao_phraya_basin")
era5_thailand_seasonal <- make_era5_seasonal(era5_thailand, "thailand")
era5_land_msea_seasonal <- make_era5_seasonal(era5_land_msea, "land_msea")

era5_seasonal <- bind_rows(
  era5_ayutthaya_seasonal,
  era5_basin_seasonal,
  era5_thailand_seasonal,
  era5_land_msea_seasonal
) %>%
  arrange(domain, year)

cat("\nERA5 seasonal totals by domain:\n")
print(era5_seasonal)

# ============================================================
# APHRODITE
# ============================================================

# ------------------------------------------------------------
# Find annual APHRODITE files
# ------------------------------------------------------------

aphro_v1101_dir <- file.path(raw_dir, "APHRODITE", "V1101")

aphro_exr1_dir <- file.path(raw_dir, "APHRODITE", "V1101EX_R1")

# V1101: 1985-2006
v1101_files <- list.files(aphro_v1101_dir, pattern = "\\.nc$", full.names = TRUE)

v1101_files <- v1101_files[
  grepl(
    paste0("\\.(", paste(1985:2006, collapse = "|"), ")\\.nc$"),
    v1101_files
  )
]

# EXR1: 2007-2014
exr1_files <- list.files(aphro_exr1_dir, pattern = "\\.nc$", full.names = TRUE)

exr1_files <- exr1_files[
  grepl(
    paste0("\\.(", paste(2007:2014, collapse = "|"), ")\\.nc$"),
    exr1_files
  )
]

aphro_files <- c(v1101_files, exr1_files)
stopifnot(length(aphro_files) == 30)

# ------------------------------------------------------------
# Process one APHRODITE year
# ------------------------------------------------------------

process_aphro_year <- function(file, rectangular_domains, land_msea) {
  year <- as.integer(
    stringr::str_extract(
      basename(file),
      "(?<!\\d)\\d{4}(?=\\.nc$)"
    )
  )

  message("Processing APHRODITE ", year)

  # Read precipitation only, not the RSTN station-count field.
  r <- terra::rast(file,subds = "precip")

  # Construct dates explicitly because V1101 and EXR1 encode time
  # differently in their NetCDF metadata.
  dates <- seq(as.Date(paste0(year, "-01-01")), as.Date(paste0(year, "-12-31")), by = "day")

  stopifnot(length(dates) == terra::nlyr(r))
  terra::time(r) <- dates

  monsoon_idx <- lubridate::month(dates) %in% monsoon_months

  # APHRODITE contains daily precipitation fields, so May-October
  # precipitation is the direct sum of the selected daily layers
  monsoon_total <- sum(r[[which(monsoon_idx)]], na.rm = TRUE)

  # Three rectangular domains, each with the common land mask applied
  rectangular_results <- lapply(
    names(rectangular_domains),
    function(domain_name) {
      r_domain <- extract_land_masked_extent(
        monsoon_total,
        rectangular_domains[[domain_name]]
      )

      tibble(
        year = year,
        domain = domain_name,
        dataset = "APHRODITE",
        precip = area_weighted_mean(r_domain)
      )
    }
  ) %>%
    bind_rows()

  # Regional land-only polygon
  r_land_msea <- extract_land_domain(monsoon_total, land_msea)

  land_msea_result <- tibble(
    year = year,
    domain = "land_msea",
    dataset = "APHRODITE",
    precip = area_weighted_mean(r_land_msea)
  )

  bind_rows(rectangular_results, land_msea_result)
}

# ------------------------------------------------------------
# Process all APHRODITE years
# ------------------------------------------------------------

aphro_seasonal <- purrr::map_dfr(
  aphro_files,
  process_aphro_year,
  rectangular_domains = final_rectangular_domains,
  land_msea = land_msea
) %>%
  select(year, domain, dataset, precip) %>%
  arrange(domain, year)

cat("\nAPHRODITE seasonal totals by domain:\n")
print(aphro_seasonal)

# ============================================================
# COMBINED OBSERVATIONAL DATASET
# ============================================================

# ------------------------------------------------------------
# Combine ERA5 and APHRODITE
# ------------------------------------------------------------

observations_seasonal <- bind_rows(
  era5_seasonal,
  aphro_seasonal
) %>%
  mutate(
    domain = factor(
      domain,
      levels = final_domain_order
    )
  ) %>%
  arrange(domain, dataset, year)

# Each of 4 domains x 2 datasets should contain 30 years.
observational_counts <- observations_seasonal %>%
  count(domain, dataset, name = "n_years")

print(observational_counts)

stopifnot(
  nrow(observations_seasonal) == 4 * 2 * 30,
  all(observational_counts$n_years == 30),
  range(observations_seasonal$year) == c(1985, 2014)
)

# Summary statistics
observational_summary <- observations_seasonal %>%
  group_by(domain, dataset) %>%
  summarise(
    mean_mm = mean(precip, na.rm = TRUE),
    sd_mm = sd(precip, na.rm = TRUE),
    min_mm = min(precip, na.rm = TRUE),
    max_mm = max(precip, na.rm = TRUE),
    .groups = "drop"
  )

print(observational_summary)

# Quick 2011 check (motivating Ayutthaya flood year)
cat("\n2011 observational seasonal totals:\n")
print(
  observations_seasonal %>%
    filter(year == 2011)
)

# ============================================================
# ERA5 vs APHRODITE COMPARISON
# ============================================================

# ------------------------------------------------------------
# Pairwise comparison statistics
# ------------------------------------------------------------

pairwise_stats <- function(df, dataset_1, dataset_2) {
  x <- df %>%
    filter(dataset == dataset_1) %>%
    select(year, precip_1 = precip)

  y <- df %>%
    filter(dataset == dataset_2) %>%
    select(year, precip_2 = precip)

  paired <- inner_join(x, y, by = "year")

  tibble(
    dataset_1 = dataset_1,
    dataset_2 = dataset_2,
    n_years = nrow(paired),
    mean_1_mm = mean(paired$precip_1, na.rm = TRUE),
    mean_2_mm = mean(paired$precip_2, na.rm = TRUE),

    # Positive = dataset 1 is wetter than dataset 2.
    bias_mm = mean(
      paired$precip_1 - paired$precip_2,
      na.rm = TRUE
    ),

    bias_percent = 100 *
      mean(paired$precip_1 - paired$precip_2, na.rm = TRUE) /
      mean(paired$precip_2, na.rm = TRUE),

    rmse_mm = sqrt(
      mean(
        (paired$precip_1 - paired$precip_2)^2,
        na.rm = TRUE
      )
    ),

    correlation = cor(paired$precip_1, paired$precip_2, use = "complete.obs")
  )
}

observational_comparison_stats <- purrr::map_dfr(
  final_domain_order,
  function(domain_name) {
    pairwise_stats(
      observations_seasonal %>%
        filter(domain == domain_name),
      "ERA5",
      "APHRODITE"
    ) %>%
      mutate(domain = domain_name, .before = 1)
  }
)

print(
  observational_comparison_stats %>%
    select(
      domain,
      bias_percent,
      rmse_mm,
      correlation
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# Figure: Seasonal time series for each final domain
# ------------------------------------------------------------

domain_plot_titles <- c(
  ayutthaya = "May-October Precipitation over Ayutthaya",
  chao_phraya_basin = "May-October Precipitation over the Chao Phraya Basin",
  thailand = "May-October Precipitation over Thailand",
  land_msea = "May-October Precipitation over Mainland Southeast Asia"
)

figure_filenames <- c(
  ayutthaya = "era5_aphrodite_ayutthaya_may_oct_1985_2014.png",
  chao_phraya_basin = "era5_aphrodite_chao_phraya_basin_may_oct_1985_2014.png",
  thailand = "era5_aphrodite_thailand_may_oct_1985_2014.png",
  land_msea = "era5_aphrodite_mainland_sea_may_oct_1985_2014.png"
)

seasonal_plots <- list()

for (domain_name in final_domain_order) {
  plot_data <- observations_seasonal %>%
    filter(domain == domain_name)

  p <- ggplot(
    plot_data,
    aes(
      x = year,
      y = precip,
      colour = dataset
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.3) +
    labs(
      title = domain_plot_titles[[domain_name]],
      subtitle = "ERA5 and APHRODITE, 1985-2014",
      x = NULL,
      y = "May-October precipitation (mm)",
      colour = NULL
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom"
    )

  seasonal_plots[[domain_name]] <- p
  print(p)

  ggsave(
    file.path(
      figures_dir,
      figure_filenames[[domain_name]]
    ),
    p,
    width = 8,
    height = 5,
    dpi = 300
  )
}

# ============================================================
# Figure: ERA5 and APHRODITE seasonal precipitation
# across all four domains
# ============================================================

observational_timeseries_plot_data <- bind_rows(
  land_msea_seasonal_comparison %>%
    filter(dataset %in% c("ERA5", "APHRODITE")) %>%
    mutate(domain = "Mainland Southeast Asia"),
  
  thailand_seasonal_comparison %>%
    filter(dataset %in% c("ERA5", "APHRODITE")) %>%
    mutate(domain = "Thailand"),
  
  basin_seasonal_comparison %>%
    filter(dataset %in% c("ERA5", "APHRODITE")) %>%
    mutate(domain = "Chao Phraya River Basin"),
  
  ayutthaya_seasonal_comparison %>%
    filter(dataset %in% c("ERA5", "APHRODITE")) %>%
    mutate(domain = "City of Ayutthaya")
) %>%
  mutate(
    domain = factor(
      domain,
      levels = c(
        "Mainland Southeast Asia",
        "Thailand",
        "Chao Phraya River Basin",
        "City of Ayutthaya"
      )
    ),
    dataset = factor(
      dataset,
      levels = c("ERA5", "APHRODITE")
    )
  )


observational_timeseries_plot <- ggplot(
  observational_timeseries_plot_data,
  aes(
    x = year,
    y = precip,
    colour = dataset
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_point(
    size = 1.2
  ) +
  facet_wrap(
    ~ domain,
    ncol = 2
  ) +
  scale_colour_manual(
    values = c(
      "ERA5" = "blue3",
      "APHRODITE" = "red3"
    )
  ) +
  scale_x_continuous(
    breaks = seq(1985, 2015, 5)
  ) +
  labs(
    title = "Historical May–October precipitation in ERA5 and APHRODITE",
    subtitle = "1985–2014 seasonal totals across four spatial scales",
    x = "Year",
    y = "May–October precipitation (mm)",
    colour = NULL
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    plot.title = element_text(
      face = "bold"
    )
  )

print(observational_timeseries_plot)


ggsave(
  file.path(
    figures_dir,
    "era5_aphrodite_timeseries_all_domains.png"
  ),
  observational_timeseries_plot,
  width = 10,
  height = 7,
  dpi = 300
)

# ============================================================
# OUTPUTS FOR NEXT ANALYSIS STEP
# ============================================================

# ------------------------------------------------------------
# Save finalized observational products
# ------------------------------------------------------------

outputs_dir <- file.path(
  "C:/Users/hanna/Documents/CMIP6_Monsoon",
  "outputs"
)

dir.create(
  outputs_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

readr::write_csv(
  observations_seasonal %>%
    mutate(domain = as.character(domain)),
  file.path(
    outputs_dir,
    "observations_seasonal_1985_2014.csv"
  )
)

readr::write_csv(
  observational_summary %>%
    mutate(domain = as.character(domain)),
  file.path(
    outputs_dir,
    "observational_summary_1985_2014.csv"
  )
)

readr::write_csv(
  observational_comparison_stats,
  file.path(
    outputs_dir,
    "era5_aphrodite_comparison_stats.csv"
  )
)

cat("\n02_observations.R complete.\n")
cat("Saved seasonal observational data and comparison statistics to outputs/.\n")
