# ============================================================
# CMIP6 Monsoon Precipitation: Spatial Scale and Observational 
#                      Product Dependence
# 03_cmip6.R
#
# Hannah Lacey
# Advisor: Dr. Ryan Sriver
# ATMS596
# University of Illinois Urbana-Champaign
# December 2026
#
# Evaluation period: 1985-2014
# Monsoon season: May-October
# Scenario: SSP2-4.5
#
# This script reuses the CMIP6 NetCDF-reading, time-decoding,
# precipitation-unit conversion, and seasonal-total methods from the
# Spring 2026 analysis, adapted to the finalized observational workflow
#
# Observational references:
#   1. ERA5
#   2. APHRODITE
#
# Domains:
#   1. Ayutthaya
#   2. Chao Phraya Basin
#   3. Thailand
#   4. Mainland Southeast Asia
#
# All CMIP6 domains are land-masked before spatial averaging so the
# model and observational calculations use the same spatial footprints.
#
# INPUT FILES:
# KNMI gridded SSP245 files matching the three-digit suffix pattern used for 
# the 000-032 downloads over 90-143E, 13S-29.5N for 1951-2100. Every matching 
# file is attempted. Files that cannot be opened or processed are recorded and 
# skipped. source_id and variant_label are read from NetCDF metadata rather than
# using the KNMI numeric suffix as the CMIP6 model name.
#
# Note: Previously spatially averaged files cannot be land-masked 
# after the fact.
# ============================================================

# ------------------------------------------------------------
# Load project setup
# ------------------------------------------------------------

source("C:/Users/hanna/Documents/CMIP6_Monsoon/scripts/01_setup.R")

project_dir <- "C:/Users/hanna/Documents/CMIP6_Monsoon"
outputs_dir <- file.path(project_dir, "outputs")
cmip6_output_dir <- file.path(outputs_dir, "cmip6_historical")
dir.create(cmip6_output_dir, showWarnings = FALSE, recursive = TRUE)

# Final analysis domains. Ayutthaya and the Chao Phraya Basin are
# rectangular extents; Thailand is the Thailand land polygon from 01_setup.R.
# Mainland Southeast Asia is handled separately as land_msea.
final_analysis_domains <- domains[c("ayutthaya", "chao_phraya_basin", "thailand")]

final_domain_order <- c("ayutthaya", "chao_phraya_basin", "thailand", "land_msea")

domain_labels <- c(
  "ayutthaya" = "City of Ayutthaya",
  "chao_phraya_basin" = "Chao Phraya River Basin",
  "thailand" = "Thailand",
  "land_msea" = "Mainland Southeast Asia"
)
historical_start <- 1985
historical_end <- 2014
season_months <- 5:10
expected_season_months <- length(season_months)

# ------------------------------------------------------------
# Load finalized observational seasonal totals
# ------------------------------------------------------------

observations_file <- file.path(
  outputs_dir,
  "observations_seasonal_1985_2014.csv"
)

if (!file.exists(observations_file)) {
  stop(
    "Finalized observational file not found: ", observations_file,
    "\nRun 02_observations.R first."
  )
}

observations_seasonal <- readr::read_csv(
  observations_file,
  show_col_types = FALSE
) %>%
  mutate(
    domain = as.character(domain),
    dataset = as.character(dataset)
  )

stopifnot(
  setequal(unique(observations_seasonal$dataset), c("ERA5", "APHRODITE")),
  setequal(unique(observations_seasonal$domain), final_domain_order),
  range(observations_seasonal$year) == c(historical_start, historical_end)
)

cat("\nLoaded finalized observational seasonal totals:\n")
print(
  observations_seasonal %>%
    count(domain, dataset, name = "n_years")
)

# ============================================================
# CMIP6 INPUT FILES
# ============================================================

# ------------------------------------------------------------
# Locate individual-model CMIP6 files
# ------------------------------------------------------------

# Kept the same individual-model workflow used last semester.
# The files may include SSP245 after 2014, but this script uses ONLY
# 1985-2014, i.e. the historical portion of the record.
#
# Place one gridded NetCDF file per model in this folder. Each file
# should cover all four final domains so the same source field can be
# cropped and land-masked consistently for every domain.
cmip6_indiv_dir <- file.path(
  raw_dir,
  "CMIP6",
  "cmip6_individual_ssp245"
)

# KNMI files are numbered 000 through 032. The number is only a KNMI
# file/model index; the actual CMIP6 source_id and variant_label are read
# from the NetCDF metadata below
cmip6_files <- list.files(
  cmip6_indiv_dir,
  pattern = paste0(
    "^pr_mon_mod_ssp245_192_[0-9]{3}_",
    "90-143E_-13-29\\.5N_1951-2100_su\\.nc$"
  ),
  full.names = TRUE
) %>%
  sort()

cat("\nNumber of CMIP6 individual-model files found:",
    length(cmip6_files), "\n")

if (length(cmip6_files) == 0) {
  stop(
    "No KNMI CMIP6 NetCDF files found in: ", cmip6_indiv_dir,
    "\nExpected filenames like: ",
    "pr_mon_mod_ssp245_192_000_90-143E_-13-29.5N_1951-2100_su.nc"
  )
}

# Files that fail to load or process are recorded in cmip6_failed_files.csv 
# and skipped automatically.
knmi_indices <- stringr::str_match(
  basename(cmip6_files),
  "_([0-9]{3})_90-143E_"
)[, 2]

if (anyDuplicated(knmi_indices) > 0) {
  warning(
    "Duplicate KNMI file indices were found: ",
    paste(
      unique(knmi_indices[duplicated(knmi_indices)]),
      collapse = ", "
    ),
    ". All matching files will still be attempted."
  )
}

cat(
  "All matching CMIP6 files will be attempted; unreadable files will be skipped automatically.\n"
)

# ============================================================
# REUSED CMIP6 HELPER METHODS FROM SPRING 2026
# ============================================================

# ------------------------------------------------------------
# Read NetCDF time
# ------------------------------------------------------------

read_nc_time <- function(nc) {
  time_vals <- ncdf4::ncvar_get(nc, "time")
  time_units <- ncdf4::ncatt_get(nc, "time", "units")$value

  if (grepl("days since", time_units)) {
    origin <- sub("days since ", "", time_units)
    origin <- sub(" .*", "", origin)
    dates <- as.Date(time_vals, origin = origin)

  } else if (grepl("months since", time_units)) {
    origin <- sub("months since ", "", time_units)
    origin <- sub(" .*", "", origin)
    origin_date <- as.Date(origin)
    
    month_offsets <- round(time_vals)
    
    month_sequence <- seq.Date(
      from = origin_date,
      by = "month",
      length.out = max(month_offsets) + 1
    )
    
    dates <- month_sequence[month_offsets + 1]

  } else {
    stop("Unsupported time units: ", time_units)
  }

  dates
}

# ------------------------------------------------------------
# Identify precipitation variable
# ------------------------------------------------------------

find_pr_var <- function(nc) {
  var_names <- names(nc$var)

  possible <- c("pr", "precip", "precipitation", "tp")
  matched <- possible[possible %in% var_names]

  if (length(matched) > 0) {
    return(matched[1])
  }

  non_coord <- setdiff(
    var_names,
    c(
      "lon", "longitude", "lat", "latitude", "time",
      "model", "member", "height", "bnds", "time_bnds"
    )
  )

  if (length(non_coord) == 0) {
    stop("Could not identify precipitation variable.")
  }

  non_coord[1]
}

# ------------------------------------------------------------
# Convert monthly precipitation to mm/month
# ------------------------------------------------------------

# Same unit-conversion logic as last semester, but applies it layer-by-layer to 
# a SpatRaster so land masking can occur before the spatial average is calculated
convert_pr_raster_to_mm_month <- function(r, units, dates) {
  if (terra::nlyr(r) != length(dates)) {
    stop("Raster layer count does not match decoded NetCDF dates.")
  }

  units_lower <- tolower(units)

  if (
    grepl("kg", units_lower) &&
    grepl("s-1|s\\^-1|/s", units_lower)
  ) {
    # kg m-2 s-1 is equivalent to mm/s for liquid precipitation.
    time_factor <- lubridate::days_in_month(dates) * 24 * 60 * 60

  } else if (
    grepl("mm", units_lower) &&
    grepl("day|d-1|d\\^-1|/day|/d", units_lower)
  ) {
    # mm/day -> mm/month
    time_factor <- lubridate::days_in_month(dates)

  } else if (grepl("mm", units_lower)) {
    # Already a monthly precipitation total
    time_factor <- rep(1, length(dates))

  } else {
    stop(
      "Unsupported precipitation units: ", units,
      "\nCheck the NetCDF metadata before proceeding."
    )
  }

  r_mm_month <- r

  for (i in seq_len(terra::nlyr(r_mm_month))) {
    r_mm_month[[i]] <- r_mm_month[[i]] * time_factor[i]
  }

  r_mm_month
}

# ------------------------------------------------------------
# Read CMIP6 model/member metadata
# ------------------------------------------------------------

# KNMI's _000, _001, ... suffix is not the CMIP6 model name - read the
# actual source_id and variant_label from the NetCDF global attributes
get_cmip6_metadata <- function(nc, file) {

  source_att <- ncdf4::ncatt_get(nc, 0, "source_id")
  variant_att <- ncdf4::ncatt_get(nc, 0, "variant_label")

  source_id <- if (isTRUE(source_att$hasatt)) source_att$value else NA_character_
  variant_label <- if (isTRUE(variant_att$hasatt)) variant_att$value else NA_character_

  knmi_index <- stringr::str_match(
    basename(file),
    "_([0-9]{3})_90-143E_"
  )[, 2]

  if (is.null(source_id) || length(source_id) == 0 ||
      is.na(source_id) || source_id == "") {
    source_id <- paste0("KNMI_model_", knmi_index)
    warning(
      "source_id missing in ", basename(file),
      "; using ", source_id
    )
  }

  if (is.null(variant_label) || length(variant_label) == 0 ||
      is.na(variant_label) || variant_label == "") {
    variant_label <- NA_character_
  }

  list(
    model = as.character(source_id),
    member = as.character(variant_label),
    knmi_index = as.character(knmi_index)
  )
}

# ============================================================
# PROCESS ONE CMIP6 MODEL
# ============================================================

# ------------------------------------------------------------
# Read, land-mask, and spatially average one model
# ------------------------------------------------------------

read_cmip6_model_file <- function(file) {

  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  metadata <- get_cmip6_metadata(nc, file)
  model_name <- metadata$model
  member_name <- metadata$member
  knmi_index <- metadata$knmi_index

  cat(
    "Reading:", basename(file),
    "->", model_name,
    ifelse(is.na(member_name), "", paste0(" [", member_name, "]")),
    "\n"
  )

  pr_var <- find_pr_var(nc)
  dates <- read_nc_time(nc)
  pr_units <- ncdf4::ncatt_get(nc, pr_var, "units")$value

  cat("  precipitation variable:", pr_var, "\n")
  cat("  precipitation units:", pr_units, "\n")

  # Read the precipitation variable as a georeferenced raster
  # Change from Spring 2026: instead of averaging all
  # cells immediately, the final land masks are applied first.
  r <- terra::rast(file, subds = pr_var)

  if (terra::nlyr(r) != length(dates)) {
    stop(
      "Time mismatch in ", basename(file),
      ": ", terra::nlyr(r), " raster layers but ",
      length(dates), " decoded dates."
    )
  }

  terra::time(r) <- dates

  # Keep only the historical comparison period before doing the spatial
  # processing - substantially reduces the amount of raster work
  historical_idx <- which(
    lubridate::year(dates) >= historical_start &
      lubridate::year(dates) <= historical_end
  )

  if (length(historical_idx) != 30 * 12) {
    warning(
      basename(file), " contains ", length(historical_idx),
      " monthly layers in 1985-2014; expected 360."
    )
  }

  r <- r[[historical_idx]]
  dates <- dates[historical_idx]
  terra::time(r) <- dates

  r_mm_month <- convert_pr_raster_to_mm_month(
    r,
    units = pr_units,
    dates = dates
  )

  # The input must still be a spatially gridded field at this point
  if (terra::ncell(r_mm_month) <= 1) {
    stop(
      "CMIP6 file is not spatially gridded: ", basename(file),
      "\nA pre-averaged regional time series cannot be land-masked."
    )
  }

  # Record how many valid model grid cells represent each domain (important for 
  # small domains like Ayutthaya because native CMIP6 grids can be much 
  # coarser than ERA5/APHRODITE)
  domain_cell_counts <- purrr::map_dfr(
    names(final_analysis_domains),
    function(domain_name) {
      r_domain_check <- extract_land_masked_extent(
        r_mm_month[[1]],
        final_analysis_domains[[domain_name]]
      )

      tibble(
        model = model_name,
        member = member_name,
        knmi_index = knmi_index,
        domain = domain_name,
        valid_grid_cells = terra::global(
          !is.na(r_domain_check),
          "sum",
          na.rm = TRUE
        )[1, 1]
      )
    }
  )

  r_land_msea_check <- extract_land_domain(
    r_mm_month[[1]],
    land_msea
  )

  domain_cell_counts <- bind_rows(
    domain_cell_counts,
    tibble(
      model = model_name,
      member = member_name,
      knmi_index = knmi_index,
      domain = "land_msea",
      valid_grid_cells = terra::global(
        !is.na(r_land_msea_check),
        "sum",
        na.rm = TRUE
      )[1, 1]
    )
  )

  # ----------------------------------------------------------
  # Ayutthaya, Chao Phraya Basin, and Thailand Domains
  # ----------------------------------------------------------

  analysis_domain_monthly <- purrr::map_dfr(
    names(final_analysis_domains),
    function(domain_name) {
      r_domain <- extract_land_masked_extent(
        r_mm_month,
        final_analysis_domains[[domain_name]]
      )

      monthly_mean <- area_weighted_mean(r_domain)

      tibble(
        model = model_name,
        member = member_name,
        knmi_index = knmi_index,
        file = basename(file),
        date = dates,
        year = lubridate::year(dates),
        month = lubridate::month(dates),
        domain = domain_name,
        pr_mm_month = monthly_mean
      )
    }
  )

  # ----------------------------------------------------------
  # Mainland Southeast Asia Domain
  # ----------------------------------------------------------

  r_land_msea <- extract_land_domain(
    r_mm_month,
    land_msea
  )

  land_msea_monthly <- tibble(
    model = model_name,
    member = member_name,
    knmi_index = knmi_index,
    file = basename(file),
    date = dates,
    year = lubridate::year(dates),
    month = lubridate::month(dates),
    domain = "land_msea",
    pr_mm_month = area_weighted_mean(r_land_msea)
  )

  list(
    monthly = bind_rows(
      analysis_domain_monthly,
      land_msea_monthly
    ),
    cell_counts = domain_cell_counts
  )
}

# ============================================================
# READ ALL CMIP6 MODELS
# ============================================================

# ------------------------------------------------------------
# Build monthly model dataset
# ------------------------------------------------------------

# Read all CMIP6 files, but do not stop the entire analysis
# if an individual KNMI NetCDF cannot be opened
safe_read_cmip6_model_file <- purrr::safely(
  read_cmip6_model_file,
  otherwise = NULL,
  quiet = TRUE
)

cmip6_attempts <- purrr::map(
  cmip6_files,
  safe_read_cmip6_model_file
)

# Record any files that failed
cmip6_failed_files <- tibble(
  file = cmip6_files,
  result = purrr::map(cmip6_attempts, "result"),
  error = purrr::map(cmip6_attempts, "error")
) %>%
  mutate(
    knmi_index = stringr::str_match(
      basename(file),
      "_([0-9]{3})_90-143E_"
    )[, 2],
    
    error_message = purrr::map_chr(
      error,
      ~ if (is.null(.x)) NA_character_ else conditionMessage(.x)
    )
  ) %>%
  filter(!is.na(error_message)) %>%
  select(
    knmi_index,
    file,
    error_message
  )

if (nrow(cmip6_failed_files) > 0) {
  
  cat("\nCMIP6 files skipped because they could not be read:\n")
  print(cmip6_failed_files, n = Inf)
  
  readr::write_csv(
    cmip6_failed_files,
    file.path(
      cmip6_output_dir,
      "cmip6_failed_files.csv"
    )
  )
}

# Keep only successfully read models
cmip6_results <- purrr::map(
  cmip6_attempts,
  "result"
) %>%
  purrr::compact()

cat(
  "\nSuccessfully processed",
  length(cmip6_results),
  "CMIP6 models.\n"
)

cmip6_historical_monthly <- purrr::map_dfr(
  cmip6_results,
  "monthly"
) %>%
  mutate(
    domain = factor(domain, levels = final_domain_order)
  ) %>%
  arrange(domain, model, member, date)

cmip6_domain_cell_counts <- purrr::map_dfr(
  cmip6_results,
  "cell_counts"
) %>%
  arrange(domain, model, member)

cat("\nNumber of native CMIP6 grid cells used in each domain:\n")
print(cmip6_domain_cell_counts, n = Inf)

# Issue warning a model or domain is represented by less than 2 grid cells
if (any(cmip6_domain_cell_counts$valid_grid_cells < 2)) {
  warning(
    "At least one model/domain is represented by fewer than two valid native ",
    "grid cells. Inspect cmip6_domain_cell_counts.csv before interpreting ",
    "small-domain results."
  )
}

cat("\nCMIP6 models read:\n")
print(
  cmip6_historical_monthly %>%
    distinct(model, member, knmi_index, file) %>%
    arrange(knmi_index),
  n = Inf
)

# ------------------------------------------------------------
# Calculate May-October seasonal totals
# ------------------------------------------------------------

# Same seasonal-total method as last semester, updated from Jul-Sep to
# the finalized May-Oct monsoon season
cmip6_historical_seasonal <- cmip6_historical_monthly %>%
  filter(month %in% season_months) %>%
  group_by(model, member, knmi_index, file, domain, year) %>%
  summarise(
    season_total_mm = sum(pr_mm_month, na.rm = TRUE),
    n_months = n(),
    .groups = "drop"
  ) %>%
  filter(n_months == expected_season_months) %>%
  mutate(domain = as.character(domain)) %>%
  arrange(domain, model, year)

# Every model-domain combination should have 30 seasonal totals
cmip6_counts <- cmip6_historical_seasonal %>%
  count(model, member, domain, name = "n_years")

cat("\nCMIP6 seasonal counts:\n")
print(cmip6_counts, n = Inf)

if (any(cmip6_counts$n_years != 30)) {
  warning("At least one model-domain combination does not contain 30 complete years.")
}

# ============================================================
# HISTORICAL MODEL STATISTICS
# ============================================================

# ------------------------------------------------------------
# Summarise each model's 1985-2014 distribution
# ------------------------------------------------------------

# Carries forward last semester's model-specific baseline approach:
# each model is evaluated using its own historical distribution rather
# than only considering the multimodel mean
cmip6_model_climatology <- cmip6_historical_seasonal %>%
  group_by(model, member, knmi_index, file, domain) %>%
  summarise(
    model_mean_mm = mean(season_total_mm, na.rm = TRUE),
    model_sd_mm = sd(season_total_mm, na.rm = TRUE),
    model_p90_mm = quantile(season_total_mm, 0.90, na.rm = TRUE),
    model_p95_mm = quantile(season_total_mm, 0.95, na.rm = TRUE),
    model_n = sum(is.finite(season_total_mm)),
    .groups = "drop"
  )

# ============================================================
# ERA5 + APHRODITE MODEL EVALUATION
# ============================================================

# ------------------------------------------------------------
# Pair every model year with both observational references
# ------------------------------------------------------------

reference_pairs <- cmip6_historical_seasonal %>%
  select(
    model,
    member,
    knmi_index,
    file,
    domain,
    year,
    model_precip_mm = season_total_mm
  ) %>%
  inner_join(
    observations_seasonal %>%
      transmute(
        domain,
        year,
        reference_dataset = dataset,
        reference_precip_mm = precip
      ),
    by = c("domain", "year")
  )

# ------------------------------------------------------------
# Calculate model skill against each reference separately
# ------------------------------------------------------------

# The main scientific comparison is intentionally reference-dependent:
# the exact same CMIP6 model is evaluated once against ERA5 and once
# against APHRODITE.
cmip6_reference_evaluation <- reference_pairs %>%
  group_by(model, member, knmi_index, file, domain, reference_dataset) %>%
  summarise(
    n_years = sum(
      is.finite(model_precip_mm) & is.finite(reference_precip_mm)
    ),

    model_mean_mm = mean(model_precip_mm, na.rm = TRUE),
    reference_mean_mm = mean(reference_precip_mm, na.rm = TRUE),

    bias_mm = mean(
      model_precip_mm - reference_precip_mm,
      na.rm = TRUE
    ),

    bias_percent = 100 * bias_mm / reference_mean_mm,

    rmse_mm = sqrt(
      mean(
        (model_precip_mm - reference_precip_mm)^2,
        na.rm = TRUE
      )
    ),

    correlation = cor(
      model_precip_mm,
      reference_precip_mm,
      use = "complete.obs"
    ),

    model_sd_mm = sd(model_precip_mm, na.rm = TRUE),
    reference_sd_mm = sd(reference_precip_mm, na.rm = TRUE),
    sd_ratio = model_sd_mm / reference_sd_mm,

    # Interannual variability skill (IVS). Lower values indicate
    # closer agreement in the magnitude of year-to-year variability.
    # IVS = (SD_model / SD_reference - SD_reference / SD_model)^2
    ivs_score = (sd_ratio - 1 / sd_ratio)^2,

    model_p90_mm = quantile(model_precip_mm, 0.90, na.rm = TRUE),
    reference_p90_mm = quantile(reference_precip_mm, 0.90, na.rm = TRUE),
    p90_bias_mm = model_p90_mm - reference_p90_mm,

    model_p95_mm = quantile(model_precip_mm, 0.95, na.rm = TRUE),
    reference_p95_mm = quantile(reference_precip_mm, 0.95, na.rm = TRUE),
    p95_bias_mm = model_p95_mm - reference_p95_mm,

    # Fraction of model years exceeding the reference dataset's
    # empirical 95th-percentile seasonal total.
    fraction_above_reference_p95 = mean(
      model_precip_mm >= reference_p95_mm,
      na.rm = TRUE
    ),

    .groups = "drop"
  )

# ------------------------------------------------------------
# Put ERA5 and APHRODITE evaluations side-by-side
# ------------------------------------------------------------

reference_sensitivity <- cmip6_reference_evaluation %>%
  select(
    model,
    member,
    knmi_index,
    file,
    domain,
    reference_dataset,
    bias_percent,
    rmse_mm,
    correlation,
    sd_ratio,
    ivs_score,
    p95_bias_mm
  ) %>%
  pivot_wider(
    names_from = reference_dataset,
    values_from = c(
      bias_percent,
      rmse_mm,
      correlation,
      sd_ratio,
      ivs_score,
      p95_bias_mm
    ),
    names_sep = "_"
  ) %>%
  mutate(
    bias_percent_difference =
      bias_percent_APHRODITE - bias_percent_ERA5,
    rmse_difference_mm =
      rmse_mm_APHRODITE - rmse_mm_ERA5,
    correlation_difference =
      correlation_APHRODITE - correlation_ERA5
  ) %>%
  arrange(domain, model)

# ============================================================
# FIGURE
# ============================================================

plot_domain_levels <- c(
  "land_msea",
  "thailand",
  "chao_phraya_basin",
  "ayutthaya"
)

sea_model_order <- cmip6_historical_seasonal %>%
  filter(domain == "land_msea") %>%
  group_by(model) %>%
  summarise(
    mean_precip = mean(season_total_mm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_precip) %>%
  pull(model)

model_row_levels <- c(
  sea_model_order,
  "APHRODITE",
  "ERA5"
)

plot_colours <- c(
  "CMIP6" = "black",
  "ERA5" = "blue3",
  "APHRODITE" = "red3"
)

# ------------------------------------------------------------
# 15. Historical mean + range in one figure
# ------------------------------------------------------------

mean_range_plot_data <- bind_rows(
  cmip6_historical_seasonal %>%
    group_by(model, domain) %>%
    summarise(
      mean_precip = mean(season_total_mm, na.rm = TRUE),
      min_precip = min(season_total_mm, na.rm = TRUE),
      max_precip = max(season_total_mm, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    transmute(
      domain,
      row_label = model,
      source = "CMIP6",
      mean_precip,
      min_precip,
      max_precip
    ),

  observations_seasonal %>%
    group_by(dataset, domain) %>%
    summarise(
      mean_precip = mean(precip, na.rm = TRUE),
      min_precip = min(precip, na.rm = TRUE),
      max_precip = max(precip, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    transmute(
      domain,
      row_label = dataset,
      source = dataset,
      mean_precip,
      min_precip,
      max_precip
    )
) %>%
  mutate(
    domain = factor(domain, levels = plot_domain_levels),
    row_label = factor(row_label, levels = model_row_levels),
    source = factor(source, levels = c("CMIP6", "ERA5", "APHRODITE"))
  )

model_mean_range_plot <- ggplot(
  mean_range_plot_data,
  aes(
    y = row_label,
    colour = source
  )
) +
  geom_segment(
    aes(
      x = min_precip,
      xend = max_precip,
      yend = row_label
    ),
    linewidth = 0.7,
    alpha = 0.65
  ) +
  geom_point(
    aes(x = mean_precip),
    size = 2.2,
    alpha = 0.95
  ) +
  scale_colour_manual(values = plot_colours) +
  facet_grid(
    cols = vars(domain),
    scales = "fixed",
    space = "fixed",
    labeller = as_labeller(domain_labels)
  ) +
  labs(
    title = "Historical May-October precipitation across CMIP6 models and observational references",
    subtitle = "1985-2014 mean and interannual range",
    x = "Area-weighted mean May-October precipitation (mm)",
    y = NULL
  ) +
  guides(colour = "none") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 9.5),
    axis.text.y = element_text(size = 7.5),
    panel.spacing.x = grid::unit(0.7, "lines")
  )

print(model_mean_range_plot)

ggsave(
  filename = file.path(
    figures_dir,
    "cmip6_model_mean_range_vs_observations.png"
  ),
  plot = model_mean_range_plot,
  width = 15,
  height = 9,
  dpi = 300
)

# ============================================================
# SUPPORTING OUTPUT TABLES
# ============================================================

rmse_rank_agreement <- reference_sensitivity %>%
  group_by(domain) %>%
  summarise(
    rho = cor(
      rmse_mm_ERA5,
      rmse_mm_APHRODITE,
      method = "spearman",
      use = "complete.obs"
    ),
    .groups = "drop"
  )

ivs_rank_agreement <- reference_sensitivity %>%
  group_by(domain) %>%
  summarise(
    rho = cor(
      ivs_score_ERA5,
      ivs_score_APHRODITE,
      method = "spearman",
      use = "complete.obs"
    ),
    .groups = "drop"
  )

cat("\nRMSE rank agreement across observational references:\n")
print(rmse_rank_agreement)

cat("\nIVS rank agreement across observational references:\n")
print(ivs_rank_agreement)

# ============================================================
# OUTPUTS
# ============================================================

# ------------------------------------------------------------
# Save finalized historical CMIP6 products
# ------------------------------------------------------------

readr::write_csv(
  cmip6_domain_cell_counts,
  file.path(
    cmip6_output_dir,
    "cmip6_domain_cell_counts.csv"
  )
)

readr::write_csv(
  cmip6_historical_seasonal,
  file.path(
    cmip6_output_dir,
    "cmip6_historical_may_oct_seasonal_1985_2014.csv"
  )
)

readr::write_csv(
  cmip6_model_climatology,
  file.path(
    cmip6_output_dir,
    "cmip6_historical_model_climatology_1985_2014.csv"
  )
)

readr::write_csv(
  cmip6_reference_evaluation,
  file.path(
    cmip6_output_dir,
    "cmip6_historical_evaluation_by_reference.csv"
  )
)

readr::write_csv(
  reference_sensitivity,
  file.path(
    cmip6_output_dir,
    "cmip6_historical_reference_sensitivity.csv"
  )
)

readr::write_csv(
  ivs_rank_agreement,
  file.path(
    cmip6_output_dir,
    "cmip6_interannual_variability_reference_rank_agreement.csv"
  )
)

cat("\n03_cmip6.R complete.\n")
cat("Saved historical CMIP6 evaluation outputs to outputs/cmip6_historical/.\n")
