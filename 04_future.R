# ============================================================
# CMIP6 Monsoon Precipitation: Spatial Scale and Observational 
#                      Product Dependence
# 04_future.R
#
# Hannah Lacey
# Advisor: Dr. Ryan Sriver
# ATMS596
# University of Illinois Urbana-Champaign
# December 2026
#
# Scenario: SSP2-4.5
# Monsoon season: May-October
#
# Comparison periods:
#   Historical:   1985-2014
#   Mid-century:  2031-2060
#   Late-century: 2071-2100
#
# Uses the same KNMI gridded CMIP6 files and the same spatial
# extraction / land-masking workflow as 03_cmip6.R.
# ============================================================

# ------------------------------------------------------------
# Load project setup and define analysis periods
# ------------------------------------------------------------

source("C:/Users/hanna/Documents/CMIP6_Monsoon/scripts/01_setup.R")

project_dir <- "C:/Users/hanna/Documents/CMIP6_Monsoon"
outputs_dir <- file.path(project_dir, "outputs")
future_output_dir <- file.path(outputs_dir, "cmip6_future")

dir.create(
  future_output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)
final_analysis_domains <- domains[c("ayutthaya", "chao_phraya_basin", "thailand")]
final_domain_order <- c("ayutthaya", "chao_phraya_basin", "thailand", "land_msea")
domain_labels <- c(
  "ayutthaya" = "City of Ayutthaya",
  "chao_phraya_basin" = "Chao Phraya River Basin",
  "thailand" = "Thailand",
  "land_msea" = "Mainland Southeast Asia"
)
period_levels <- c("1985-2014", "2031-2060", "2071-2100")
future_period_levels <- c("2031-2060", "2071-2100")
period_definitions <- tibble(
  period = period_levels,
  start_year = c(1985, 2031, 2071),
  end_year = c(2014, 2060, 2100)
)
selected_years <- c(1985:2014, 2031:2060, 2071:2100)
season_months <- 5:10
expected_season_months <- length(season_months)

future_colours <- c("2031-2060" = "blue3", "2071-2100" = "red3")

# Historical observational seasonal totals produced by 02_observations.R
# are used only as reference for the historical rare event analysis
obs_file <- file.path(
  outputs_dir,
  "observations_seasonal_1985_2014.csv"
)

if (!file.exists(obs_file)) {
  stop(
    "Observational seasonal file not found. Run 02_observations.R first:\n",
    obs_file
  )
}

observations_seasonal <- readr::read_csv(
  obs_file,
  show_col_types = FALSE
) %>%
  filter(
    dataset %in% c("ERA5", "APHRODITE"),
    year >= 1985,
    year <= 2014
  )

# ------------------------------------------------------------
# Locate the same CMIP6 SSP245 files used in 03_cmip6.R
# ------------------------------------------------------------

cmip6_indiv_dir <- file.path(
  raw_dir,
  "CMIP6",
  "cmip6_individual_ssp245"
)

cmip6_files <- list.files(
  cmip6_indiv_dir,
  pattern = paste0(
    "^pr_mon_mod_ssp245_192_[0-9]{3}_",
    "90-143E_-13-29\\.5N_1951-2100_su\\.nc$"
  ),
  full.names = TRUE
) %>%
  sort()

if (length(cmip6_files) == 0) {
  stop(
    "No CMIP6 files found in: ",
    cmip6_indiv_dir
  )
}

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
  "\nNumber of CMIP6 files found: ",
  length(cmip6_files),
  "\nAll matching files will be attempted; unreadable files will be skipped automatically.\n",
  sep = ""
)

# ============================================================
# NETCDF HELPER FUNCTIONS
# ============================================================

# ------------------------------------------------------------
# Decode NetCDF time
# ------------------------------------------------------------

read_nc_time <- function(nc) {

  time_vals <- ncdf4::ncvar_get(nc, "time")
  time_units <- ncdf4::ncatt_get(nc, "time", "units")$value

  if (grepl("days since", time_units)) {

    origin <- sub("days since ", "", time_units)
    origin <- sub(" .*", "", origin)

    dates <- as.Date(
      time_vals,
      origin = origin
    )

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

    stop(
      "Unsupported time units: ",
      time_units
    )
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
      "lon",
      "longitude",
      "lat",
      "latitude",
      "time",
      "model",
      "member",
      "height",
      "bnds",
      "time_bnds"
    )
  )

  if (length(non_coord) == 0) {
    stop(
      "Could not identify precipitation variable."
    )
  }

  non_coord[1]
}

# ------------------------------------------------------------
# Convert precipitation raster to monthly totals
# ------------------------------------------------------------

convert_pr_raster_to_mm_month <- function(
    r,
    units,
    dates
) {

  if (terra::nlyr(r) != length(dates)) {
    stop(
      "Raster layer count does not match decoded dates."
    )
  }
  units_lower <- tolower(units)
  if (
    grepl("kg", units_lower) &&
    grepl("s-1|s\\^-1|/s", units_lower)
  ) {
    # kg m-2 s-1 is equivalent to mm/s
    time_factor <-
      lubridate::days_in_month(dates) *
      24 * 60 * 60

  } else if (
    grepl("mm", units_lower) &&
    grepl(
      "day|d-1|d\\^-1|/day|/d",
      units_lower
    )
  ) {
    # mm/day -> mm/month
    time_factor <-
      lubridate::days_in_month(dates)
  } else if (grepl("mm", units_lower)) {
    # Already a monthly total
    time_factor <- rep(
      1,
      length(dates)
    )
  } else {
    stop(
      "Unsupported precipitation units: ",
      units
    )
  }
  r_mm_month <- r

  for (
    i in seq_len(
      terra::nlyr(r_mm_month)
    )
  ) {
    r_mm_month[[i]] <-
      r_mm_month[[i]] *
      time_factor[i]
  }
  r_mm_month
}

# ------------------------------------------------------------
# Read model/member metadata
# ------------------------------------------------------------

get_cmip6_metadata <- function(nc, file) {
  source_att <-
    ncdf4::ncatt_get(nc, 0, "source_id")
  variant_att <-
    ncdf4::ncatt_get(nc, 0, "variant_label")
  source_id <- if (
    isTRUE(source_att$hasatt)
  ) {
    source_att$value
  } else {
    NA_character_
  }

  variant_label <- if (
    isTRUE(variant_att$hasatt)
  ) {
    variant_att$value
  } else {
    NA_character_
  }

  knmi_index <- stringr::str_match(
    basename(file),
    "_([0-9]{3})_90-143E_"
  )[, 2]

  if (
    is.null(source_id) ||
    length(source_id) == 0 ||
    is.na(source_id) ||
    source_id == ""
  ) {
    source_id <- paste0("KNMI_model_", knmi_index)
  }

  if (
    is.null(variant_label) ||
    length(variant_label) == 0 ||
    is.na(variant_label) ||
    variant_label == ""
  ) {
    variant_label <-
      NA_character_
  }

  list(
    model = as.character(source_id),
    member = as.character(variant_label),
    knmi_index = as.character(knmi_index)
  )
}

# ------------------------------------------------------------
# Assign each year to one of the three 30-year periods
# ------------------------------------------------------------

assign_period <- function(year) {
  dplyr::case_when(
    year >= 1985 & year <= 2014 ~ "1985-2014",
    year >= 2031 & year <= 2060 ~ "2031-2060",
    year >= 2071 & year <= 2100 ~ "2071-2100",
    TRUE ~ NA_character_
  )
}

# ============================================================
# PROCESS INDIVIDUAL CMIP6 MODELS
# ============================================================

# ------------------------------------------------------------
# Read one model and calculate spatial means
# ------------------------------------------------------------

read_cmip6_future_file <- function(file) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  metadata <- get_cmip6_metadata(nc, file)
  model_name <- metadata$model
  member_name <- metadata$member
  knmi_index <- metadata$knmi_index
  cat("Reading:", basename(file), "->", model_name, "\n")
  pr_var <- find_pr_var(nc)
  all_dates <- read_nc_time(nc)
  pr_units <- ncdf4::ncatt_get(nc, pr_var, "units")$value
  # Only retain May-October layers in the three analysis periods.
  keep_idx <- which(
    lubridate::year(all_dates) %in%
      selected_years &
      lubridate::month(all_dates) %in%
      season_months
  )
  expected_layers <- length(selected_years) * expected_season_months
  if (
    length(keep_idx) !=
    expected_layers
  ) {
    warning(
      basename(file),
      " contains ",
      length(keep_idx),
      " selected May-October layers; expected ",
      expected_layers,
      "."
    )
  }
  dates <- all_dates[keep_idx]
  r <- terra::rast(file, subds = pr_var)
  if (
    terra::nlyr(r) !=
    length(all_dates)
  ) {
    stop(
      "Time mismatch in ", basename(file), ": ", terra::nlyr(r), 
      " raster layers but ", length(all_dates), " decoded dates.")
  }
  r <- r[[keep_idx]]
  terra::time(r) <- dates
  r_mm_month <- convert_pr_raster_to_mm_month(r, units = pr_units, dates = dates)
  if (terra::ncell(r_mm_month) <= 1) {
    stop(
      "CMIP6 file is not spatially gridded: ",
      basename(file)
    )
  }

  # Ayutthaya, Chao Phraya Basin, and Thailand domains
  analysis_domain_monthly <-
    purrr::map_dfr(
      names(
        final_analysis_domains
      ),
      function(domain_name) {
        r_domain <-
          extract_land_masked_extent(
            r_mm_month,
            final_analysis_domains[[domain_name]]
          )
        tibble(
          model = model_name,
          member = member_name,
          knmi_index = knmi_index,
          file = basename(file),
          date = dates,
          year = lubridate::year(dates),
          month = lubridate::month(dates),
          domain = domain_name,
          pr_mm_month = area_weighted_mean(r_domain)
        )
      }
    )

  # Mainland Southeast Asia domain
  r_msea <-
    extract_land_domain(
      r_mm_month,
      land_msea
    )

  msea_monthly <- tibble(
    model = model_name,
    member = member_name,
    knmi_index = knmi_index,
    file = basename(file),
    date = dates,
    year = lubridate::year(dates),
    month = lubridate::month(dates),
    domain = "land_msea",
    pr_mm_month = area_weighted_mean(r_msea)
  )
  bind_rows(analysis_domain_monthly, msea_monthly)
}

# ============================================================
# READ ALL MODELS
# ============================================================

# ------------------------------------------------------------
# Process all available files safely
# ------------------------------------------------------------

safe_read_cmip6_future_file <- purrr::safely(
  read_cmip6_future_file,
  otherwise = NULL,
  quiet = TRUE
)

cmip6_attempts <- purrr::map(cmip6_files, safe_read_cmip6_future_file)

cmip6_failed_files <- tibble::tibble(
  file = cmip6_files,
  result = purrr::map(cmip6_attempts, "result"),
  error = purrr::map(cmip6_attempts, "error")
) %>%
  dplyr::mutate(
    knmi_index = stringr::str_match(
      basename(file),
      "_([0-9]{3})_90-143E_"
    )[, 2],
    
    error_message = purrr::map_chr(
      error,
      function(x) {
        if (is.null(x)) {
          NA_character_
        } else {
          conditionMessage(x)
        }
      }
    )
  ) %>%
  dplyr::filter(
    !is.na(error_message)
  ) %>%
  dplyr::select(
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
      future_output_dir,
      "cmip6_future_failed_files.csv"
    )
  )
}

cmip6_results <-
  purrr::map(
    cmip6_attempts,
    "result"
  ) %>%
  purrr::compact()

cat(
  "\nSuccessfully processed ",
  length(cmip6_results),
  " CMIP6 models.\n",
  sep = ""
)

cmip6_selected_monthly <-
  bind_rows(
    cmip6_results
  ) %>%
  mutate(
    domain =
      factor(
        domain,
        levels =
          final_domain_order
      )
  ) %>%
  arrange(
    domain,
    model,
    member,
    date
  )

# ------------------------------------------------------------
# Calculate May-October seasonal totals
# ------------------------------------------------------------

cmip6_seasonal <- cmip6_selected_monthly %>%
  group_by(model, member, knmi_index, file, domain, year) %>%
  summarise(
    season_total_mm =
      sum(
        pr_mm_month,
        na.rm = TRUE
      ),
    n_months = n(),
    .groups = "drop"
  ) %>%
  filter(
    n_months ==
      expected_season_months
  ) %>%
  mutate(
    domain =
      as.character(domain),
    period =
      assign_period(year),
    period =
      factor(
        period,
        levels =
          period_levels
      )
  ) %>%
  filter(
    !is.na(period)
  ) %>%
  arrange(
    domain,
    model,
    period,
    year
  )

period_counts <- cmip6_seasonal %>%
  count(model, member, domain, period, name = "n_years")

if (
  any(period_counts$n_years != 30)
) {

  warning(
    "At least one model-domain-period does not contain 30 complete May-October seasons."
  )
}

cat(
  "\nSeasonal counts by period:\n"
)

print(
  period_counts,
  n = Inf
)

# ============================================================
# PERIOD STATISTICS AND FUTURE CHANGES
# ============================================================

# ------------------------------------------------------------
# Summarize each model in each 30 year period
# ------------------------------------------------------------

cmip6_period_summary <- cmip6_seasonal %>%
  group_by(model, member, knmi_index, file, domain, period) %>%
  summarise(
    mean_mm = mean(season_total_mm, na.rm = TRUE),
    sd_mm = sd(season_total_mm, na.rm = TRUE),
    min_mm = min(season_total_mm, na.rm = TRUE),
    max_mm = max(season_total_mm, na.rm = TRUE),
    p90_mm = quantile(season_total_mm, 0.90, na.rm = TRUE),
    p95_mm = quantile(season_total_mm, 0.95, na.rm = TRUE),
    .groups = "drop"
  )

# ------------------------------------------------------------
# Historical model-specific baseline
# ------------------------------------------------------------

historical_summary <-
  cmip6_period_summary %>%
  filter(
    period ==
      "1985-2014"
  ) %>%
  transmute(
    model,
    member,
    knmi_index,
    file,
    domain,
    historical_mean_mm = mean_mm,
    historical_sd_mm = sd_mm,
    historical_p95_mm = p95_mm
  )

# ------------------------------------------------------------
# Future changes relative to each model's own baseline
# ------------------------------------------------------------

cmip6_future_changes <-
  cmip6_period_summary %>%
  filter(
    period %in%
      future_period_levels
  ) %>%
  left_join(
    historical_summary,
    by = c("model", "member", "knmi_index", "file", "domain")
  ) %>%
  mutate(
    mean_change_mm = mean_mm - historical_mean_mm,
    mean_change_percent = 100 * mean_change_mm / historical_mean_mm,
    sd_change_mm = sd_mm - historical_sd_mm,
    sd_change_percent = 100 * sd_change_mm / historical_sd_mm,
    p95_change_mm = p95_mm - historical_p95_mm,
    p95_change_percent = 100 * p95_change_mm / historical_p95_mm
  )

# ------------------------------------------------------------
# Frequency of future seasons above historical p95
# ------------------------------------------------------------

future_p95_exceedance <-
  cmip6_seasonal %>%
  filter(
    period %in%
      future_period_levels
  ) %>%
  left_join(
    historical_summary %>%
      select(model, member, domain, historical_p95_mm),
    by = c("model", "member", "domain")
  ) %>%
  group_by(model, member, domain, period) %>%
  summarise(
    n_years = n(),
    n_above_historical_p95 =
      sum(season_total_mm > historical_p95_mm, na.rm = TRUE),
    fraction_above_historical_p95 =
      mean(season_total_mm > historical_p95_mm, na.rm = TRUE),
    percent_above_historical_p95 = 100 * fraction_above_historical_p95,
    .groups = "drop"
  )

cmip6_future_changes <-
  cmip6_future_changes %>%
  left_join(
    future_p95_exceedance,
    by = c("model", "member", "domain", "period")
  )

# ------------------------------------------------------------
# Ensemble-level summary
# ------------------------------------------------------------

cmip6_future_ensemble_summary <-
  cmip6_future_changes %>%
  group_by(
    domain,
    period
  ) %>%
  summarise(
    n_models = n(),
    median_mean_change_percent = median(mean_change_percent, na.rm = TRUE),
    q25_mean_change_percent = quantile(mean_change_percent, 0.25, na.rm = TRUE),
    q75_mean_change_percent = quantile(mean_change_percent, 0.75, na.rm = TRUE),
    percent_models_wetter = 100 * mean(mean_change_percent > 0, na.rm = TRUE),
    median_sd_change_percent = median(sd_change_percent, na.rm = TRUE),
    percent_models_more_variable = 100 * mean(sd_change_percent > 0, na.rm = TRUE),
    median_p95_change_percent = median(p95_change_percent, na.rm = TRUE),
    percent_models_p95_increases = 100 * mean(p95_change_percent > 0, na.rm = TRUE),
    median_percent_above_historical_p95 = median(percent_above_historical_p95, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nEnsemble summary of projected changes:\n")
print(cmip6_future_ensemble_summary, n = Inf, width = Inf)

# ============================================================
# FUTURE RECURRENCE OF EACH MODEL'S HISTORICAL 30-YEAR EXTREME
# ============================================================
# For each model and spatial domain, define the historical extreme as the
# wettest May-October season during 1985-2014. Then locate that precipitation
# amount within each model's 2031-2060 and 2071-2100 distributions.
#
# The historical threshold is the maximum of a 30-year sample so
# its empirical historical frequency is approximately 1/30 = 3.33%.
# Therefore we also report a frequency multiplier relative to that baseline.

historical_30yr_extreme <- cmip6_seasonal %>%
  filter(period == "1985-2014") %>%
  group_by(model, member, knmi_index, file, domain) %>%
  summarise(historical_max_mm = max(
      season_total_mm,
      na.rm = TRUE
    ),
    historical_max_year = year[
      which.max(season_total_mm)
    ][1],
    n_historical_years = n(),
    .groups = "drop"
  )

historical_extreme_future_position <- cmip6_seasonal %>%
  filter(
    period %in% future_period_levels
  ) %>%
  left_join(
    historical_30yr_extreme %>%
      select(model, member, domain, historical_max_mm, historical_max_year, n_historical_years),
    by = c("model", "member", "domain")
  ) %>%
  group_by(model, member, domain, period) %>%
  summarise(
    historical_max_mm = first(historical_max_mm),
    historical_max_year = first(historical_max_year),
    n_future_years = n(),
    # Empirical percentile position of the historical maximum
    # within the future 30-year distribution
    future_quantile_percent = 100 * mean(season_total_mm <= historical_max_mm, na.rm = TRUE),
    # Fraction of future seasons at least as wet as the
    # model's historical 30-year maximum
    future_extreme_frequency_percent = 100 * mean( season_total_mm >= historical_max_mm, na.rm = TRUE),
    n_future_extreme_seasons = sum(season_total_mm >= historical_max_mm, na.rm = TRUE),
    # Empirical recurrence interval within the future period
    # Inf = the historical maximum is never reached in that
    # model's 30-year future window
    future_empirical_return_period_years =
      if_else(
        n_future_extreme_seasons > 0,
        n_future_years / n_future_extreme_seasons,
        Inf
      ),
    # Relative to the historical empirical frequency of 1 in 30 years
    frequency_multiplier_vs_historical =
      future_extreme_frequency_percent /
      (100 / first(n_historical_years)),
    .groups = "drop"
  )

historical_extreme_future_summary <- historical_extreme_future_position %>%
  group_by(domain, period) %>%
  summarise(
    n_models = n(),
    mean_future_quantile_percent =
      mean(future_quantile_percent, na.rm = TRUE),
    median_future_quantile_percent =
      median(future_quantile_percent, na.rm = TRUE),
    q25_future_quantile_percent =
      quantile(future_quantile_percent, 0.25, na.rm = TRUE),
    q75_future_quantile_percent =
      quantile(future_quantile_percent, 0.75, na.rm = TRUE),
    mean_future_extreme_frequency_percent =
      mean(future_extreme_frequency_percent, na.rm = TRUE),
    median_future_extreme_frequency_percent =
      median(future_extreme_frequency_percent, na.rm = TRUE),
    mean_frequency_multiplier_vs_historical =
      mean(frequency_multiplier_vs_historical, na.rm = TRUE),
    median_frequency_multiplier_vs_historical =
      median(frequency_multiplier_vs_historical, na.rm = TRUE),
    percent_models_extreme_becomes_more_common =
      100 * mean(future_extreme_frequency_percent > (100 / 30), na.rm = TRUE),
    .groups = "drop"
  )

cat(
  "\nFuture position of each model's historical 30-year maximum:\n"
)

print(
  historical_extreme_future_summary,
  n = Inf,
  width = Inf
)

# ============================================================
# 2011-LIKE WET-SEASON ANALYSIS
# ============================================================

# ------------------------------------------------------------
# Historical ERA5 / APHRODITE reference characteristics
# ------------------------------------------------------------

observed_2011_reference <- observations_seasonal %>%
  group_by(domain, dataset
  ) %>%
  summarise(
    observed_historical_mean_mm = mean(precip, na.rm = TRUE),
    observed_historical_sd_mm = sd(precip, na.rm = TRUE),
    observed_2011_mm = precip[year == 2011][1],
    # Empirical 1985-2014 frequency of a season at least as wet
    # as 2011 in the corresponding observational product
    historical_2011_like_percent = 100 *
      mean(precip >= precip[year == 2011][1], na.rm = TRUE),
    .groups = "drop"
  )

if (
  any(
    !is.finite(
      observed_2011_reference$observed_2011_mm
    )
  )
) {
  # In case of error:
  stop(
    "Could not identify a 2011 observational seasonal total for every domain/reference."
  )
}

# ------------------------------------------------------------
# Apply projected model changes to ERA5 and APHRODITE separately
# ------------------------------------------------------------

# Use linear delta scaling so each model contributes its projected
# change in the seasonal mean and year-to-year variability, while
# keeping ERA5 and APHRODITE as separate historical baselines.
#
# For each future model year:
#   future reference mean =
#     observed historical mean * (model future mean / model historical mean)
#
#   future reference anomaly =
#     model future anomaly * (observed historical SD / model historical SD)
#
# This lets the future projections reflect the modelled climate-change
# signal without directly comparing biased raw GCM precipitation to an
# observed threshold.

reference_anchored_future_seasons <- cmip6_seasonal %>%
  filter(
    period %in% future_period_levels
  ) %>%
  left_join(
    cmip6_period_summary %>%
      filter(
        period %in% future_period_levels
      ) %>%
      select(
        model,
        member,
        domain,
        period,
        future_model_mean_mm = mean_mm,
        future_model_sd_mm = sd_mm
      ),
    by = c("model", "member", "domain", "period")
  ) %>%
  left_join(
    historical_summary %>%
      select(
        model,
        member,
        domain,
        historical_model_mean_mm =
          historical_mean_mm,
        historical_model_sd_mm =
          historical_sd_mm
      ),
    by = c("model", "member", "domain")
  ) %>%
  tidyr::crossing(
    dataset = c("ERA5", "APHRODITE")
  ) %>%
  left_join(
    observed_2011_reference,
    by = c("domain", "dataset")
  ) %>%
  mutate(
    model_mean_change_factor = future_model_mean_mm / historical_model_mean_mm,
    historical_sd_scaling = observed_historical_sd_mm / historical_model_sd_mm,
    reference_anchored_future_mean_mm = observed_historical_mean_mm * model_mean_change_factor,
    adjusted_future_precip_mm =
      reference_anchored_future_mean_mm +
      (season_total_mm - future_model_mean_mm) * historical_sd_scaling
  )


# ------------------------------------------------------------
# How often does a 2011-like season occur in the future?
# ------------------------------------------------------------

future_2011_like_by_model <- reference_anchored_future_seasons %>%
  group_by(model, member, domain, period, dataset) %>%
  summarise(
    observed_2011_mm =
      first(observed_2011_mm),
    historical_2011_like_percent =
      first(historical_2011_like_percent),
    future_2011_like_percent =
      100 *
      mean(adjusted_future_precip_mm >= observed_2011_mm, na.rm = TRUE),
    n_future_2011_like =
      sum(adjusted_future_precip_mm >= observed_2011_mm, na.rm = TRUE),
    n_future_years = n(),
    future_2011_like_return_period_years =
      dplyr::if_else(
        n_future_2011_like > 0,
        n_future_years /
          n_future_2011_like,
        Inf
      ),
    frequency_multiplier_vs_historical =
      future_2011_like_percent /
      historical_2011_like_percent,
    .groups = "drop"
  )

future_2011_like_summary <- future_2011_like_by_model %>%
  group_by(domain, period, dataset) %>%
  summarise(n_models = n(),
    observed_2011_mm =
      first(observed_2011_mm),
    historical_2011_like_percent =
      first(historical_2011_like_percent),
    median_future_2011_like_percent =
      median(future_2011_like_percent, na.rm = TRUE),
    q25_future_2011_like_percent =
      quantile(future_2011_like_percent, 0.25, na.rm = TRUE),
    q75_future_2011_like_percent =
      quantile(future_2011_like_percent, 0.75, na.rm = TRUE),
    median_frequency_multiplier_vs_historical =
      median(frequency_multiplier_vs_historical, na.rm = TRUE),
    percent_models_2011_like_more_frequent =
      100 * mean(future_2011_like_percent > historical_2011_like_percent, na.rm = TRUE),
    .groups = "drop"
  )

cat(
  "\nReference-anchored future frequency of a 2011-like May-October season:\n"
)

print(future_2011_like_summary, n = Inf, width = Inf)

# Broad-to-local order for presentation figures
future_domain_order <- c("land_msea", "thailand", "chao_phraya_basin", "ayutthaya")

# ============================================================
# FIGURE
# ============================================================

# ------------------------------------------------------------
# Reference-anchored future frequency of a 2011-like season
# ------------------------------------------------------------

future_2011_plot_data <- future_2011_like_by_model %>%
  mutate(
    domain = factor(domain, levels = future_domain_order),
    period = factor(period, levels = future_period_levels),
    dataset = factor(dataset, levels = c("ERA5", "APHRODITE"))
  )

future_2011_reference_plot <- ggplot(
  future_2011_plot_data,
  aes(
    x = domain,
    y = future_2011_like_percent,
    colour = period
  )
) +
  geom_boxplot(
    aes(
      group =
        interaction(
          domain,
          period
        )
    ),
    position =
      position_dodge(
        width = 0.70
      ),
    width = 0.55,
    outlier.shape = NA,
    fill = NA,
    linewidth = 0.7
  ) +
  geom_point(
    position =
      position_jitterdodge(
        jitter.width = 0.08,
        dodge.width = 0.70
      ),
    alpha = 0.45,
    size = 1.3
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    position =
      position_dodge(
        width = 0.70
      ),
    shape = 18,
    size = 3.0
  ) +
  scale_colour_manual(
    values = future_colours,
    name = NULL
  ) +
  scale_x_discrete(
    labels = function(x) {
      stringr::str_wrap(
        unname(
          domain_labels[x]
        ),
        width = 18
      )
    }
  ) +
  facet_wrap(
    ~ dataset,
    ncol = 1
  ) +
  labs(
    title = "Projected recurrence of 2011-like May-October precipitation",
    subtitle = "2011 thresholds defined separately using ERA5 and APHRODITE",
    x = NULL,
    y = "Seasons exceeding the 2011 precipitation threshold (%)"
  ) +
  theme_bw() +
  theme(
    legend.position = "top",
    axis.text.x =
      element_text(
        size = 9
      )
  )

print(
  future_2011_reference_plot
)

ggsave(
  filename = file.path(
    figures_dir,
    "cmip6_future_2011_like_frequency_by_reference.png"
  ),
  plot =
    future_2011_reference_plot,
  width = 10,
  height = 9,
  dpi = 300
)

# ============================================================
# OUTPUTS
# ============================================================

# ------------------------------------------------------------
# Save future-analysis products
# ------------------------------------------------------------

readr::write_csv(
  cmip6_seasonal,
  file.path(
    future_output_dir,
    "cmip6_may_oct_seasonal_selected_periods.csv"
  )
)

readr::write_csv(
  cmip6_period_summary,
  file.path(
    future_output_dir,
    "cmip6_period_summary.csv"
  )
)

readr::write_csv(
  cmip6_future_changes,
  file.path(
    future_output_dir,
    "cmip6_future_changes_relative_to_1985_2014.csv"
  )
)

readr::write_csv(
  cmip6_future_ensemble_summary,
  file.path(
    future_output_dir,
    "cmip6_future_ensemble_summary.csv"
  )
)

readr::write_csv(
  observed_2011_reference,
  file.path(
    future_output_dir,
    "observed_2011_reference_by_domain.csv"
  )
)

readr::write_csv(
  future_2011_like_by_model,
  file.path(
    future_output_dir,
    "cmip6_future_2011_like_frequency_by_reference_and_model.csv"
  )
)

readr::write_csv(
  future_2011_like_summary,
  file.path(
    future_output_dir,
    "cmip6_future_2011_like_frequency_by_reference_summary.csv"
  )
)


readr::write_csv(
  historical_extreme_future_position,
  file.path(
    future_output_dir,
    "cmip6_historical_30yr_max_future_position_by_model.csv"
  )
)

readr::write_csv(
  historical_extreme_future_summary,
  file.path(
    future_output_dir,
    "cmip6_historical_30yr_max_future_summary.csv"
  )
)

cat("\n04_future.R complete.\n")
