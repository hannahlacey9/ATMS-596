# ============================================================
# CMIP6 Monsoon Precipitation: Spatial Scale and Observational 
#                      Product Dependence
# 01_setup.R
#
# Hannah Lacey
# Advisor: Dr. Ryan Sriver
# ATMS596
# University of Illinois Urbana-Champaign
# December 2026
# ============================================================

# ------------------------------------------------------------
# Packages
# ------------------------------------------------------------

library(terra)
library(ncdf4)
library(tidyverse)
library(lubridate)
library(sf)
library(rnaturalearth)

# ------------------------------------------------------------
# Project directories
# ------------------------------------------------------------

data_dir <- "C:/Users/hanna/Documents/CMIP6_Monsoon/data"
raw_dir <- file.path(data_dir, "raw")
processed_dir <- file.path(data_dir, "processed")

era5_dir <- file.path(raw_dir, "ERA5")
aphrodite_dir <- file.path(raw_dir, "APHRODITE")
gpcp_dir <- file.path(raw_dir, "GPCP")
cmip6_dir <- file.path(raw_dir, "CMIP6")

figures_dir <- "C:/Users/hanna/Documents/CMIP6_Monsoon/figures"
outputs_dir <- "C:/Users/hanna/Documents/CMIP6_Monsoon/outputs"

# ------------------------------------------------------------
# Monsoon season: May through October
# ------------------------------------------------------------

monsoon_months <- 5:10

# ------------------------------------------------------------
# Spatial domains
# ------------------------------------------------------------

# Geographic reference data used for land masks and country polygons
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  st_make_valid()

# Alias retained for plotting scripts
world_sf <- world

# Global land mask used for the rectangular Ayutthaya and basin domains
global_land_sf <- world %>%
  st_union() %>%
  st_as_sf()

st_crs(global_land_sf) <- 4326

global_land <- terra::vect(global_land_sf)


# ------------------------------------------------------------
# Ayutthaya Domain
# ------------------------------------------------------------

# Local scale: 0.5° x 0.5° box around Ayutthaya, Thailand
ayutthaya <- ext(
  100.25, 100.75,   # longitude
  14.10, 14.60      # latitude
)

# sf square showing the actual 0.5° x 0.5° Ayutthaya analysis domain
# on the locator map
ayutthaya_sf <- st_as_sfc(
  st_bbox(
    c(
      xmin = 100.25,
      xmax = 100.75,
      ymin = 14.10,
      ymax = 14.60
    ),
    crs = st_crs(4326)
  )
) %>%
  st_as_sf() %>%
  mutate(domain = "City of Ayutthaya")

# ------------------------------------------------------------
# Chao Phraya Basin Domain
# ------------------------------------------------------------

# Basin-scale rectangular analysis domain
# Coordinates retained from last semester
chao_phraya_basin <- ext(
  98.5, 101.5,
  14.0, 19.5
)

# sf version used for plotting the analysis-domain boundary
chao_phraya_sf <- st_as_sfc(
  st_bbox(
    c(xmin = 98.5, xmax = 101.5, ymin = 14.0, ymax = 19.5),
    crs = st_crs(4326)
  )
) %>%
  st_as_sf() %>%
  mutate(domain = "Chao Phraya Basin")


# ------------------------------------------------------------
# Thailand Domain
# ------------------------------------------------------------

# Bounding box retained only for more efficient raster cropping
# The analysis itself uses the Thailand land polygon below
thailand_extent <- ext(
  97, 106,
  5, 21
)

# Actual Thailand land polygon used for precipitation extraction
thailand_sf <- world %>%
  filter(admin == "Thailand") %>%
  st_make_valid() %>%
  st_union() %>%
  st_as_sf() %>%
  mutate(domain = "Thailand")

st_crs(thailand_sf) <- 4326

# terra version used for raster masking
thailand <- terra::vect(thailand_sf)

# ------------------------------------------------------------
# Mainland Southeast Asia Domain
# ------------------------------------------------------------

# Land-masked Mainland Southeast Asia domain
# Adapted from Iqbal et al., 2021
msea_countries <- world %>%
  filter(
    admin %in% c(
      "Myanmar",
      "Thailand",
      "Laos",
      "Cambodia",
      "Vietnam",
      "Malaysia"
    )
  )

# Separate Peninsular Malaysia from Malaysian Borneo
malaysia <- world %>%
  filter(admin == "Malaysia")

# Split Malaysia into individual polygons
malaysia_geom <- st_geometry(malaysia) %>%
  st_cast("POLYGON")

malaysia_parts <- st_sf(
  geometry = malaysia_geom,
  crs = st_crs(world)
)

# Calculate centroids in a projected CRS, then convert back to lon/lat
malaysia_centroids <- malaysia_parts %>%
  st_transform(3857) %>%
  st_centroid() %>%
  st_transform(4326)

malaysia_parts$lon <- st_coordinates(malaysia_centroids)[, 1]

# Retain only Peninsular Malaysia
peninsular_malaysia <- malaysia_parts %>%
  filter(lon < 105)

msea_mainland <- msea_countries %>%
  filter(admin != "Malaysia")

land_msea_sf <- bind_rows(
  msea_mainland,
  peninsular_malaysia
) %>%
  st_make_valid() %>%
  st_union() %>%
  st_as_sf() %>%
  mutate(domain = "Mainland Southeast Asia")

st_crs(land_msea_sf) <- 4326

land_msea <- terra::vect(land_msea_sf)

# ------------------------------------------------------------
# Spatial extraction helper
# ------------------------------------------------------------

# For rectangular domains, crop to the extent and apply the global land mask
# For polygon domains (e.g., Thailand), crop and mask directly to the polygon
extract_land_masked_extent <- function(
    r,
    domain_extent,
    land_polygon = global_land
) {

  if (inherits(domain_extent, "SpatVector")) {
    r_crop <- crop(r, ext(domain_extent), snap = "near")
    r_mask <- mask(r_crop, domain_extent, touches = FALSE)
  } else {
    r_crop <- crop(r, domain_extent, snap = "near")
    r_mask <- mask(r_crop, land_polygon, touches = FALSE)
  }

  return(r_mask)
}

# ------------------------------------------------------------
# Domain names
# ------------------------------------------------------------

# Primary analysis domains
# Ayutthaya and basin are rectangular land-masked extents 
# whereas Thailand is a land polygon.
domains <- list(
  ayutthaya = ayutthaya,
  chao_phraya_basin = chao_phraya_basin,
  thailand = thailand
)

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

# Crop a raster to a specified domain
crop_domain <- function(r, domain) {
  crop(r, domain)
}

# Calculate spatial mean of a raster
spatial_mean <- function(r) {
  global(r, fun = "mean", na.rm = TRUE)[, 1]
}

# Calculate May to October seasonal precipitation total
calculate_seasonal_total <- function(data,
                                     date_col = "date",
                                     precip_col = "precip",
                                     months = monsoon_months) {
  data %>%
    mutate(
      year = year(.data[[date_col]]),
      month = month(.data[[date_col]])
    ) %>%
    filter(month %in% months) %>%
    group_by(year) %>%
    summarise(
      precip = sum(.data[[precip_col]], na.rm = TRUE),
      .groups = "drop"
    )
}

# Calculate monthly precipitation totals
calculate_monthly_total <- function(data,
                                    date_col = "date",
                                    precip_col = "precip") {
  data %>%
    mutate(
      year = year(.data[[date_col]]),
      month = month(.data[[date_col]])
    ) %>%
    group_by(year, month) %>%
    summarise(
      precip = sum(.data[[precip_col]], na.rm = TRUE),
      .groups = "drop"
    )
}

# ------------------------------------------------------------
# Basic plotting function
# ------------------------------------------------------------

plot_seasonal_timeseries <- function(data) {
  
  ggplot(
    data,
    aes(
      x = year,
      y = precip,
      colour = dataset
    )
  ) +
    geom_line(linewidth = 0.8) +
    labs(
      x = NULL,
      y = "May–October precipitation (mm)",
      colour = NULL
    ) +
    theme_bw()
}

# ------------------------------------------------------------
# Extract grid cells within a domain
# ------------------------------------------------------------

extract_domain <- function(r, domain) {
  # Crop using cells whose centres fall within the lat/lon domain
  r_domain <- crop(r, domain, snap = "near")
  return(r_domain)
}

extract_land_domain <- function(r, land_polygon) {
  r_crop <- crop(r, land_polygon, snap = "near")
  r_mask <- mask(r_crop, land_polygon, touches = FALSE)
  return(r_mask)
}

# ------------------------------------------------------------
# Calculate area-weighted spatial mean
# ------------------------------------------------------------

area_weighted_mean <- function(r) {
  
  # Calculate area of each grid cell in km2
  areas <- cellSize(r[[1]], unit = "km")
  
  # Apply the same spatial weights to each time step
  weighted_sum <- global(r * areas, fun = "sum", na.rm = TRUE)[, 1]
  
  valid_area <- global((!is.na(r)) * areas, fun = "sum", na.rm = TRUE)[, 1]
  
  weighted_sum / valid_area
}