# ============================================================
# CMIP6 Monsoon Precipitation: Spatial Scale and Observational 
#                      Product Dependence
# 02a_domain_map.R
#
# Hannah Lacey
# Advisor: Dr. Ryan Sriver
# ATMS596
# University of Illinois Urbana-Champaign
# December 2026
# ============================================================

source("C:/Users/hanna/Documents/CMIP6_Monsoon/scripts/01_setup.R")

domain_map_colours <- c(
  "City of Ayutthaya" = "darkorange3",
  "Chao Phraya River Basin" = "blue3",
  "Thailand" = "red3",
  "Mainland Southeast Asia" = "black"
)

map_ayutthaya <- ayutthaya_sf %>%
  mutate(domain = "City of Ayutthaya")

map_basin <- chao_phraya_sf %>%
  mutate(domain = "Chao Phraya River Basin")

map_thailand <- thailand_sf %>%
  mutate(domain = "Thailand")

map_msea <- land_msea_sf %>%
  mutate(domain = "Mainland Southeast Asia")

world_plot <- world_sf %>%
  st_crop(
    xmin = 90,
    xmax = 111,
    ymin = 4,
    ymax = 28
  )

domain_map <- ggplot() +
  geom_sf(
    data = world_plot,
    fill = "grey98",
    colour = "grey82",
    linewidth = 0.25
  ) +
  geom_sf(
    data = map_msea,
    aes(colour = domain),
    fill = NA,
    linewidth = 0.9,
    key_glyph = "path"
  ) +
  geom_sf(
    data = map_thailand,
    aes(colour = domain),
    fill = NA,
    linewidth = 1.0,
    key_glyph = "path"
  ) +
  geom_sf(
    data = map_basin,
    aes(colour = domain),
    fill = NA,
    linewidth = 1.0,
    key_glyph = "path"
  ) +
  geom_sf(
    data = map_ayutthaya,
    aes(colour = domain),
    fill = "darkorange3",
    linewidth = 1.2,
    key_glyph = "path"
  ) +
  scale_colour_manual(
    values = domain_map_colours,
    breaks = c(
      "City of Ayutthaya",
      "Chao Phraya River Basin",
      "Thailand",
      "Mainland Southeast Asia"
    ),
    name = NULL
  ) +
  coord_sf(
    xlim = c(90, 111),
    ylim = c(4, 28),
    expand = FALSE
  ) +
  labs(
    title = "Nested study domains across mainland Southeast Asia",
    x = "Longitude",
    y = "Latitude"
  ) +
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.key = element_blank(),
    legend.background = element_blank()
  )

print(domain_map)

ggsave(
  file.path(figures_dir, "analysis_domains_map.png"),
  domain_map,
  width = 8,
  height = 7,
  dpi = 300
)
