# ==============================================================================
# Study area map
# ------------------------------------------------------------------------------
# Map of the study sites in Quebec, with:
#   - the bioclimatic domains (domains 3 to 6)
#   - the northern continuous limit of the sugar maple range
#   - the study sites and the PdB site
#   - an inset showing the location of the study area in eastern North America
#
# Inputs (shapefiles, in data/map/):
#   dom_bio/dom_bio.shp                    Quebec bioclimatic domains
#   quebec/quebec.shp                      Quebec boundary
#   ERS_northern_boundary.shp              northern boundary of the sugar maple range
# Outputs (in figures/):
#   map.png, map.pdf
# ==============================================================================

rm(list = ls())

library(tidyverse)
library(sf)         # spatial data
library(ggspatial)  # north arrow and scale bar
library(cowplot)    # ggdraw(), draw_plot() to place the inset


# ---- Settings ----------------------------------------------------------------

dir_map <- here::here("data")
dir_figures <- here::here("figures")
dir.create(dir_figures, showWarnings = FALSE, recursive = TRUE)

# Study sites (coordinates in WGS84)
study_sites <- data.frame(
  site      = c("MUS", "HED", "MON", "KEK", "KIP"),
  latitude  = c(49.932, 49.243, 48.460, 48.191, 46.740),
  longitude = c(-78.698, -78.311, -79.418, -79.112, -78.905)
) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

# PdB site (red triangle on the map)
pdb_site <- data.frame(
  site      = "PdB",
  latitude  = 46.032984,
  longitude = -73.184487
) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

# Bioclimatic domains: colours and labels (codes 1 to 6)
domain_colors <- c("#FB65FF", "#C2BF84", "#FFCD5A", "#81ED66", "#63CAE9", "#B3CCFF")
domain_codes  <- c("1", "2", "3", "4", "5", "6")
domain_labels <- c("Hickory -\nmaple", "Basswood -\nsugar maple",
                   "Yellow birch -\nsugar maple ", "Balsam fir -\nyellow birch",
                   "Balsam fir -\nwhite birch", "Spruce -\nmoss")


# ---- Load spatial data -------------------------------------------------------

# Only bioclimatic domains 3 to 6 are shown
bioclimatic_domains <- st_read(file.path(dir_map, "dom_bio", "dom_bio.shp")) %>%
  filter(DOM_BIO %in% c("3", "4", "5", "6"))

quebec_boundary    <- st_read(file.path(dir_map, "quebec", "quebec.shp"))
sugar_maple_limit  <- st_read(file.path(dir_map, "limite_ERS", "ERS_northern_boundary.shp"))

# World map (includes Canada and the United States)
world <- st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))

# Extent of the study sites (xmin, ymin, xmax, ymax), used to set the map limits
sites_bbox <- st_bbox(study_sites)
x_min <- unname(sites_bbox["xmin"])
y_min <- unname(sites_bbox["ymin"])
x_max <- unname(sites_bbox["xmax"])
y_max <- unname(sites_bbox["ymax"])


# ==============================================================================
# Main map
# ==============================================================================

main_map <- ggplot() +
  geom_sf(data = world) +
  geom_sf(data = bioclimatic_domains, aes(fill = DOM_BIO)) +
  geom_sf(data = sugar_maple_limit, aes(color = as.character(id)),
          fill = NA, linetype = "solid", linewidth = 3) +
  geom_sf(data = study_sites, size = 5, alpha = 1, shape = 15) +
  geom_sf(data = pdb_site, size = 5, alpha = 1, shape = 24, col = "red", fill = "red") +
  geom_sf_label(data = study_sites, aes(label = site), size = 5, nudge_x = 0.6) +
  geom_sf_label(data = pdb_site, aes(label = site), size = 5, nudge_x = 0.6, col = "red") +
  scale_fill_manual(values = domain_colors,
                    breaks = domain_codes,
                    labels = domain_labels) +
  scale_color_manual(values = "red",
                     breaks = "1",
                     labels = "Sugar maple northern\ncontinuous limit",
                     name = "") +
  labs(fill = "Bioclimatic domain") +
  coord_sf(xlim = c(x_min - 0.3, -72), ylim = c(46, y_max + 0.6), expand = TRUE) +
  theme(panel.background = element_rect(fill = "dodgerblue3"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.x     = element_blank(),
        axis.title.y     = element_blank(),
        axis.text        = element_text(size = 14),
        legend.text      = element_text(size = 14),
        legend.title     = element_text(size = 15),
        legend.position  = "bottom",
        legend.box       = "vertical") +
  guides(fill   = guide_legend(nrow = 2, byrow = TRUE, order = 1),
         colour = guide_legend(order = 2)) +
  annotation_north_arrow(location = "bl", which_north = "true",
                         pad_x = unit(0.05, "in"), pad_y = unit(0.15, "in"),
                         style = north_arrow_fancy_orienteering) +
  annotation_scale(location = "bl", width_hint = 0.35, height = unit(0.1, "cm"))


# ==============================================================================
# Inset: location of the study area
# ==============================================================================

inset_labels <- data.frame(
  lat     = c(54, 44),
  long    = c(-73, -73),
  country = c("Quebec", "USA")
)

inset_map <- ggplot(data = world) +
  geom_sf() +
  geom_sf(data = quebec_boundary) +
  geom_text(data = inset_labels, aes(x = long, y = lat, label = country), size = 4) +
  coord_sf(xlim = c(-82, -60), ylim = c(40, 60), expand = FALSE) +
  theme_void() +
  # Grey rectangle marking the extent of the main map
  annotate("rect",
           xmin = x_min - 0.3, xmax = x_max + 5,
           ymin = y_min - 0.1, ymax = y_max + 0.6,
           alpha = 0.6, fill = "grey50", color = "black", linewidth = 0.5) +
  theme(panel.background = element_rect(fill = "dodgerblue3"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border     = element_rect(color = "black", fill = NA, linewidth = 1))


# ==============================================================================
# Combine and save
# ==============================================================================

final_map <- ggdraw() +
  draw_plot(main_map) +
  draw_plot(inset_map, x = 0.588, y = 0.68, width = 0.42, height = 0.3)

ggsave(plot = final_map, filename = file.path(dir_figures, "map.png"),
       width = 7, height = 7, units = "in", dpi = 100)

ggsave(plot = final_map, filename = file.path(dir_figures, "map.pdf"),
       width = 7, height = 7, units = "in")
