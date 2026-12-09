### BFR sample map creation ###

library(ggplot2)
library(ggspatial)
library(ggrepel)
library(tidyverse)
library(rnaturalearth)
library(rnaturalearthdata)
library(sf)

# load mapdata
mapdata <- ne_states(country = c("canada", "united states of america", "mexico"), returnclass = "sf")

# load sample data
locations <- read_tsv("C:/Users/jason/OneDrive/Documents/ucsc/projects/landscape_genomics/kelp_perch/manuscript_pop_gen/table_1_collection_sites.tsv", col_names = TRUE) %>% 
  slice(-3)

#convert to simple feature (sf)
projcrs <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"
locations_sf <- st_as_sf(x = locations, 
                         coords = c("Longitude", "Latitude"), 
                         crs = projcrs)

plot <- ggplot() + 
  geom_sf(data = mapdata) + 
  #geom_sf_text(data = locations_sf, aes(label = `Site code`), size = 3, nudge_x = -3) + 
  geom_text_repel(data = locations_sf, aes(label = `Site code`,
                  geometry = geometry),
                  stat = "sf_coordinates",
                  min.segment.length = 0,
                  size = 2.5, 
                  #fontface = "bold",
                  nudge_x = -3.5,
                  direction = "y") + 
  geom_sf(data = locations_sf, shape = 21, fill = "gold", color = "black", size = 2) +
  coord_sf(xlim = c(-140, -116), ylim = c(32, 59), expand = FALSE) + 
  #annotation_scale(location = "bl", width_hint = 0.5) +
  annotation_north_arrow(location = "bl", which_north = "true", 
                         pad_x = unit(0.1, "in"), pad_y = unit(0.02, "in"), 
                         style = north_arrow_fancy_orienteering) +
  xlab("") + 
  ylab("") +
  theme_bw()

plot

ggsave(filename = "C:/Users/jason/OneDrive/Documents/ucsc/projects/landscape_genomics/kelp_perch/manuscript_pop_gen/figure_1_sampling_locations.pdf", plot, scale = 2)


# plot with transparent background
plot_trans <- ggplot() + 
  geom_sf(data = mapdata) + 
  #geom_sf_text(data = locations_sf, aes(label = `Site code`), size = 3, nudge_x = -3) + 
  geom_text_repel(data = locations_sf, aes(label = `Site code`,
                                           geometry = geometry),
                  stat = "sf_coordinates",
                  min.segment.length = 0,
                  size = 2.5, 
                  #fontface = "bold",
                  nudge_x = -3.5,
                  direction = "y") + 
  geom_sf(data = locations_sf, shape = 21, fill = "gold", color = "black", size = 2) +
  coord_sf(xlim = c(-140, -116), ylim = c(32, 59), expand = FALSE) + 
  xlab("") + 
  ylab("") +
  theme_bw() +
  theme(
      panel.background = element_rect(fill='transparent'), #transparent panel bg
      plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
      panel.grid.major = element_blank(), #remove major gridlines
      panel.grid.minor = element_blank(), #remove minor gridlines
    )

plot_trans

ggsave(filename = "C:/Users/jason/OneDrive/Documents/ucsc/projects/landscape_genomics/kelp_perch/manuscript_pop_gen/figure_1_sampling_locations_transparent.png", plot_trans, scale = 2, bg = 'transparent')

## California ONLY ##

# load mapdata
mapdata_ca <- ne_states(country = c("united states of america", "mexico"), returnclass = "sf")

# load sample data
locations_ca <- read_tsv("C:/Users/jason/OneDrive/Documents/ucsc/projects/landscape_genomics/kelp_perch/manuscript_pop_gen/table_1_collection_sites.tsv", col_names = TRUE) %>% 
  slice(6:14)

#convert to simple feature (sf)
projcrs <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"
locations_sf_ca <- st_as_sf(x = locations_ca, 
                         coords = c("Longitude", "Latitude"), 
                         crs = projcrs)



ggplot() + 
  geom_sf(data = mapdata_ca) + 
  #geom_sf_text(data = locations_sf, aes(label = `Site code`), size = 3, nudge_x = -3) + 
  geom_text_repel(data = locations_sf_ca, aes(label = `Site code`,
                                           geometry = geometry),
                  stat = "sf_coordinates",
                  min.segment.length = 0,
                  size = 2.5, 
                  #fontface = "bold",
                  nudge_x = -1,
                  nudge_y = -0.25,
                  direction = "y") + 
  geom_sf(data = locations_sf_ca, shape = 21, fill = "gold", color = "black", size = 2) +
  coord_sf(xlim = c(-126, -116), ylim = c(32, 42), expand = FALSE) + 
  #annotation_scale(location = "bl", width_hint = 0.5) +
  annotation_north_arrow(location = "bl", which_north = "true", 
                         pad_x = unit(0.1, "in"), pad_y = unit(0.02, "in"), 
                         style = north_arrow_fancy_orienteering) +
  xlab("") + 
  ylab("") +
  theme_bw()

ggsave(filename = "C:/Users/jason/OneDrive/Documents/ucsc/projects/landscape_genomics/kelp_perch/manuscript_pop_gen/figure_1_sampling_locations_ca.pdf", scale = 2)
