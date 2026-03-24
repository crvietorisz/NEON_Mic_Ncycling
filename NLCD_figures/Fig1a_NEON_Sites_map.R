# This is the code to create Figure 1a - map of NEON sites by NLCD (vegetation) class
#############################################################################################################################

library(dplyr)
library(tidyverse)
library(ggplot2)
library(scatterpie)
library(maps)
library(mapdata)

setwd("NEON_Mic_Ncycling/")

# read in data
fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)
# select only rows that have microbial and N cycling data
fulldat_mic <- subset(fulldat, (! is.na(fulldat$ectomycorrhizal) | ! is.na(fulldat$copiotroph)) & ! is.na(fulldat$netNitugPerGramPerDay))

ecosys <- fulldat_mic[c("siteID", "plotID", "domainID", "nlcdClass", "lat", "lon")]
ecosys <- unique(ecosys)

# summarize nlcd class by site
nlcd_by_site <- ecosys %>%
  group_by(siteID, nlcdClass) %>%
  summarise(count = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = nlcdClass,
    values_from = count,
    values_fill = 0
  )

# add coordinates
coord <- ecosys[c("siteID", "lat", "lon")]
coord_uniq <- coord %>% # get only one coordinate per site
  group_by(siteID) %>%
  slice(1) %>%
  ungroup()

map_df_nlcd <- merge(nlcd_by_site, coord_uniq, by = "siteID")
# edit locations of SJER and LENO sites so pie charts are not overlapping
map_df_nlcd_edit <- read.csv("NLCD_figures/map_df_nlcd_edited.csv", row.names=1)

# get world map outline
map_layer <- map_data("world")

# map the sites by NLCD class
nlcd.ord <- c("mixedForest", "deciduousForest", "evergreenForest","shrubScrub","dwarfScrub","grasslandHerbaceous","pastureHay","sedgeHerbaceous","woodyWetlands","cultivatedCrops")
nlcd.col.ord <- c("darkgreen", "green3", "palegreen", "purple3", "mediumorchid2", "#dc6601", "orange", "#f5c77e", "dodgerblue2", "gray")
map <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x=lon, y=lat), data=map_df_nlcd_edit, cols=nlcd.ord, pie_scale=1.5) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = nlcd.col.ord) +
  theme_minimal()
map



