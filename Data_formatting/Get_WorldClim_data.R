# This is the code to download WorldClim data for NEON sampling plots
#############################################################################################################################

library(geodata)
library(terra)
library(tidyverse)

# Specify coordinates as a data frame
coords_full <- read.csv("plot_coordinates.csv", row.names=1)
coords_unique <- unique(coords_full)
coords <- coords_unique %>%
  rename(lat = "decimalLatitude",
         lon = "decimalLongitude") %>% # columns have to be named lon and lat in this order
  relocate(lon, lat)

# Download WorldClim bioclimatic variables at 10 min resolution
wc <- worldclim_global(var = "bio", res = 10, path = tempdir())

# Convert coordinates to SpatVector
points <- vect(coords, geom = c("lon", "lat"), crs = "EPSG:4326")

# Extract bioclimatic variables at coordinates
vals <- terra::extract(wc, points)

# Get climate variables: https://www.worldclim.org/data/bioclim.html
climdat <- data.frame(
  lon = coords$lon,
  lat = coords$lat,
  plotID = coords$plotID,
  MAT = vals$wc2.1_10m_bio_1,
  diurnal_range = vals$wc2.1_10m_bio_2,
  temp_ann_range = vals$wc2.1_10m_bio_7,
  MAP = vals$wc2.1_10m_bio_12
)

# Save dataframe
write.csv(climdat, "NEON_WorldClim_data.csv")

