# INSTALL PACKAGES -------------------------------------------------------------
library(tidyverse)
library(sf)
library(ecospat)
library(ggplot2)
library(dbplyr)

# LOAD DATA --------------------------------------------------------------------

obs_df <- read.csv("data/species_occurrence/cleaned_occurrence.csv")

nat_shp <- st_read("data/native_polygon/200_buffer_1.shp")

# VISUAL CHECK
ggplot() +
  coord_fixed() +
  borders("world", colour="gray50", fill="gray50") +
  geom_point( 
    data = obs_df, 
    aes(decimalLongitude, decimalLatitude ), 
    alpha = 1 
  )

# MANIPULATE SHAPE FILE TO EXTRACT NATIVE AND INVASIVE POINTS ------------------
sf_use_s2(FALSE)

reclass_obs <- st_as_sf(obs_df,
                        coords = c("decimalLongitude", "decimalLatitude"),
                        crs = 4326)

native_obs <- st_intersection(reclass_obs, nat_shp)


inv_rng <- setdiff(reclass_obs$gbifID, native_obs$gbifID)

invasive_obs <- reclass_obs %>%
  filter(gbifID %in% inv_rng)

# add missing columns 
invasive_obs$native <- "N"
invasive_obs$id <- NA
colnames(native_obs)
colnames(invasive_obs)

all_obs <- rbind(invasive_obs, native_obs) %>%
  select(!starts_with("."))

all_obs <- all_obs %>%
  select(-id)

# extract coordinates from the sf geometry 
final_obs <- all_obs %>%
  dplyr::mutate(lon = sf::st_coordinates(.)[,1],
                lat = sf::st_coordinates(.)[,2])

# visual check
ggplot() +
  coord_fixed() +
  borders("world", colour="gray50", fill="gray50") +
  geom_point( 
    data = final_obs, 
    aes(lon, lat,
        colour = native), 
    alpha = 1,
  )


write_rds(final_obs, "./data/species_occurrence/GBIF_clams_wbuffer.rds")






