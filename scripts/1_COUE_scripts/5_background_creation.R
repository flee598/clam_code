# creating alternative background data -----------------------------------------
#load packages
library(tidyverse)
library(sf)
library(rnaturalearth)
library(dplyr)

sf_use_s2(FALSE)

# load data
clams <- read.csv("./data_raw/clam_data/GBIF_clams.csv")

# load ecoregion file for later use
ecoregion <- st_read("data_raw/hydrosheds/feow_hydrosheds.shp")

#alternative background 1 ------------------------------------------------------

# convert clam dataframe to a sf - only include the native points

native_clams <- filter(clams, native == "Y")
native_clams_sf <- st_as_sf(native_clams,
                            remove = FALSE)

#make a hull around the native points 
clam_hull <- native_clams %>%
  st_union() %>%
  st_convex_hull()

#visual check
ggplot() +
  coord_fixed() +
  borders("world", colour="gray50", fill="gray50") +
  geom_sf(data = clam_hull) +
  geom_point(data = native_clams,
             aes(lon, lat,
                 colour = native))

# add buffer 
buff_clam <- clam_hull %>%
  st_transform(crs = 32650) %>%
  st_buffer(units::as_units(200, 'kilometer')) %>%
  st_transform(crs = 4326)


ggplot() +
  coord_fixed() +
  borders("world", colour="gray50", fill="gray50") +
  geom_sf(data = buff_clam, fill = "red") +
  geom_sf(data = clam_hull, fill = "blue") +
  geom_point(data = native_clams,
             aes(lon, lat,
                 colour = native))

# save hull as a shape file
st_write(buff_clam, "./data_created/backgrounds/hull_background1.gpkg")

# create the second background (intersect of hull and ecoregions) --------------

#check ecoregion projecting to right crs

# define ecoregion CRS
st_crs(ecoregion) = 4326

ggplot() +
  coord_fixed() +
  borders("world", colour="gray50", fill="gray50") +
  geom_sf(data = ecoregion) +
  geom_sf(data = clam_hull, fill = "red")
  
# get id ofecoregions that overlap with hull
hull_intersect_ecoregion <- st_intersection(ecoregion, clam_hull)


# filter ecoregions
ecoregion_kp_1 <- ecoregion %>%
  filter(FEOW_ID %in% hull_intersect_ecoregion$FEOW_ID)

# visual check
ggplot() +
  coord_fixed() +
  geom_sf(data = ecoregion_kp_1, fill = "red")


# save interescting background
st_write(ecoregion_kp_1, "./data_created/background/hull_intersect_ecoregion.gpkg")

# create third background that is the continent of asia -------------------------

asia <- ne_countries(continent = "asia", scale = "medium", returnclass = "sf")
asia
ggplot() +
  geom_sf(data = asia) 

# save the asia background 
st_write(asia, "./data_created/backgrounds/asia.gpkg")
