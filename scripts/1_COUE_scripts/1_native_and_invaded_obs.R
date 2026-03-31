#
# load packages ----------------------------------------------------------------
library(tidyverse)
library(sf)
library(dplyr)

# load data --------------------------------------------------------------------
clams <- read.csv("./data_raw/clam_data/GBIF_clams.csv")

asia_poly <- read_sf("./data_created/backgrounds/asia.gpkg")
hull_poly <- read_sf("./data_created/backgrounds/hull_background1.gpkg")
ecoregions_poly <- read_sf("./data_created/backgrounds/hull_intersect_ecoregion.gpkg")

# visual check
wm <- borders("world", colour="#bfc4bb", fill="#bfc4bb")

ggplot() +
  coord_fixed() +
  wm +
  geom_sf(data = native_poly)+
  geom_point(data = clams,
             aes(x = decimalLongitude,
                 y = decimalLatitude),
             size = 0.75) +
  theme_bw()

# reclass the clams obs --------------------------------------------------------

reclass_obs <- st_as_sf(clams,
                        coords = c("decimalLongitude", "decimalLatitude"),
                        crs = 4326)

class(reclass_obs)

reclass_obs <- reclass_obs %>%
  select(gbifID, countryCode, occurrenceStatus, day, month, year)


# turn off spherical geometry
sf_use_s2(FALSE)

#extract native and invaded points ---------------------------------------------

# add asia 
zz <- st_intersects(reclass_obs, asia_poly, sparse = F)

reclass_obs$native_asia <- apply(zz, 1, function(x){
  any(x)
})

# add hull 
zz <- st_intersects(reclass_obs, hull_poly, sparse = F)

reclass_obs$native_hull <- apply(zz, 1, function(x){
  any(x)
})

# add ecoregion
zz <- st_intersects(reclass_obs, ecoregions_poly, sparse = F)

reclass_obs$native_ecoregion <- apply(zz, 1, function(x){
  any(x)
})

reclass_obs <- reclass_obs %>%
  dplyr::mutate(lon = sf::st_coordinates(.)[,1],
                lat = sf::st_coordinates(.)[,2])

ggplot() +
  coord_fixed() +
  wm +
  geom_sf(data = ecoregions_poly)+
  geom_point(data = reclass_obs,
             aes(x = lon,
                 y = lat,
                 colour = native_ecoregion),
             size = 0.75) +
  theme_bw()

# save final observations 
write_rds(reclass_obs, "./data_created/clam_data/cleaned_occ.rds")


# -------------------------------------------------------------------------- end







