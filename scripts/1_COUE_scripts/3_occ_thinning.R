
# some fish location points fall on NA raster cells. We want to move them onto
# the nearest non-NA raster cell, but only if the distance between the point
# and cell is less than 1km (resolution of raster).

# next, we also want to thin points so there is only 1 point per raster cell.

# load packages ----------------------------------------------------------------
library(tidyverse)
library(terra)
library(sf)
library(RANN)          # quickly find nearest neighbour point
library(spatialrisk)   # quick Haversine distance calculation
library(rnaturalearth)

# load a raster layer ----------------------------------------------------------
# load stack
earth_env <- terra::rast("./data_created/Env_layers/all_Env_layers.tif")

# pull single layer
earth_env <- earth_env[[1]]

# make sure projection matches points
earth_env <- terra::project(earth_env, "epsg:4326")

plot(earth_env)


# load cleaned catfish occurrence records --------------------------------------
clam_df <- read_rds("./data_created/clam_data/cleaned_occ.rds")

clam_df <- st_drop_geometry(clam_df)

clam_df <- clam_df %>%
  select(gbifID, lon, lat, native_asia, native_hull, native_ecoregion)


# find which points are sitting in NA raster cells -----------------------------

# pull raster values for all points
rasvals <- terra::extract(earth_env, clam_df[c("lon", "lat")], xy = TRUE)

#  find which values are NA
missing <- is.na(rasvals)[,2]


# subset relvant points
coord.miss <- clam_df[missing,]


# get lat/long columns
separated_coord <- coord.miss[c("lon", "lat")]

# Get non-NA raster cells ------------------------------------------------------

# get the non-na raster cell coords and values - possible places to move points to
# note this is slow, so I have saved the result for quick loading i the future.

cells.notNA <- terra::as.data.frame(earth_env, xy = T)
saveRDS(cells.notNA, file = "./data_created/Env_layers/ENV_no_na.rds")

cells.notNA <- readRDS("./data_created/Env_layers/ENV_no_na.rds")

# find nearest non-na cell to points -------------------------------------------
neighbours <- RANN::nn2(data = cells.notNA[,-3],
                        query = separated_coord,
                        k = 1,
                        treetype = "kd")

# get the coords of the nearest raster cell for each point on a NA cell
nearest_cell_coord <- cells.notNA[neighbours$nn.idx,-3]



# calculate Haversine distance between points (because we are using WGS 84, ----
# a geographic coordinate system, rathr than projected coordinate system)
nearest_cell_coord$dist_m <- spatialrisk::haversine(separated_coord$lat,
                                                    separated_coord$lon,
                                                    nearest_cell_coord$y,
                                                    nearest_cell_coord$x)

# convert m to km
nearest_cell_coord$dist_km <- nearest_cell_coord$dist_m/1000

# tidy results -----------------------------------------------------------------

# rename dfs
names(nearest_cell_coord)[1:2] <- c("lon_new", "lat_new")
names(separated_coord) <- c("lon", "lat")

# combine old and new coords
old_and_new_df <- cbind(separated_coord, nearest_cell_coord)

# remove duplicate rows
old_and_new_df <- old_and_new_df %>%
  distinct(.keep_all = T)

clam_new_coord_df <- clam_df |>
  select(gbifID, lat, lon) |>
  left_join(old_and_new_df, keep = F)


# convert NA dists (points not moved) to 0
clam_new_coord_df$dist_km[is.na(clam_new_coord_df$dist_km)] <- 0

# combine OG and new lat/longs

# longitude
clam_new_coord_df$lon_new[is.na(clam_new_coord_df$lon_new)] <-
  clam_new_coord_df$lon[is.na(clam_new_coord_df$lon_new)]

# latitude
clam_new_coord_df$lat_new[is.na(clam_new_coord_df$lat_new)] <-
  clam_new_coord_df$lat[is.na(clam_new_coord_df$lat_new)]


# drop unneeded cols
clam_moved_df <- clam_new_coord_df %>%
  dplyr::select(gbifID, lon_new, lat_new, dist_km) |>
  rename("lon" = "lon_new",
         "lat" = "lat_new")

# drop points that were moved more than 1 km
clam_moved_1km_df <- clam_moved_df |>
  filter(dist_km < 1.5)

# drop original lat/lon in anticipation of new ones
clam_df <- clam_df |>
  select(-lat, -lon)


clam__final_df <- left_join(clam_moved_1km_df, clam_df)

# thin points to match resolution of raster (1 km) -----------------------------

# thin points so there is 1/raster cell
thinned_clam <- dismo::gridSample(clam__final_df[c("lon", "lat")],
                                  earth_env,
                                  n = 1)


clam__final_df <- clam__final_df |>
  filter(lon %in% thinned_clam$lon) %>%
  filter(lat %in% thinned_clam$lat)

class(clam__final_df)


write.csv(clam__final_df, "./data_created/clam_data/thinned_occ.csv")
clam_df <- read.csv("./data_created/clam_data/thinned_occ.csv")

# Visual check -----------------------------------------------------------------
# create and save figure.

wm <- ne_countries()

wm_occurrences <- ggplot() +
  coord_fixed() +
  geom_sf(data = wm) +
  geom_point(data = clam_df,
             aes(x = lon,
                 y = lat,
                 colour = native_asia),
             size = 0.5) +
  scale_colour_manual(values = c("#d83379", "#019271"),
                      labels = c("Invasive", "Native")) +
  labs(x = "",
       y = "",
       colour = "Species status") +
  theme_bw() +
  theme(legend.position = "bottom",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

wm_occurrences

ggsave(plot = wm_occurrences,
       file = "./figures/invasive_native_occ.jpeg",
       width = 15, height = 10, units = "cm")

ggsave(plot = wm_occurrences,
       file = "./figures/invasive_native_occ.tiff",
       width = 15, height = 10, units = "cm")










