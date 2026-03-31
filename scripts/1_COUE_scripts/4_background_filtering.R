
# select any background areas in native and invaded range. 
# background defied as any catchment containing a corbicula record. 

# load packages
library(rnaturalearth)
library(tidyverse)
library(terra)
library(sf)


# setting required to deal with sf error 
sf_use_s2(FALSE)

# load hydrobasin data ---------------------------------------------------------

# list all shapefiles  in Hydrobasins sub folders

basin_fl <- list.files("./data_raw/hydrobasins/",
                       pattern = "\\.shp$",
                       full.names = T,
                       recursive = T)

# sort file names
basin_list <- gtools::mixedsort(basin_fl)

# load all shape files
basin_sf <- map(basin_fl, st_read)

# get shapefile regions
db_region <- word(basin_fl, start = 3, sep="_")

# add region as a column to all the dataframes in the list
for (i in seq_along((db_region))) {
  basin_sf[[i]]$region <- db_region[i]
}

# combine all (1-12) layers into one sf df
read_basins <-  bind_rows(basin_sf, .id = "level")


# get just level 12 polygons
level_12s <- basin_sf[c(12, 24, 36, 48, 60, 72, 84)]

small_basins <-  bind_rows(level_12s, .id = "level")

# load in corbicula points -----------------------------------------------------

#load .rds
clam_df <- read.csv("./data_created/clam_data/thinned_occ.csv")

# identify main hydrobasin for each point --------------------------------------
clam_coord_df <- clam_df |>
  select(gbifID, lon, lat, native)

# convert points dataframe and sf dataframe 
clam_coord_sf <- st_as_sf(clam_coord_df,
                             coords = c("lon", "lat"),
                             crs = 4326)

# add basin ID codes to the point dataframe
basin_all_levs <- suppressWarnings(suppressMessages(st_intersection(clam_coord_sf,
                                                                    read_basins))) |>
  mutate(level = as.integer(level))

# select the points which are in single catchment polygons (non coastal catchments)
#(coastal catchments contain multiple small un linked rivers)
# select largest polygon (grab entire catchment the point is located in)

sea_draining_catch_pts <- basin_all_levs |>
  dplyr::filter(COAST == 0) |> #drops the coastal catchments
  dplyr::group_by(gbifID) |>
  dplyr::filter(level == min(level))

# pull out the ID for the hydrobasins
HYBAS_ID_v <- unique(sea_draining_catch_pts$HYBAS_ID) 

#now get polygons for the remaining coastal sites that don't have their own 
# small coastal tributaries ----------------------------------------------------

# find which points DONT have a catchment because they are from a small coastal 
#tributaries
coast_reach <- suppressMessages(suppressWarnings(clam_coord_sf |>
                                                  filter(!gbifID %in% sea_draining_catch_pts$gbifID) |>
                                                  st_intersection(small_basins) |>
                                                  pull(HYBAS_ID))) |>
  unique()
 
# pull all the coastal + sea draining catchments  
all_clam_poly_point <- read_basins |>
  filter(HYBAS_ID %in% c(coast_reach, HYBAS_ID_v))  

#add native and invaded column to polys ----------------------------------------
all_clam_poly_point <- suppressMessages(st_join(all_clam_poly_point, clam_coord_sf))

#remove duplicate catchment polygons 
all_clam_polys_final <- all_clam_poly_point |>
  group_by(HYBAS_ID) |>
  slice(1) |>
  dplyr::select(-PFAF_ID, -SORT)

print(all_clam_polys_final)

#visual check
# plot
ggplot() +
  borders("world") +
  geom_sf(data = all_clam_polys_final, fill = "red", colour = "black") #+
  #geom_sf(data = clam_coord_sf, colour = "blue")

world <- ne_countries(continent = "europe", scale = "medium", returnclass = "sf")

ggplot() +
  geom_sf(data = world)

# save catchment polygons that contain at least one observation
st_write(all_clam_polys_final, "./data_created/hydrobasins/hydrobasins_filtered.gpkg")


