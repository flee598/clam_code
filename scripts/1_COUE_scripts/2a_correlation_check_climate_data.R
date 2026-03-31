#
#
# load packages ----------------------------------------------------------------
install.packages("terra")
install.packages("raster")

library(sf)
library(terra)
library(tidyverse)
library(dplyr)
library(ggplot2)

# load all the EarthENV layers -------------------------------------------------

slope <- rast("data/Earth_ENV/1_slope.tif")
annual_temp <- rast("data/Earth_ENV/1_annual.tif")
substrate <- rast("data/Earth_ENV/1_sand.tif")
elevation <- rast("data/Earth_ENV/1_elevation.tif")
catch_cells <- rast("data/Earth_ENV/1_catchment.tif")
pH <- rast("data/Earth_ENV/1_pH.tif")
min_temp_cm <- rast("data/Earth_ENV/1_min.tif")
max_temp_wm <- rast("data/Earth_ENV/1_max.tif")

# stack rasters 
all_clim <- c(slope, annual_temp, substrate, elevation, catch_cells, pH, 
              min_temp_cm, max_temp_wm)

# save as stacked TIF for niche metrics
writeRaster(all_clim, "data/Earth_ENV/final_ENV_data/all_clim_stacked.tif")

 # sample random points ---------------------------------------------------------
random_points <- spatSample(all_clim, size = 10000, method="random",
                           exhaustive = TRUE, na.rm = TRUE)

# check correlation between variables ------------------------------------------
data.cor <- cor(random_points)
summary(data.cor)

# remove annual average temp (restack).

final_clim <- c(slope, substrate, elevation, catch_cells, pH, min_temp_cm, 
                max_temp_wm)

#save stack as a single object

writeRaster(final_clim, "data/Earth_ENV/final_ENV_data/final.tif")





