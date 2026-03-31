# load packages ----------------------------------------------------------------
library(rnaturalearth)   # world map for plotting
library(tidyverse)
library(terra)

#-------------------------------------------------------------------------------
### Load the env layers
#-------------------------------------------------------------------------------

### Load elevation variables ---------------------------------------------------
elevation <- terra::rast("./data_raw/ENV/elevation.nc")
names(elevation) <- paste(c("elevation"), c("min", "max", "range", "avg"), sep = "_")
elevation_kp <- elevation[["elevation_min"]]

### Load flow accumulation and stream length variables -------------------------
flow_acc <- terra::rast("./data_raw/ENV/flow.tif")

### Load sand --------------------------------------------------------
sand_avg <- terra::rast("./data_raw/ENV/sand.tif")

# load pH
pH_avg_kp <- terra::rast("./data_raw/ENV/pH.tif")

### Load Chelsa temp layers ----------------------------------------------------
annual_average <- terra::rast("./data_raw/chelsa/annual_average_t.tif")

# load max
max_warmest <- terra::rast("./data_raw/chelsa/max_warmest.tif")

# load min
min_coldest <- terra::rast("./data_raw/chelsa/min_coldest.tif")

# Load slope -------------------------------------------------------------------
slope <- terra::rast("./data_raw/ENV/slope_1KMmn_SRTM.tif")


# combine all env layers -------------------------------------------------------
env_layers <- list(elevation_kp, flow_acc, pH_avg_kp, sand_avg,
                   annual_average, max_warmest, min_coldest,
                   slope)

env_layers_SDM <- list(elevation_kp, flow_acc, pH_avg_kp, sand_avg,
                       max_warmest, min_coldest,
                       slope)


# name list elements
names(env_layers) <- c("elevation", "flow", "pH", "sand",
                       "average_annual_t", "max_temp_WM", "min_temp_CM",
                       "slope")

names(env_layers_SDM) <- c("elevation", "flow", "pH", "sand",
                        "max_temp_WM", "min_temp_CM",
                       "slope")

# Define new raster which others can be transformed to match -------------------
# params taken from smallest raster
blank_rast = terra::rast(xmin = -145,
                         xmax = 179.9999,
                         ymin = -56,
                         ymax = 60,
                         nrows = 13920,
                         ncols = 39000,
                         resolution = c(0.008333333, 0.008333333),
                         crs = crs(annual_average))

blank_rast_SDM = terra::rast(xmin = -145,
                         xmax = 179.9999,
                         ymin = -56,
                         ymax = 60,
                         nrows = 13920,
                         ncols = 39000,
                         resolution = c(0.008333333, 0.008333333),
                         crs = crs(max_warmest))


# reproject all to match -------------------------------------------------------

for (i in seq_along(env_layers)) {
  
  print(i)
  
  if(crs(env_layers[[i]]) != terra::crs(blank_rast)) {
    env_layers[[i]] <- terra::project(env_layers[[i]], terra::crs(blank_rast))
  }
  
  # resample earthEnv_kp to match origin of ch_bio layers
  if(any(terra::origin(env_layers[[i]]) != terra::origin(blank_rast))) {
    env_layers[[i]] <- terra::resample(env_layers[[i]], blank_rast, threads = T)
  }
  
  # mask bioclim/slope layers to match earthEnv (throw away cells outside of rivers)
  
  # update layers that need to be masked - temp mean, min, max, slope for you rose
  if (names(env_layers)[i] %in% c("average_annual_t", "max_temp_WM", "min_temp_CM", "slope")) {
    env_layers[[i]] <- terra::mask(env_layers[[i]], env_layers$elevation)
  }
}
env_layers_kp <- terra::rast(env_layers)

#check correlation
random_points <- spatSample(env_layers_kp, size = 10000, method="random",
                            exhaustive = TRUE, na.rm = TRUE)

# check correlation between variables ------------------------------------------
data.cor <- cor(random_points)
summary(data.cor)

# again for SDM
for (i in seq_along(env_layers_SDM)) {
  
  print(i)
  
  if(crs(env_layers_SDM[[i]]) != terra::crs(blank_rast_SDM)) {
    env_layers_SDM[[i]] <- terra::project(env_layers_SDM[[i]], terra::crs(blank_rast_SDM))
  }
  
  # resample earthEnv_kp to match origin of ch_bio layers
  if(any(terra::origin(env_layers_SDM[[i]]) != terra::origin(blank_rast_SDM))) {
    env_layers_SDM[[i]] <- terra::resample(env_layers_SDM[[i]], blank_rast_SDM, threads = T)
  }
  
# mask bioclim/slope layers to match earthEnv (throw away cells outside of rivers)
  
# update layers that need to be masked - temp mean, min, max, slope for you rose
  if (names(env_layers_SDM)[i] %in% c("max_temp_WM", "min_temp_CM", "slope")) {
    env_layers_SDM[[i]] <- terra::mask(env_layers_SDM[[i]], env_layers_SDM$elevation)
  }
}

env_layers_SDM_kp <- terra::rast(env_layers_SDM)

# tidy names - edit so names make sense
names(env_layers_kp) <- c("elevation", "flow", "pH", "sand",
                          "average_annual_t", "max_temp_WM", "min_temp_CM",
                          "slope")

names(env_layers_SDM_kp) <- c("elevation", "flow", "pH", "sand", "max_temp_wm", "min_temp_CM",
                           "slope")

terra::writeRaster(env_layers_kp, "./data_created/Env_layers/all_Env_layers.tif", overwrite = T)
terra::writeRaster(env_layers_SDM_kp, "./data_created/Env_layers/all_Env_layers_SDM.tif", overwrite = T)
