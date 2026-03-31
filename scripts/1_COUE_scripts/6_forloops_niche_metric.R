library(rnaturalearth)
library(tidyverse)
library(terra)
library(sf)
library(ecospat)

# Map --------------------------------------------------------------------------
# get map
world <- ne_countries(scale = "medium", returnclass = "sf")

#load background shapes --------------------------------------------------------

# load hull with buffer
buffer_hull_sf <- st_read("./data_created/backgrounds/hull_background1.gpkg")

# load the intersecting ecoregions background
ecoregion_sf <- st_read("./data_created/backgrounds/hull_intersect_ecoregion.gpkg")

# load asia background
asia_sf <- st_read("./data_created/backgrounds/asia.gpkg")

# background polygons - polygons of catchments with "native" column
bg_poly <- st_read("./data_created/hydrobasins/hydrobasins_filtered.gpkg")

# drop native backgrounds 
bg_poly <- bg_poly %>%
 filter(native == "N") %>%
 select(native)

# project to wgs 84 - should be already but make sure it lines up with other layers
buffer_hull_sf <- sf::st_transform(buffer_hull_sf, 4326)

ecoregion_sf <- sf::st_transform(ecoregion_sf, 4326)

asia_sf <- sf::st_transform(asia_sf, 4326)

# add native column
buffer_hull_sf$native <- "Y"
ecoregion_sf$native <- "Y"
asia_sf$native <- "Y"

# drop all columns except native and add invaded  polys
buffer_hull_sf <- buffer_hull_sf %>%
  select(native) %>%
  rbind(bg_poly)

ecoregion_sf <- ecoregion_sf %>%
  select(native) %>%
  rbind(bg_poly)

asia_sf <- asia_sf %>%
  select(native) %>%
  rbind(bg_poly)

# store 3x backgrounds in a list
backgrounds_sf_ls <- list(buffer = buffer_hull_sf,
                          ecoregion = ecoregion_sf,
                          asia = asia_sf)


# Load environmental data ------------------------------------------------------
# 
# # env data - spatRast stack
# earth_env <- terra::rast( "./data_created/Env_layers/all_Env_layers.tif")
# 
# # project to wgs 84 - should be already but make sure it lines up with other layers
# earth_env <- terra::project(earth_env, "epsg:4326")
# 
# # save projected data to save time in future 
# writeRaster(earth_env , "./data_created/Env_layers/all_Env_layers_projected.tif")

# load in projected env data
final_earth_env <- terra::rast("./data_created/Env_layers/all_Env_layers_projected.tif")

# load and alter occurrence data -----------------------------------------------

# clam occurrences - dataframe
clam_occ <- read.csv("./data_created/clam_data/thinned_occ.csv")

# only need lat/long columns
clam_pnts <- clam_occ %>%
  select(lon, lat)

# extract env values at clam locations ----------------------------------------

# extract data
clam_env <- cbind(clam_pnts,
                  native_asia = clam_occ$native_asia,
                  native_hull = clam_occ$native_hull,
                  native_ecoregion = clam_occ$native_ecoregion,
                  terra::extract(final_earth_env, clam_pnts))

# drop any rows containing NAs - shouldn't be any, or very few
clam_env <- clam_env[complete.cases(data.frame(clam_env)), ]

# drop ID col
clam_env <- clam_env %>%
  select(-ID)


# START BACKGROUND REGION LOOP HERE --------------------------------------------

# somewhere to store loop results - PCA
pca_loop_out <- vector(mode = "list", length = length(backgrounds_sf_ls))

# somewhere to store loop results - COUE metrics
COUE_loop_out <- vector(mode = "list", length = length(backgrounds_sf_ls))

bgs <- c("native_hull", "native_ecoregion", "native_asia")


for (i in seq_along(backgrounds_sf_ls)) {
  
print(i)
  
  # filter native points 
  
  # split into native and invaded datasets
  clam_env_native <- clam_env %>%
    filter(!!as.symbol(bgs[i]) == TRUE)
  
  clam_env_invaded <- clam_env %>%
    filter(!!as.symbol(bgs[i]) != TRUE)
  
  # extract env values at background locations -----------------------------------
  
  # split catchment polygons into native and invaded
  bg_poly_native <- backgrounds_sf_ls[[i]] %>%
    filter(native == "Y")
  
  bg_poly_invaded <- backgrounds_sf_ls[[i]] %>%
    filter(native != "Y")
  
  
  # crop env layers with native and invaded polygons
  bg_env_native <- terra::crop(final_earth_env, bg_poly_native, mask = T)
  
  # crop env layers with native polygons
  bg_env_invaded <- terra::crop(final_earth_env, bg_poly_invaded, mask = T)
  
  # visual check
  plot(bg_env_invaded[[1]])
  plot(bg_env_native[[1]])
  
  # random sample of 10k points from native and invaded ranges
  bg_env_native_smpl <- terra::spatSample(bg_env_native,
                                          size = 1e4,
                                          na.rm = TRUE,
                                          replace = FALSE,
                                          xy = TRUE,
                                          exhaustive = TRUE)
  
  # exhaustive = T needed because there are many NA (empty) cells - takes ~5 min
  bg_env_invaded_smpl <- terra::spatSample(bg_env_invaded,
                                           size = 1e4,
                                           na.rm = TRUE,
                                           replace = FALSE,
                                           xy = TRUE,
                                           exhaustive = TRUE)
  
  
  ########## combine native and invaded for global environmental background
  bg_env_global_df <- rbind(bg_env_invaded_smpl, bg_env_native_smpl)
  
  # PCA of environmental data ----------------------------------------------------
  
  # run PCA - remove lat/long columns
  pca.clim <- ade4::dudi.pca(bg_env_global_df[,3:10],
                             center = TRUE,
                             scale = TRUE,
                             scannf = FALSE,
                             nf = 2)
  
  # pull scores
  global.scores <- pca.clim$li
  
  # pull native occurrence scores
  nativeLS.scores <- ade4::suprow(pca.clim,
                                  clam_env_native[, 6:13])$li
  
  # pull invaded occurrence scores
  invasiveLS.scores <- ade4::suprow(pca.clim,
                                    clam_env_invaded[, 6:13])$li
  
  
  # pull native background scores
  nativeEnv.scores <- ade4::suprow(pca.clim, bg_env_native_smpl[,3:10])$li
  
  # pull invaded background scores
  invasiveEnv.scores <- ade4::suprow(pca.clim, bg_env_invaded_smpl[,3:10])$li
  
  
  # Create combinations of th.env and th.sp to loop over ----------------------
  
  th.sp <- seq(from = 0, to = 0.25, by = 0.05)
  th.env <- seq(from = 0, to = 0.25, by = 0.05)
  th_env_sp <- expand.grid(th.sp = th.sp, th.env = th.env)
  
  
  # somewhere to save results 
  coue_j_loop_out <- data.frame(matrix(NA, ncol = 4, nrow = nrow(th_env_sp)))
  colnames(coue_j_loop_out) <- c("sch_d", "expansion", "stability", "unfilling") 
  coue_j_loop_out <- cbind(th_env_sp, coue_j_loop_out)

  
  for(j in seq_len(nrow(th_env_sp))) {
    
    # COUE setup ------------------------------------------------------------------
    
    # calculate the Occurrence Density Grid for both native and invasive species
    nativeGrid <- ecospat.grid.clim.dyn(global.scores,
                                        nativeEnv.scores,
                                        nativeLS.scores,
                                        th.sp = th_env_sp$th.sp[j],
                                        th.env = th_env_sp$th.env[j],
                                        R = 100)
    
    invasiveGrid <- ecospat.grid.clim.dyn(global.scores,
                                          invasiveEnv.scores,
                                          invasiveLS.scores,
                                          th.sp = th_env_sp$th.sp[j],
                                          th.env = th_env_sp$th.env[j],
                                          R = 100)
    
    
    # COUE metrics
    coue_mets <- ecospat.niche.dyn.index(nativeGrid,
                            invasiveGrid,
                            intersection = 0.1)$dynamic.index.w
    
    
    # calculate niche overlap
    sch_d <- ecospat.niche.overlap(nativeGrid, invasiveGrid, cor = TRUE)$D
    
    coue_j_loop_out[j,3] <- sch_d
    coue_j_loop_out[j,4] <- coue_mets[1]
    coue_j_loop_out[j,5] <- coue_mets[2]
    coue_j_loop_out[j,6] <- coue_mets[3]
    
  }
  

  # save output ----------------------------------------------------------------
  
  # coue metrics
  COUE_loop_out[[i]] <- coue_j_loop_out
  
  # save PCA output 
  pca_loop_out[[i]] <- pca.clim
  
}


# combine results --------------------------------------------------------------


all_data <- bind_rows(COUE_loop_out, .id = "background")
class(all_data)

# change id value
all_data$background[all_data$background == 1] <- "hull_buffer"
all_data$background[all_data$background == 2] <- "intersecting_ecoregions"
all_data$background[all_data$background == 3] <- "asia"

# save as an rds for easy reloading
#write_rds(all_data, "./data/background_testing/niche_metrics_combined_3bg.rds")

#load it in
combined_bg_nm <- readRDS("./data_created/backgrounds/niche_metrics_combined_3bg.rds")
library(tidyverse)

combined_dataB <- pivot_longer(combined_bg_nm, cols = sch_d:unfilling,
             names_to = "metric",
             values_to = "score")
 

# plot summary of th.env and th.sp
th.env <- as.factor(combined_dataB$th.env)

library(CawthronColours)

library(ggplot2)


unique(combined_dataB$metric)
unique(combined_dataB$background)


facet_metric <- ggplot(data = combined_dataB, aes(x = th.sp, y = score, colour = as.factor(th.env))) +
  geom_line() +
  labs(x = "th.sp level", y = "metric score") +
  labs(colour = "th.env level") +
  facet_grid(rows = vars(metric), 
             cols = vars(background),
             labeller = labeller(metric = c("expansion" = "Expansion", 
                                            "sch_d" = "Overlap", 
                                            "stability" = "Stability", 
                                            "unfilling" = "Unfilling"),
                                 background = c("asia" = "Asia", 
                                                "hull_buffer" = "Convex hull", 
                                                "intersecting_ecoregions" = "Intersecting ecoregions"))) +
  scale_colour_manual(values = get_pal("caw_seq_2")) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  scale_x_continuous(limits = c(0, 0.26), breaks = c(0, 0.1, 0.2, 0.3)) +
  theme_bw() +
  theme(legend.position = "bottom", 
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank()) 

facet_metric

ggsave(plot = facet_metric,
       file = "./figures/facet_metric.jpeg",
       width = 15, height = 11, units = "cm")

ggsave(plot = wm_occurrences,
       file = "./figures/wm_occurrences.pdf",
       width = 15, height = 20, units = "cm")

  


