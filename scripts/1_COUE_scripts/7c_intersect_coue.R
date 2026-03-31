# intersecting ecoregion BACKGROUND -------------------------------------------- 
# making niche overlap plots 
#
library(rnaturalearth)
library(tidyverse)
library(terra)
library(sf)
library(ecospat)
require(ggnewscale)
library(devtools)

# devtools::install_github("r-lib/pkgbuild")
library(pkgbuild)
find_rtools()
# Map --------------------------------------------------------------------------
# get map
wm <- ne_countries()

#load background shapes --------------------------------------------------------
# load asia background
intersect_sf <- st_read("./data_created/backgrounds/hull_intersect_ecoregion.gpkg")

# background polygons - polygons of catchments with "native" column
bg_poly <- st_read("./data_created/hydrobasins/hydrobasins_filtered.gpkg")

# drop native backgrounds 
bg_poly <- bg_poly %>%
  filter(native == "N") %>%
  select(native)

# project to wgs 84 - should be already but make sure it lines up with other layers
intersect_sf <- sf::st_transform(intersect_sf, 4326)

# add native column
intersect_sf$native <- "Y"

# drop all columns except native and add invaded  polys
intersect_sf <- intersect_sf %>%
  select(native) %>%
  rbind(bg_poly)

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
  select(-ID, -native_asia, -native_hull)

clam_env_native <- clam_env %>%
  filter(native_ecoregion == TRUE)

clam_env_invaded <- clam_env %>%
  filter(native_ecoregion != TRUE)

# split into native and invaded datasets

intersect_poly_native <- intersect_sf %>%
  filter(native == "Y")

intersect_poly_invaded <- intersect_sf %>%
  filter(native != "Y")

# visual check
ecoregions_map <- ggplot() +
  geom_sf(data = wm) +
  geom_sf(data = intersect_poly_native, colour = "#97d8a6", fill = "#97d8a6") +
  geom_point(data = clam_occ, aes(x = lon, y = lat, colour = native_ecoregion), size = 0.1) +
  scale_colour_manual(values = c("#d83379", "#019271"), labels = c("Invasive", "Native")) +
  labs(x = "Longitude", y = "Latitude", colour = "Species status") +
  theme_bw() +
  theme(legend.position = "bottom", 
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())

ecoregions_map

ggsave(plot = ecoregions_map,
       file = "./figures/ecoregions_map.jpeg",
       width = 15, height = 11, units = "cm")


# crop env layers with native and invaded polygons
intersect_env_native <- terra::crop(final_earth_env, intersect_poly_native, mask = T)

# crop env layers with native polygons
intersect_env_invaded <- terra::crop(final_earth_env, intersect_poly_invaded,
                                mask = T)

# visual check
plot(intersect_env_invaded)
plot(intersect_env_native)

# random sample of 10k points from native and invaded ranges
intersect_env_native_smpl <- terra::spatSample(intersect_env_native,
                                          size = 1e4,
                                          na.rm = TRUE,
                                          replace = FALSE,
                                          xy = TRUE,
                                          exhaustive = T)

# exhaustive = T needed because there are many NA (empty) cells - takes ~5 min
intersect_env_invaded_smpl <- terra::spatSample(intersect_env_invaded,
                                           size = 1e4,
                                           na.rm = TRUE,
                                           replace = FALSE,
                                           xy = TRUE,
                                           exhaustive = TRUE)

########## combine native and invaded for global environmental background
intersect_env_global_df <- rbind(intersect_env_native_smpl,
                            intersect_env_invaded_smpl)


# PCA of ASIA environmental data -----------------------------------------------

# run PCA - remove lat/long columns
pca.clim.intersect <- ade4::dudi.pca(intersect_env_global_df[,3:10],
                                center = TRUE,
                                scale = TRUE,
                                scannf = FALSE,
                                nf = 2)

# pull scores
intersect.global.scores <- pca.clim.intersect$li

# pull native occurrence scores
intersect.nativeLS.scores <- ade4::suprow(pca.clim.intersect,
                                     clam_env_native[, 4:11])$li

# pull invaded occurrence scores
intersect.invasiveLS.scores <- ade4::suprow(pca.clim.intersect,
                                       clam_env_invaded[, 4:11])$li


# pull native background scores
intersect.nativeEnv.scores <- ade4::suprow(pca.clim.intersect, intersect_env_native_smpl[,3:10])$li

# pull invaded background scores
intersect.invasiveEnv.scores <- ade4::suprow(pca.clim.intersect, intersect_env_invaded_smpl[,3:10])$li


# ASIA COUE metrics ------------------------------------------------------------
# calculate the Occurrence Density Grid for both native and invasive species
intersect.nativeGrid <- ecospat.grid.clim.dyn(intersect.global.scores,
                                         intersect.nativeEnv.scores,
                                         intersect.nativeLS.scores,
                                         R = 100)

intersect.invasiveGrid <- ecospat.grid.clim.dyn(intersect.global.scores,
                                           intersect.invasiveEnv.scores,
                                           intersect.invasiveLS.scores,
                                           R = 100)



# plot the COUE metrics --------------------------------------------------------

fun_plot_niche <- function(z1, z2, quant = 0.9) {
  
  require(ggplot2)
  require(terra)
  require(sf)
  require(ggnewscale)
  
  nat_cont <- terra::as.contour(z1$Z,levels = quantile(z1$Z[z1$Z > 0], c(0, quant)))
  inv_cont <- terra::as.contour(z2$Z,levels = quantile(z2$Z[z2$Z > 0], c(0, quant)))
  
  nat_cont <- sf::st_as_sf(nat_cont)
  inv_cont <- sf::st_as_sf(inv_cont)
  
  inv_cont$level <- c(1,2)
  nat_cont$level <- c(1,2)
  
  # get density of invasive
  inv_dens <- terra::as.data.frame(z2$z.uncor, xy = T)
  
  # get polygons
  polys <- terra::as.data.frame(2 * z1$w + z2$w, xy = T)
  
  # tidy
  polys <- polys |>
    rename("score" = lyr.1) |>
    mutate(score = as.factor(score)) |>
    mutate(score = case_match(score,
                              "0" ~ "none",
                              "1" ~ "expansion",
                              "2" ~ "unfilling",
                              "3" ~ "stability"))
  
  # plot
  ggplot() +
    geom_tile(data = inv_dens,
              aes(x, y, fill = lyr.1)) +
    scale_x_continuous(expand = c(0,0), breaks = round(seq(min(polys$x), max(polys$x), by = 2))) +
    scale_y_continuous(expand = c(0,0), breaks = round(seq(min(polys$y), max(polys$y), by = 2))) +
    scale_fill_gradient2(low = "white",
                         high = "darkgrey",
                         guide = "none") +
    ggnewscale::new_scale_fill() +
    geom_tile(data = polys,
              aes(x, y, fill = factor(score)),
              alpha = 0.5) +
    scale_fill_manual(breaks = c("expansion", "unfilling", "stability"),
                      values = c("none" = "white",
                                 "expansion" = "#d83379",    # expansion
                                 "unfilling" = "#019271",    # unfilling
                                 "stability" = "#d1afff")    # stability
    ) +
    geom_sf(data = nat_cont, aes(linetype = factor(level)), colour = "#019271") +
    geom_sf(data = inv_cont, aes(linetype = factor(level)), colour = "#d83379") +
    coord_sf() +
    labs(x = "PC1",
         y = "PC2",
         fill = "Metric") +
    guides(linetype = "none") +
    theme_bw() +
    theme(legend.position = "right")
}



COUE_intersect <- fun_plot_niche(z1 = intersect.nativeGrid, z2 = intersect.invasiveGrid, quant = 0.15)

COUE_intersect

ecospat.niche.dyn.index(intersect.nativeGrid,
                        intersect.invasiveGrid,
                        intersection = NA)$dynamic.index.w

# calculate niche overlap
ecospat.niche.overlap(intersect.nativeGrid, intersect.invasiveGrid, cor = TRUE)

#save plots
ggsave(plot = COUE_intersect,
       file = "././figures/COUE_intersect_28.jpeg",
       width = 15, height = 11, units = "cm")

ggsave(plot = COUE,
       file = "./figures/COUE.pdf",
       width = 10, height = 11, units = "cm")

