# ASIA BACKGROUND --------------------------------------------------------- 
# making niche overlap plots 

library(rnaturalearth)
library(tidyverse)
library(terra)
library(sf)
library(ecospat)
require(ggnewscale)
library(devtools)

#devtools::install_github("r-lib/pkgbuild")
library(pkgbuild)

# terra options, helpful if running into memory issues
# terraOptions(memfrac = 0.1,
#              verbose = T,
#              steps = 100,
#              progress = 10,
#              tempdir = "c:/Temp")

# Map --------------------------------------------------------------------------
# get map
wm <- ne_countries()

#load background shapes --------------------------------------------------------
# load asia background
asia_sf <- st_read("./data_created/backgrounds/asia.gpkg")

# background polygons - polygons of catchments with "native" column
bg_poly <- st_read("./data_created/hydrobasins/hydrobasins_filtered.gpkg")

# drop native backgrounds 
bg_poly <- bg_poly %>%
  filter(native == "N") %>%
  select(native)

# project to wgs 84 - should be already but make sure it lines up with other layers
asia_sf <- sf::st_transform(asia_sf, 4326)

# add native column
asia_sf$native <- "Y"

# drop all columns except native and add invaded  polys
asia_sf <- asia_sf %>%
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

# drop ID and other native backgrounds
clam_env <- clam_env %>%
  select(-ID, -native_hull, -native_ecoregion)

clam_env_native <- clam_env %>%
  filter(native_asia == TRUE)

clam_env_invaded <- clam_env %>%
  filter(native_asia != TRUE)

# split into native and invaded datasets

asia_poly_native <- asia_sf %>%
  filter(native == "Y")

asia_poly_invaded <- asia_sf %>%
  filter(native != "Y")

# visual check
asia_map <- ggplot() +
  geom_sf(data = wm) +
  geom_sf(data = asia_poly_native, colour = "#97d8a6", fill = "#97d8a6") +
  geom_point(data = clam_occ, aes(x = lon, y = lat, colour = native_asia), size = 0.1) +
  scale_colour_manual(values = c("#d83379", "#019271"), labels = c("Invasive", "Native")) +
  labs(x = "Longitude", y = "Latitude", colour = "Species status") +
  theme_bw() +
  theme(legend.position = "bottom", 
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())

asia_map

ggsave(plot = asia_map,
       file = "./figures/asia_map.jpeg",
       width = 15, height = 11, units = "cm")


# crop env layers with native polygons
asia_env_native <- vector(mode = "list", length = terra::nlyr(final_earth_env))

# looping over layers as ran into mem issues when cropping whole stack
for (i in seq_len(terra::nlyr(final_earth_env))) {
  print(i)
  asia_env_native[[i]] <- terra::crop(final_earth_env[[i]],
                                      asia_poly_native,
                                    mask = T,
                                    overwrite = T)
}

asia_env_native <- terra::rast(asia_env_native)


# crop env layers with invaded polygons
# had some issues cropping using invaded range, but seems to work if I create
# a raster mask first, then use that ...
zz <- terra::crop(final_earth_env[[1]],
                  asia_poly_invaded,
                  mask = T,
                  overwrite = T)


asia_env_invaded <- vector(mode = "list", length = terra::nlyr(final_earth_env))

for (i in seq_len(terra::nlyr(final_earth_env))) {
  print(i)
  asia_env_invaded[[i]] <- terra::crop(final_earth_env[[i]],
                                       zz,
                                       mask = T,
                                       overwrite = T)
  
}

asia_env_invaded <- terra::rast(asia_env_invaded)

# visual check
plot(asia_env_invaded)
plot(asia_env_native)


# random sample of 10k points from native and invaded ranges
asia_env_native_smpl <- terra::spatSample(asia_env_native,
                                          size = 1e4,
                                          na.rm = TRUE,
                                          replace = FALSE,
                                          xy = TRUE,
                                          exhaustive = T)

# exhaustive = T needed because there are many NA (empty) cells - takes ~5 min
asia_env_invaded_smpl <- terra::spatSample(asia_env_invaded,
                                           size = 1e4,
                                           na.rm = TRUE,
                                           replace = FALSE,
                                           xy = TRUE,
                                           exhaustive = TRUE)

saveRDS(list(asia_env_native_smpl, asia_env_invaded_smpl), file = "metrics_prep_ds.rds")

reup <- read_rds("metrics_prep_ds.rds")

asia_env_native_smpl <- reup[[1]]
asia_env_invaded_smpl <-  reup[[2]]
########## combine native and invaded for global environmental background
asia_env_global_df <- rbind(asia_env_invaded_smpl,
                            asia_env_native_smpl)



# PCA of ASIA environmental data -----------------------------------------------

# run PCA - remove lat/long columns
pca.clim.asia <- ade4::dudi.pca(asia_env_global_df[,3:10],
                                center = TRUE,
                                scale = TRUE,
                                scannf = FALSE,
                                nf = 2)


pca.clim.asia$c1

pca.clim.asia$eig / sum(pca.clim.asia$eig)


# pull scores
asia.global.scores <- pca.clim.asia$li

# pull native occurrence scores
asia.nativeLS.scores <- ade4::suprow(pca.clim.asia,
                                     clam_env_native[, 4:11])$li

# pull invaded occurrence scores
asia.invasiveLS.scores <- ade4::suprow(pca.clim.asia,
                                       clam_env_invaded[, 4:11])$li


# pull native background scores
asia.nativeEnv.scores <- ade4::suprow(pca.clim.asia, asia_env_native_smpl[,3:10])$li

# pull invaded background scores
asia.invasiveEnv.scores <- ade4::suprow(pca.clim.asia, asia_env_invaded_smpl[,3:10])$li

# plot PCA contribution -------------------------------------------------------

circleFun <- function(center = c(0,0),diameter = 1, npoints = 100){
  r = diameter / 2
  tt <- seq(0,2*pi,length.out = npoints)
  xx <- center[1] + r * cos(tt)
  yy <- center[2] + r * sin(tt)
  return(data.frame(x = xx, y = yy))
}
# pca.clim = output of dudi.pca()
fun_plot_pca <- function(pca.clim){
  
  require(ggplot2)
  
  # draw a circle
  circ <- circleFun(c(0,0),2, npoints = 500)
  
  # get variance explained by PCA axes
  var_expl <- round(pca.clim.asia$eig / sum(pca.clim.asia$eig) * 100)
  
  ggplot() +
    geom_path(data = circ, aes(x,y), lty = 2, color = "grey", alpha = 0.7) +
    geom_hline(yintercept = 0, lty = 2, color = "grey", alpha = 0.9) +
    geom_vline(xintercept = 0, lty = 2, color = "grey", alpha = 0.9) +
    geom_segment(data = pca.clim.asia$co,
                 aes(x = 0,
                     xend = Comp1 * 0.8,
                     y = 0,
                     yend = Comp2 * 0.8),
                 arrow = arrow(length = unit(0.025, "npc"),
                               type = "open")) +
    geom_text(data = pca.clim.asia$co,
              aes(x = Comp1,
                  y =  Comp2,
                  label = c("Elevation",
                            "Area",
                            "pH",
                            "Sand",
                            "Temp_mean",
                            "Temp_WM",
                            "Temp_CM",
                            "Slope")),
              check_overlap = T,
              size = 3) +
    xlab(paste("PC1 (", var_expl[1], "%)", sep = "")) +
    ylab(paste("PC2 (", var_expl[2], "%)", sep = "")) +
    coord_equal() +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(fill = "transparent"))
  
}

pca_contrib <- fun_plot_pca(pca.clim = pca.clim.asia)
pca_contrib

ggsave(plot = pca_contrib,
       file = "./figures/pca.jpeg",
       width = 16, height = 14, units = "cm")

ggsave(plot = pca_contrib,
       file = "./figures/pca.tiff",
       dpi = 300,
       width = 16, height = 14, units = "cm",
       bg = "white")

# ASIA COUE metrics ------------------------------------------------------------
# calculate the Occurrence Density Grid for both native and invasive species
asia.nativeGrid <- ecospat.grid.clim.dyn(asia.global.scores,
                                         asia.nativeEnv.scores,
                                         asia.nativeLS.scores,
                                         R = 100)

asia.invasiveGrid <- ecospat.grid.clim.dyn(asia.global.scores,
                                           asia.invasiveEnv.scores,
                                           asia.invasiveLS.scores,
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
    labs(x = "PC1 (39%)",
         y = "PC2 (17%)",
         fill = "Metric") +
    guides(linetype = "none") +
    theme_bw() +
    theme(legend.position = "right")
}



COUE <- fun_plot_niche(z1 = asia.nativeGrid,
                       z2 = asia.invasiveGrid,
                       quant = 0.1)
COUE

ggsave(plot = COUE,
       file = "./figures/COUE_asia.jpeg",
       width = 15, height = 11, units = "cm")

ggsave(plot = COUE,
       file = "./figures/COUE_asia.tiff",
       width = 15, height = 11, units = "cm")

# COUE metrics
ecospat.niche.dyn.index(asia.nativeGrid,
                        asia.invasiveGrid,
                        intersection = NA)$dynamic.index.w

# calculate niche overlap
ecospat.niche.overlap(asia.nativeGrid, asia.invasiveGrid, cor = TRUE)

#
# ASIA EQ and SIM tests
# perform the Niche Equivalency Test
# p-value below 0.05 implies that overlap between native and exotic niches is higher
# than expected at random
asia.eq.test <- ecospat.niche.equivalency.test(asia.nativeGrid,
                                               asia.invasiveGrid,
                                               rep = 100,
                                               ncores = 6)

# perform the Niche Similarity Test
# p-value below 0.05 implies the species occupies environments in the native
# and invaded range that are more similar that expected by chance
asia.sim.test <- ecospat.niche.similarity.test(asia.nativeGrid,
                                               asia.invasiveGrid,
                                               rep = 100,
                                               ncores = 6)


# plot Equivalency and Similarity Test
par(mfrow=c(1,2))
ecospat.plot.overlap.test(asia.eq.test, "D", "Equivalency")
ecospat.plot.overlap.test(asia.sim.test, "D", "Similarity")