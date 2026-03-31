# clam - following the flexsdm guide.

# install non-CRAN packages ----------------------------------------------------
# Sys.setenv("R_REMOTES_NO_ERRORS_FROM_WARNINGS" = "true")
# remotes::install_github("rspatial/terra")
# 
# # SDMs
#  devtools::install_github('sjevelazco/flexsdm')

# fast Moran's I
# https://github.com/mcooper/moranfast
 # devtools::install_github('mcooper/moranfast')

# additional colour palette
#devtools::install_github("cawthron/CawthronColours")


# load packages ----------------------------------------------------------------
library(tidyverse)   # data wrangling and plotting
library(flexsdm)     # SDMs
library(terra)       # raster wrangling
library(sf)          # vector wrangling
library(tidyterra)   # raster plotting
library(moranfast)   # calcuate Moran's I
library(rnaturalearth) # isual checks
library(CawthronColours)
 # load custom functions -------------------------------------------------------
 
source("./scripts/0_helper_functions.R")

# general setup ----------------------------------------------------------------

# set a seed for reproducibility
set.seed(54321)

# setting needed to deal with sf error
# https://github.com/r-spatial/sf/issues/1762
sf_use_s2(FALSE)

# # # crop environmental layers using background catchments only do once -------
# # # environmental data
# somevar <- terra::rast("./data_created/Env_layers/all_Env_layers_SDM.tif")
# 
# names(somevar) <- c("elevation", "flow", "pH",
#                     "sand", "max_temp_wm", "min_temp_cm", "slope")
# 
# plot(somevar[[1]])
# 
# # load catchments that contain catfish - used as mask when creating calibration areas
# 
# # background polygons - polygons of catchments with "native" column
# bg_poly <- st_read("./data_created/hydrobasins/USE_ME_HYDROBASINS.gpkg") |>
#   sf::st_transform(crs(somevar)) |>
#   select(HYBAS_ID) |>
#   terra::vect()
# 
# # crop global environmental data using catchments
# somevar <- terra::crop(somevar, bg_poly, mask = TRUE)
# 
# # save cropped env layers
# terra::writeRaster(somevar, "./data_created/Env_layers/clipped_layers_SDM.tif")


# START HERE -------------------------------------------------------------------
# once the above code has been run once, the cropped layers can be loaded straight away from here

# load env data - cropped using catchments that contain occurrence records
somevar <- terra::rast("./data_created/Env_layers/clipped_layers_SDM.tif")
somevar$slope <- somevar$slope / 10
somevar$pH <- somevar$pH / 10

# background polygons - polygons of catchments with "native" column
bg_poly <- st_read("./data_created/hydrobasins/hydrobasins_filtered.gpkg") |>
  sf::st_transform(crs(somevar)) |>      # make sure crs matches env data
  select(HYBAS_ID) |>
  terra::vect()                          # convert to spatVector object

# catfish presence locations
clam_p <- read.csv("./data_created/clam_data/thinned_occ.csv")

# only need coords + add a presence/absence column - in this case we only have
# presences so all values are 1
clam_p <- clam_p |>
  select(lon, lat) |>
  rename(x = lon,
         y = lat) %>%
  mutate(pr_ab = 1)

# visual check
wm <- ne_countries()

ggplot() +
  coord_fixed() +
  geom_spatvector(data = bg_poly, fill = "black") +
  geom_spatraster(data = somevar, aes(fill = elevation)) +
  scale_fill_whitebox_c(
    palette = "muted",
    na.value = "transparent")

# calibration area -------------------------------------------------------------
# create a calibration area
# area used to calibrate the model - this should be areas that are accessible
# to the species. I start with catchment boundaries that contain at least 1
# occurrence point, then add a 200 km buffer around the points, so the environmental
# data is cropped by both catchments and a radius.

ca <- calib_area(
  data = clam_p,
  x = 'x',
  y = 'y',
  method =  c('buffer', width = 200000),
  crs = crs(somevar))

# visual check
ggplot() +
  coord_fixed() +
  geom_sf(data = wm, fill = "white", color = "black") +
  geom_spatvector(data = ca, fill = "black") +
  geom_spatraster(data = somevar, aes(fill = elevation)) +
  scale_fill_whitebox_c(
    palette = "muted",
    na.value = "transparent")

# occurrence filtering ---------------------------------------------------------
# In previous script we filtered points to only have 1/raster cell, now filter
# out environmental redundancy

# should run it with multiple nbins settings and see which option allows us to
# retain the most points while reducing env autocorrelation (Measured using
# Moran's I - lower scores better) see flexsdm paper for details.

# make sure no dup points (shouldn't be)
# clam_p <- clam_p |>
#   distinct(x, y, .keep_all = T) %>%
#   na.omit()
# 
# # adding unique id to each row - needed by  occfilt_env()
# clam_p$id <- 1:nrow(clam_p)
# 
# nrow(clam_p)
# 
# 
# 
# ggplot() +
#   coord_fixed() +
#   geom_sf(data = wm, fill = "white", color = "black") +
#   geom_point(data = clam_p, aes(x, y), size  = 0.1) +
#   geom_spatraster(data = somevar, aes(fill = elevation)) +
#   scale_fill_whitebox_c(
#     palette = "muted",
#     na.value = "transparent")
# 
#  
# # #clam_p <- clam_p %>%
# # #  sample_n(1000)
#  
# # calculate average Moran's I across predictors using a variety of bin sizes
# 
# # number bins to test
# nbins <- c(2, 5, 10, 15, 20, 30, 50, 100)
# 
# # somewhere to store results
# mornan_df <- data.frame(matrix(NA, nrow = length(nbins), ncol = 4))
# names(mornan_df) <- c("nbin", "n_points", "moran", "moran_sd")
# mornan_df$nbin <- nbins
# 
# # let terra use more memory
# terraOptions(memfrac = 0.9)
# 
# rm(bg_poly)
# rm(wm)
# 
# # run the loop over the various bin sizes
# for (i in seq_along(nbins)) {
# 
#   print(i)
# 
#   # filter the points using various bin sizes
#   clam_pf <- clam_p %>%
#     occfilt_env_Rose(
#       data = .,
#       x = "x",
#       y = "y",
#       id = "id",
#       nbins = nbins[i],
#       env_layer = somevar
#     ) %>%
#     left_join(clam_p, by = c("id", "x", "y"))
# 
#   # extract env data at occurence points
#   envars <- terra::extract(somevar, clam_pf[,2:3], xy = T)
# 
#   # get number of occurrences kept
#   mornan_df[i, 2] <- nrow(clam_pf)
# 
#   # gather Moran's I scores for all environmental layers
#   moran_all <- c(moranfast(envars$elevation, envars$x, envars$y)$observed,
#                  moranfast(envars$slope, envars$x, envars$y)$observed,
#                  moranfast(envars$flow, envars$x, envars$y)$observed,
#                  moranfast(envars$max_temp_wm, envars$x, envars$y)$observed,
#                  moranfast(envars$min_temp_cm, envars$x, envars$y)$observed,
#                  moranfast(envars$sand, envars$x, envars$y)$observed,
#                  moranfast(envars$pH, envars$x, envars$y)$observed)
# 
# 
#   # calculate mean and SD
#   mornan_df[i, 3] <- mean(moran_all)
#   mornan_df[i, 4] <- sd(moran_all)
# }

# load in the data sets
mornan_df <- read_rds("./data_created/SDM_internal/mornan_df.rds")
clam_pf <- read_rds("./data_created/SDM_internal/clam_pf.rds")


# plot mornan df against bin size

ylim.prim <- c(0, max(mornan_df$moran) * 1.1)
ylim.sec <- c(0, max(mornan_df$n_points) * 1.1)
b <- diff(ylim.prim) / diff(ylim.sec)
a <- ylim.prim[1] - b * ylim.sec[1]
#colours
mor_col <- "orchid3"
pts_col <- "cyan4"

# plot Moran's I vs bin size
morI <- ggplot(mornan_df, aes(nbin)) +
  geom_line(aes(y = moran), color = mor_col, linewidth = 1) +
  geom_point(aes(y = moran), color = mor_col, size = 2) +
  geom_line(aes(y = a + n_points * b), color = pts_col, linewidth = 1) +
  geom_point(aes(y = a + n_points * b), color = pts_col, size = 2) +
  scale_y_continuous("Moran's I",
                     sec.axis = sec_axis(~ (. - a)/b,
                                         name = "Occurences")) +
  labs(x = "Bins") +
  theme_bw() +
  theme(axis.title.y = element_text(color = mor_col),
        axis.text.y = element_text(colour = mor_col),
        axis.title.y.right = element_text(color = pts_col),
        axis.text.y.right = element_text(colour = pts_col),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
morI

# save figure
ggsave(plot = morI,
       file = "./figures/morans_30.jpeg",
       width = 15, height = 10, units = "cm")

ggsave(plot = morI,
       file = "./figures/nz_predict_smooth_trunc_100.pdf",
       width = 10, height = 11, units = "cm")

# block partitioning -----------------------------------------------------------
# split the data (env and occurrences) up into a checkerboard, we use some of
# the checkerboard for training the model and the rest for testing.
# Geographically structured data partitioning methods are especially useful
# if users want to evaluate model transferability to different regions or
# time periods.

# takes a few minutes to run
occ_part <- clam_pf %>%
  part_sblock(
    data = .,
    env_layer = somevar,
    pr_ab = "pr_ab",
    x = "x",
    y = "y",
    n_part = 4,
    min_res_mult = 3,
    max_res_mult = 200,
    num_grids = 30,
    prop = 0.3  # can set to 0.5
  )

# add block id column (.part) to occurrence data
clam_pf <- occ_part$part

# Transform  block partition to a raster layer with same resolution and extent as
# predictor variables

# takes a few minutes, uses ~20GB memory
block_layer <- get_block(env_layer = somevar,
                         best_grid = occ_part$grid)


# Number of presences per block
clam_pf %>%
  dplyr::group_by(.part) %>%
  dplyr::count()

# Additional information of the best block
occ_part$best_part_info

# background sampling ----------------------------------------------------------

# We only have species presence data, MaxEnt models also require background data.
# Here, we will use the spatial block partition, calibration area and bias layer to
# generate background points.

# Load in bias layer - created using 5 genus of catfish
bias_ras <- terra::rast("./data_created/SDM_internal/clam_bias_cropped.tif")

# # drop ID column
# clam_pf <- clam_pf %>%
#   select(-id)

# Sample background points throughout study area
# different papers recommend different numbers of background points, common
# suggestions are 10k or 10x the number of presence points. I had about 3500
# points and went for 3x the number for backgrounds.

# SLOW - about 20 min

# number of blocks
n_blocks <- length(unique(clam_pf$.part))

# reproject to matching crs - do on somevar at the start instead!
block_layer <- terra::project(block_layer, terra::crs(bias_ras))
ca <- terra::project(ca, terra::crs(bias_ras))

# loop over each block and sample background points
bg <- lapply(seq_len(n_blocks), function(x) {
  
  sample_background(
    data = clam_pf,
    x = "x",
    y = "y",
    n = sum(clam_pf$.part == x),
    method = "biased",
    rlayer = block_layer,
    maskval = x,
    calibarea = ca,
    rbias = bias_ras
  )}) %>%
  bind_rows()

# add .part
bg <- sdm_extract(data = bg,
                  x = "x",
                  y = "y",
                  env_layer = block_layer)


# plot presences and bg points on blocks
plot(block_layer)
points(clam_pf[,c("x", "y")])
points(bg %>% dplyr::select(x, y), cex = 0.5, col = "red")

# plot presences and bg points on bias layer
plot(bias_ras)
points(clam_pf[,c("x", "y")])
points(bg %>% dplyr::select(x, y), cex = 0.5, col = "red")


clam_pf # Presence database
bg # Background points

clam_pf <- clam_pf |>
  select(x:.part)

# extract environmental data ---------------------------------------------------

# occurrence points
clam_env_pf <- clam_pf %>%
  sdm_extract(
    data = .,
    x = "x",
    y = "y",
    env_layer = somevar,
    filter_na = TRUE
  )

# background points
bg2 <- bg %>%
  sdm_extract(
    data = .,
    x = "x",
    y = "y",
    env_layer = somevar,
    filter_na = TRUE
  )

# tune model -------------------------------------------------------------------

 t_max <- tune_max(
   data = clam_env_pf,
   response = "pr_ab",
   predictors = names(somevar),
   background = bg2,
   partition = ".part",
   grid = expand.grid(
     regmult = c(0.5, 1, 2, 3, 4),
     classes = c("l", "q", "h", "lq", "lqh")),
   thr = c("max_sens_spec", "equal_sens_spec", "max_sorensen"),
   metric = "BOYCE",
   clamp = TRUE,
   pred_type = "cloglog"
 )

# 
xx <- t_max$performance
xx_all <- t_max$hyper_performance
# 
# save model output
saveRDS(t_max, "./data_created/SDM_internal/MaxEnt_res.rds")
t_max <- readRDS("./data_created/SDM_internal/MaxEnt_res.rds")

# load all NZ env data to predict to --- --- ---

# load global env data
somevar <- terra::rast("./data_created/Env_layers/all_Env_layers_SDM.tif")
names(somevar) <- c("elevation", "flow", "pH", "sand", "max_temp_wm", "min_temp_cm", "slope")

somevar$slope <- somevar$slope / 10
somevar$pH <- somevar$pH / 10

# project somevar to wgs 84
somevar <- terra::project(somevar, "epsg:4326")

# load NZ outline
nz_sf <- sf::st_read("./data_raw/GIS_files/aotearoa.shp")

# crop env data with NZ
nz_env <- terra::crop(somevar, nz_sf, mask = T)

# predict habitatsuitability across NZ ----------------------------------------
ind_p <- sdm_predict(
  models = t_max,
  pred = nz_env,
  nchunk = 2,        # increase if running into memory issues
  clamp = T,
  pred_type = "cloglog"
)

#plot predicted dist
ind_p_rst <- terra::rast(ind_p)

nz_map <- rnaturalearth::ne_states(country  = "new zealand", returnclass = "sf")

nz_map <- nz_map |>
  dplyr::select(name, region) |>
  dplyr::filter(region %in% c("South Island", "North Island")) |>
  dplyr::group_by(region) |>
  dplyr::summarise()


# fill non-river cells to generate a smooth map - this should only be used for
# visualisation, not any further analysis

# fill NA cells
y <- terra::focal(ind_p_rst,
                  w = 15,
                  na.policy = "all",
                  fun = "mean",
                  na.rm = T)

# tidy edges
y2 <- terra::crop(y, nz_map, mask = T)

# save raster
terra::writeRaster(y2, "NZ_pred_suitability.tif", overwrite = T)

# Smoothed data
habitat_suitability <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = y2,
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours = get_pal("caw_seq_4"),
                       na.value = "transparent")  +
  scale_x_continuous(expand = c(0.01, 0.01)) +
  scale_y_continuous(expand = c(0.01, 0.01)) +
  labs(fill = "Habitat \nsuitability",
       x = "Longitude",
       y = "Latitude") +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

habitat_suitability

# create a mask layer for cells with scores less than Bob's landing
# y2 is my presicted habitat suitability map
bob_point <- data.frame(matrix(c(175.6521, -37.9501), nrow = 1)) 

# extract habitat suitability score for bob's landing
bobs_landing_score <- terra::extract(y2, bob_point)$focal_mean - 0.05

mask_map <- ifel(y2 < bobs_landing_score, 1, NA)


# plot
p2_bob <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = y2,
                  maxcell = 3e5,
                  interpolate = T) +
  geom_point(data = bob_point, aes(x = X1,
                                   y = X2),
             colour = "pink") +
  labs(colour = "Bob's Landing") +
  scale_fill_gradientn(colours = get_pal("caw_seq_4"),
                       na.value = "transparent") +
  scale_x_continuous(expand = c(0.01, 0.01)) +
  scale_y_continuous(expand = c(0.01, 0.01)) +
  labs(fill = "Habitat \nsuitability",
       x = "Longitude",
       y = "Latitude") +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

p2_bob

unsuitable_bob_score <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = y2,            # first plot the habitat suitability map
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours=c(CawthronColours::get_pal("caw_seq_4")),
                       na.value = "transparent") +
  labs(fill = "Habitat \nsuitability",
       x = "Longitude",
       y = "Latitude") +
  ggnewscale::new_scale_fill() +       # this lets us reuse scale_fill_gradientn agin in the same plot
  geom_spatraster(data = mask_map,      # then overlay a grey mask where cell values are < Bob's landing
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours = "grey",
                       na.value = "transparent",
                       guide = "none") +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

unsuitable_bob_score


nz_bob_mask <- terra::mask(y2, mask_map, inverse = T)

terra::writeRaster(nz_bob_mask, "NZ_high_suit_bob.tif", overwrite = T)

# Partial dependence plots -----------------------------------------------------
# in extrapolated space
# https://sjevelazco.github.io/flexsdm/articles/v06_Extrapolation_example.html#partial-dependence-plots-to-explore-the-impact-of-predictor-conditions-on-suitability
# univariate

source("./scripts/0_plot_helper.r")

# combine background and presence data
training_data_bg <- rbind(bg2, clam_env_pf)


# nice axis labels
label_mapping <- c("slope" = "Slope (°)", 
                   "sand" = "Sand (%)", 
                   "elevation" = "Elevation (m asl)", 
                   "flow" = " Area (n cells)", 
                   "pH" = "pH", 
                   "min_temp_cm" = "Temp_CM (°C)", 
                   "max_temp_wm" = "Temp_WM (°C)")

# using just NZ predicted area
p3 <- p_pdp_finn(model = t_max$model,
                 predictors = c("slope", "sand", "elevation",  "flow", 
                                "pH", "min_temp_cm", "max_temp_wm"),
                 training_data = training_data_bg,
                projection_data = nz_env,
                 clamping = F,
                 resolution = 100,
                 rug = F,
                 label_mapping = label_mapping)
p3


# save  
ggsave(plot = p3,
       file = "./figures/pdp.jpeg",
       width = 15, height = 15, units = "cm")

ggsave(plot = p3,
       file = "./figures/pdp.tiff",
       width = 15, height = 15, units = "cm")



# suitability correction -------------------------------------------------------
# https://sjevelazco.github.io/flexsdm/articles/v06_Extrapolation_example.html#extrapolation-evaluation

# measure distance (Shape metric) in environmental space of predicted area (NZ) to training data

# combine presence and background data
clam_env_pf_bg <- rbind(clam_env_pf, bg2)


# Just NZ --- --- ---
xp_m <- extra_eval(
  training_data = clam_env_pf_bg,
  projection_data = nz_env,
  aggreg_factor = 1,
  n_cores = 6)


# fill NA cells
shape_smooth <- terra::focal(xp_m$extrapolation,
                             w = 15,
                             na.policy = "only",
                             fun = "mean",
                             na.rm = T)

# tidy edges
shape_smooth <- terra::crop(shape_smooth, nz_map, mask = T)


# plot --- --- --- --- ---

# NZ smoothed
shape_habitat <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = shape_smooth,
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours = CawthronColours::get_pal("caw_seq_1"),
                       na.value = NA) +
  labs(fill = "Shape",
       x = "Longitude",
       y = "Latitude") +
  theme_bw() +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank()) 

shape_habitat


# visualise in env space
# sub sample the data to get a better idea of what is going on
library(scales)

clam_env_pf_simp <- clam_env_pf
clam_env_pf_simp$flow <- log(clam_env_pf_simp$flow)

nz_env_simp <- nz_env
nz_env_simp$flow <- log(nz_env_simp$flow)

bg3 <- bg2
bg3$flow <- bg2$flow <- log(bg2$flow)

env_shape <- p_extra_finn(
  training_data = clam_env_pf_simp,
  bg_data = bg3,
  x = "x",
  y = "y",
  pr_ab = "pr_ab",
  extra_suit_data = xp_m,
  projection_data = nz_env_simp,
  prop_points = 0.05,
  n_pnts = 500,
  alpha_p = 0.4,
  color_gradient = CawthronColours::get_pal("caw_seq_5"))

env_shape

# save figure
ggsave(plot = env_shape,
       file = "./figures/nz_shape_biplot.jpeg",
       width = 16, height = 25, units = "cm")

ggsave(plot = env_shape,
       file = "./figures/nz_shape_biplot.tiff",
       width = 16, height = 25, units = "cm")




# Truncating SDMs predictions based on extrapolation thresholds -----------
# paper describing Shape parameter
# https://onlinelibrary.wiley.com/doi/full/10.1111/ecog.06992

# Extrapolation is a continuous phenomenon that depends on how different the
# projection data are from the training data. Distinct from other extrapolation
# metrics like MOP, this approach keeps Mahalanobis distances unbounded but
# nonetheless relativized. Relativizing the extrapolation measure by the dispersion
# factor urn:x-wiley:09067590:media:ecog13085:ecog13085-math-0006 is extremely
# important because it standardizes how far a projection data point is from the
# training data. For instance, if a given projection datum has a corresponding
# Shape value of 100, it is 100 times further away from the nearest training
# datum than the magnitude represented by the dispersion factor.


# truncate SDM output --- --- --- ---
# crop extents to match
xp_m_cropped <- terra::crop(xp_m, y2, mask = T)

#
sdp_pred_trunc <- flexsdm::extra_truncate(suit = y2,
                                          extra = shape_smooth,
                                          threshold = c(50),
                                          trunc_value = NA)
# shape < 50 --- --- ---

# create a NA mask - makes plotting easier
nz_NA <- is.na(sdp_pred_trunc$`50`)
nz_NA <- terra::crop(nz_NA, y2, mask = T)
nz_NA <- subst(nz_NA, FALSE, NA)
nz_NA <- as.factor(nz_NA)

# plot
shape_50 <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = y2,
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours=c(CawthronColours::get_pal("caw_seq_4")),
                       na.value = "transparent") +
  labs(fill = "Habitat \nsuitability",
       x = "Longitude",
       y = "Latitude") +
  ggnewscale::new_scale_fill() +
  geom_spatraster(data = nz_NA,
                  maxcell = 3e5,
                  interpolate = T,
                  show.legend = F) +
  scale_fill_manual(values = "grey",
                    na.value = "transparent") +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
shape_50


nz_shape_mask <- terra::mask(y2, nz_NA, inverse = T)
plot(nz_shape_mask)
terra::writeRaster(nz_shape_mask, "nz_shape_mask.tif", overwrite = T)

# combine plots -------------------------------------
library(patchwork)


# tidy axes prior to combining
HSS_b <- p2_bob +
  theme(legend.position = "none",
        axis.title.x=element_blank(),
        axis.text.x=element_blank())

p_shape_b <- shape_habitat +
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.title.y=element_blank(),
        axis.text.y=element_blank())

shape_50_b <- shape_50 +
  scale_x_continuous(breaks = c(168, 172, 176)) +
  theme(legend.position = "none") 


unsuitable_bob_score_b <- unsuitable_bob_score +
  scale_x_continuous(breaks = c(168, 172, 176)) +
  theme(axis.title.y=element_blank(),
        axis.text.y=element_blank())



# combine
p_combine <- (HSS_b + p_shape_b) / 
  (shape_50_b + unsuitable_bob_score_b)  +
  plot_annotation(tag_levels = 'A') +
  plot_layout(guides = "collect") &
  theme(legend.position = 'bottom')

p_combine

# save shape map
ggsave(plot = p_combine,
       file = "./figures/combine_map.jpeg",
       width = 16, height = 20, units = "cm")

ggsave(plot = p_combine,
       file = "./figures/combine_map.tiff",
       width = 16, height = 20, units = "cm")


# ---------------------------------------



p1 <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = y2,
                  maxcell = 3e5,
                  interpolate = T) +
  geom_point(data = bob_point, aes(x = X1,
                                   y = X2),
             colour = "pink") +
  labs(colour = "Bob's Landing") +
  scale_fill_gradientn(colours = get_pal("caw_seq_4"),
                       na.value = "transparent") +
  labs(fill = "Habitat \nsuitability",
       x = "Longitude",
       y = "Latitude") +
  scale_x_continuous(breaks = c(168, 172, 176)) +
  scale_y_continuous(breaks = c(-44, -40, -36))  +
  theme_bw()  +
  theme(legend.position = "none")  +
  guides(fill = guide_colourbar(title.position="top",
                                title.hjust = 0.5,
                                ticks.colour = "black",
                                frame.colour = "black"))


p2 <- ggplot() +
  coord_fixed() +
  geom_spatraster(data = y2,
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours=c(CawthronColours::get_pal("caw_seq_4")),
                       na.value = "transparent") +
  labs(fill = "Habitat \nsuitability",
       x = "Longitude",
       y = "Latitude") +
  ggnewscale::new_scale_fill() +      
  geom_spatraster(data = mask_map,
                  maxcell = 3e5,
                  interpolate = T) +
  scale_fill_gradientn(colours = "grey",
                       na.value = "transparent",
                       guide = "none") +
  scale_x_continuous(breaks = c(168, 172, 176)) +
  scale_y_continuous(breaks = c(-44, -40, -36))  +
  theme_bw()  +
  theme()  +
  guides(fill = guide_colourbar(title.position="top",
                                title.hjust = 0.5,
                                ticks.colour = "black",
                                frame.colour = "black"))


p1 + p2



ggsave(file = "./figures/SDM_hui.jpeg",
       width = 16, height = 11, units = "cm")