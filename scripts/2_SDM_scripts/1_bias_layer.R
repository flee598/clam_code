# Create bias layer based on bivalve records across our sampling area -
# excluding genera of marine species

# load packages ----------------------------------------------------------------

library(tidyverse)              # data wrangling
library(rgbif)                  # GBIF
library(countrycode)
library(CoordinateCleaner)
library(terra)
library(sf)
library(tidyterra)

# TGS for background bias layers -----------------------------------------------

# # get taxon code for clam family 

# Cyrenidae
bivalve_tk <- name_backbone(name='Bivalvia',
                             rank='class',
                             class='Bivalvia')$usageKey

# prep download
occ_download(
  pred("hasGeospatialIssue", FALSE),
  pred("hasCoordinate", TRUE),
  pred("occurrenceStatus","PRESENT"),
  pred("basisOfRecord", "HUMAN_OBSERVATION"),
  pred_gte("year", 1970),
  pred_in("taxonKey", c(bivalve_tk)),
  format = "SIMPLE_CSV"
)

# download key
dk <- '0026508-231120084113126'

# get download
gbif_Sil_df <- occ_download_get(dk, overwrite = T) %>%
  occ_download_import()

# visual check
wm <- borders("world", colour="gray50", fill="gray50")

ggplot() +
  coord_fixed() +
  wm +
  geom_point(data = gbif_Sil_df, aes(x = decimalLongitude, y = decimalLatitude),
             colour = "darkred", size = 0.5)+
  theme_bw()

# clean records ----------------------------------------------------------------

# drop species of interest + other unwanted obs
gbif_Sil_df <- gbif_Sil_df %>%
  filter(species != "Corbicula fluminea") |>
  filter(coordinateUncertaintyInMeters <= 1000) |>
  distinct(decimalLongitude, decimalLatitude, .keep_all = T) |>
  filter(year > 1970) |>
  drop_na(decimalLongitude, decimalLatitude)


# convert country code from ISO2c to ISO3c
gbif_Sil_df$countryCode <-  countrycode(gbif_Sil_df$countryCode,
                                        origin =  'iso2c',
                                        destination = 'iso3c')

# flag problems
flags <- clean_coordinates(x = gbif_Sil_df,
                           lon = "decimalLongitude",
                           lat = "decimalLatitude",
                           countries = "countryCode",
                           species = "species",
                           tests = c("capitals", "centroids", "equal","gbif",
                                     "institutions", "outliers", "zeros", "seas"))

# drop problem records
dat_sil_cl <- gbif_Sil_df[flags$.summary, ]

# omit NAs
dat_sil_cl <- dat_sil_cl %>%
  select(decimalLongitude, decimalLatitude) |>
  na.omit() |>
  sample_n(2e4)

# visual check
ggplot() +
  coord_fixed() +
  wm +
  geom_point(data = dat_sil_cl, aes(x = decimalLongitude, y = decimalLatitude),
             colour = "darkred", size = 0.5)+
  theme_bw()


# Rasterise points -------------------------------------------------------------

# load env data which has been cropped using the hydrobasins that contain
# occurrence points - this is used to line up extents of datasets

somevar <- terra::rast("./data_created/Env_layers/clipped_layers_SDM.tif")

# convert points to raster
pnts_rast <- terra::rasterize(as.matrix(dat_sil_cl), somevar, 1)

# get coords for presence points
pres.locs <- terra::as.data.frame(pnts_rast, xy = T)

# convert to density surface --- slow  - 2.5 hours with 20k points
# start: 14:39

dens <- MASS::kde2d(pres.locs[,1],
                    pres.locs[,2],
                    n = c(nrow(pnts_rast),
                          ncol(pnts_rast)))

# save dns object (large!) in case things break
saveRDS(dens, "./data_created/SDM_internal/kde2d_output.rds")

# load density layer
dens <- readRDS("./data_created/SDM_internal/kde2d_output.rds")

# remove everything except dens - free up memory
rm(list=setdiff(ls(), "dens"))

# can't convert straight to raster see:
# https://github.com/rspatial/terra/issues/630

# this is the work around
df_dens <- expand.grid(x = dens$x,
                       y = dens$y,
                       KEEP.OUT.ATTRS = FALSE)

df_dens$z <- as.vector(dens$z)

# remove dens - free up memory
rm(dens)

# convert to raster - took 4 min
kde_ras <- terra::rast(df_dens)


# save
terra::writeRaster(kde_ras, "./data_created/SDM_internal/clam_bias.tif")

# visual check
plot(kde_ras)

rm(df_dens)

# crop to study area -----------------------------------------------------------

# catchment polygons for cropping
polys <- sf::st_read("./data_created/hydrobasins/hydrobasins_filtered.gpkg")



# set bias layer crs
crs(kde_ras)  <- terra::crs(polys)

# crop and mask bias layer
kde_mask_ras <- terra::crop(kde_ras, polys, mask = T)

# save cropped raster
terra::writeRaster(kde_mask_ras, "./data_created/SDM_internal/clam_bias_cropped.tif")


# visual checks
wm <- borders("world", colour="gray50", fill = NA)

ggplot() +
  coord_fixed() +
  wm +
  #geom_sf(data = polys, fill = "yellow") +
  geom_spatraster(data = kde_mask_ras) +
  scale_fill_whitebox_c(
    palette = "muted",
    na.value = "transparent")

# end --------------------------------------------------------------------------