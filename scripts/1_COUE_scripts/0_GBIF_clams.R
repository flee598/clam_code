
#
#
# load packages
library(rgbif)
library(CoordinateCleaner)
library(dplyr)

# download Corbicula occurrence data from GBIF - set pred_default() 
occ_download(
  pred_default(),
  pred_gte('year', 1970),
  pred("taxonKey", 8190231), 
  format = "SIMPLE_CSV")

occ_download_wait('0061180-231002084531237')

gc2 <- occ_download_get('0061180-231002084531237') %>%
  occ_download_import()

gc3 <- gc2 %>%
  filter(coordinateUncertaintyInMeters <= 1000 | is.na(coordinateUncertaintyInMeters))

# flag records to remove
gc4 <- clean_coordinates(gc3, tests = c("centroids", "equal", "gbif", 
                                         "institutions", "outliers", "seas", 
                                         "zeros"))

clean_occ <- gc4 %>%
  filter(.summary == TRUE)

# save as csv
write.csv(clean_occ, "./data_raw/clam_data/GBIF_clams.csv")
