# edit occ_envfit to deal with memory issue -------------------------------------
occfilt_env_Rose <- function(data, x, y, id, env_layer,
                             env_layer_file = "./clipped_layers_SDM_2.tif", nbins){
  
s <- . <- l <- NULL

da <- data[c(x, y, id)]
coord <- data[c(x, y)]

n_layers <- terra::nlyr(env_layer)


message("Extracting values from raster ...")

env_layer <- terra::extract(env_layer, coord)
env_layer$ID <- NULL

filt <- stats::complete.cases(env_layer)

if (sum(!filt) > 0) {
  message(sum(!filt), " records were removed because they have NAs for some variables")
  da <- da[filt, ]
  coord <- coord[filt, ]
  env_layer <- env_layer[filt, ]
}
rm(filt)

n <- ncol(env_layer)
res <- res <- apply(env_layer, 2, function(x) diff(range(x))) / nbins

classes <- list()
for (i in 1:n) {
  ext1 <- range(env_layer[, i])
  ext1[2] <- ext1[2] + 0.05
  ext1 <- c(ext1[1] - 0.000001, ext1[2] + 0.000001)
  classes[[i]] <- seq(ext1[1], ext1[2], by = res[i])
  classes[[i]][length(classes[[i]])] <- ext1[2]
}

rm(env_layer)


env <- vector(mode = "list", length = n_layers)


for (i in 1:n_layers) {
  
  print(paste("env layer", i))
  
  env_i <- terra::rast(env_layer_file, n_layers)

  print("classifying ...")
   
  env[[i]] <- terra::classify(env_i, classes[[i]], include.lowest = TRUE)
  
  print("done classifying ...")
  
  rm(env_i)
  
  lvs <- terra::levels(env[[i]])[[1]]
  lvs[[2]] <- lvs[[1]]
  levels(env[[i]]) <- lvs
}

env <- terra::rast(env)

real_p <- terra::extract(env, coord)[-1]
real_p$groupID <- apply(real_p, 1, function(x) paste(x, collapse = "."))

message("Number of unfiltered records: ", nrow(da))

if (any(is.na(real_p$groupID))) {
  nas <- da[is.na(real_p$groupID), c(id, x, y)]
  no_nas <- da[!duplicated(real_p$groupID) & !is.na(real_p$groupID), c(id, x, y)]
  coord_filter <- unique(dplyr::bind_rows(no_nas, nas))
} else {
  coord_filter <- da[!duplicated(real_p$groupID), c(id, x, y)]
}

message("Number of filtered records: ", nrow(coord_filter))
return(dplyr::tibble(coord_filter))
}
# ------------------------------------------------------------------------------