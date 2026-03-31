
# made some changes to rgw p_pdp function ...
p_pdp_finn <- function(model, predictors = NULL, resolution = 100, resid = FALSE,
                       training_data = NULL, projection_data = NULL, clamping = FALSE,
                       rug = FALSE, colorl = c("#462777", "#6DCC57"), colorp = "black",
                       alpha = 0.2, theme = ggplot2::theme_bw(), label_mapping) {
 
  Type <- Value <- val <- Suitability <- NULL
  
  
  if (class(model)[1] == "gam") {
    v <- attr(model$terms, "dataClasses")[-1]
  }
  
  
  if (class(model)[1] == "graf") {
    v <- sapply(model$obsx, class)
  }
  
  
  if (class(model)[1] == "glm") {
    flt <- grepl("[I(]", attr(model$terms, "term.labels")) |
      grepl(":", attr(model$terms, "term.labels"))
    flt <- attr(model$terms, "term.labels")[!flt]
    v <- attr(model$terms, "dataClasses")[flt]
  }
  
  
  if (class(model)[1] == "gbm") {
    v <- attr(model$Terms, "dataClasses")[-1]
  }
  
  
  if (class(model)[1] == "maxnet") {
    if (rug & is.null(training_data)) {
      stop("For creating Maxent partial plot with rug it is necessary to provide calibration data in 'training_data' argument")
    }
    v <- ifelse(sapply(model$levels, is.null) == TRUE, "numeric",
                "factor"
    )
  }
  
  
  if (any(class(model)[1] == c("nnet.formula", "randomForest.formula"))) {
    v <- attr(model$terms, "dataClasses")[-1]
  }
  
  
  if (class(model)[1] == "ksvm") {
    v <- attr(model@terms, "dataClasses")[-1]
  }
  
  
  v <- v[order(names(v))]
  
  
  if (!is.null(predictors)) {
    v <- v[names(v) %in% predictors]
  }
  
  p <- list()
  
  if (is.null(projection_data)) {
    
    
    for (i in 1:length(v)) {
      
      
      
      crv <- data_pdp(
        model = model,
        predictors = names(v[i]),
        resolution = resolution,
        resid = any(c(resid, rug)),
        projection_data = NULL,
        training_data = training_data,
        clamping = clamping)
      
      if (v[i] == "numeric") {
        xn <- data.frame(crv[[1]])[, 1]
        p[[i]] <- ggplot2::ggplot(
          crv[[1]],
          ggplot2::aes(
            x = !!xn,
            y = Suitability
          )
        ) +
          ggplot2::scale_y_continuous(limits = c(0, 1)) +
          {
            if (resid) {
              xn2 <- data.frame(crv[[2]])[, 1]
              ggplot2::geom_point(
                data = crv[[2]], color = colorp,
                ggplot2::aes(!!xn2, Suitability), alpha = alpha
              )
            }
          } +
          ggplot2::geom_line(
            col = rev(colorl)[1],
            linewidth = 0.8
          )
        if (rug) {
          xn2 <- data.frame(crv[[2]])[, 1]
          p[[i]] <- p[[i]] + ggplot2::geom_rug(
            data = crv[[2]],
            ggplot2::aes(!!xn2, Suitability), sides = "b",
            alpha = 0.3
          )
        }
      } else {
        xn <- data.frame(crv[[1]])[, 1]
        p[[i]] <- ggplot2::ggplot(crv[[1]], ggplot2::aes(
          !!xn,
          Suitability
        )) +
          ggplot2::scale_y_continuous(limits = c(
            0,
            1
          )) +
          ggplot2::geom_col(fill = rev(colorl)[1])
      }
    }
  } else {
    
    for (i in 1:length(v)) {
      
      #i <- 1
      
      crv <- data_pdp(
        model = model, predictors = names(v[i]),
        resolution = resolution, resid = any(c(
          resid,
          rug
        )), projection_data = projection_data[[c(names(v[i]))]],
        training_data = training_data, clamping = clamping
      )
      
      
      
      if (v[i] == "numeric") {
        
        rvar <- range(crv[[1]][crv[[1]]$Type == "Training", names(v[i])])
        
        xn <- data.frame(crv[[1]])[, 1]
        
        leg_n  <- length(unique(crv[[1]]$Type))
        
        p[[i]] <- ggplot2::ggplot(crv[[1]],
                                  ggplot2::aes(!!xn,
                                               Suitability)) +
          {
            if (resid) {
              xn2 <- data.frame(crv[[2]])[, 1]
              
              ggplot2::geom_point(data = crv[[2]],
                                  ggplot2::aes(!!xn2,
                                               Suitability),
                                  alpha = alpha,
                                  color = colorp)
            }
          } +
          
          ggplot2::geom_line(ggplot2::aes(color = Type),
          linewidth = 0.8) +
          ggplot2::scale_color_manual(values = colorl,
                                      breaks = c("Projection", "Training"),
                                      name = "Range") +
          ggplot2::scale_y_continuous(limits = c(0, 1)) +
          ggplot2::geom_vline(xintercept = rvar,
                              col = "gray70",
                              linetype = 2) +
          ggplot2::labs(x = label_mapping[names(v)[i]]) +
        

        if (rug) {
          xn2 <- data.frame(crv[[2]])[, 1]
          p[[i]] <- p[[i]] + ggplot2::geom_rug(
            data = crv[[2]],
            ggplot2::aes(!!xn2, Suitability), sides = "b",
            alpha = 0.5
          )
        }
        
       
        
        
      } else {
        xn <- crv[[1]] %>% dplyr::pull(names(crv[[1]])[1])
        p[[i]] <- ggplot2::ggplot(crv[[1]],
                                  ggplot2::aes(!!xn,
                                               Suitability)) +
          ggplot2::scale_y_continuous(limits = c(0,1)) +
          ggplot2::geom_col(fill = rev(colorl)[1])
      }
      
      if (leg_n == 1) {
        p[[i]] <- p[[i]] +
          ggplot2::guides(colour = "none")
      }
      
    } # end of for loop
  }
  
  
  
  for (i in 1:length(p)) {
    p[[i]] <- p[[i]] + ggplot2::scale_y_continuous(limits = c(0,1), breaks = c(0, 0.5, 1)) +
      theme_bw() +
      theme(legend.position = "bottom", 
            panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank()) 
  }
  

  # remove all y axis labels except 1
    for (i in c(1,2,3,5,6,7)) {
      p[[i]] <- p[[i]] + ggplot2::theme(axis.title.y = ggplot2::element_blank()) ############
    }

  
  
  patchwork::wrap_plots(p) + 
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.title = ggplot2::element_blank(), legend.position = 'bottom', 
                   panel.grid.major = element_blank(),
                   panel.grid.minor = element_blank()) 
}





p_extra_finn <- function(training_data,
                         x = "x", y = "y", pr_ab = "pr_ab",
                         extra_suit_data,
                         bg_data,
                         projection_data,
                         predictors = NULL,
                         prop_points = 0.2, alpha_p = 0.5, color_p = "black",
                         n_pnts = 500,
                         alpha_gradient = 0.5, theme = ggplot2::theme_bw(),
                         color_gradient = c(
                           "#FDE725", "#B3DC2B", "#6DCC57",
                           "#36B677", "#1F9D87", "#25818E",
                           "#30678D", "#3D4988", "#462777",
                           "#440154"
                         )) {
  # adjusted this function from flexsdm so it only produces the biplots, and can
  # plot background points instead of absences
  
  training_data_bg <- rbind(bg2, training_data)
  
  
  val <- Value <- v1 <- v2 <- NULL
  
  extra_suit_data <- extra_suit_data[[!terra::is.factor(extra_suit_data)]]
  v0 <- names(projection_data)
  
  var_comb <- utils::combn(v0, 2) %>%
    t() %>%
    data.frame()
  
  colnames(var_comb) <- c("x", "y")
  
  env_extra <- c(extra_suit_data, projection_data)
  names(env_extra)[1] <- "val"
  
  training_data_bg[[pr_ab]] <- as.factor(training_data_bg[[pr_ab]])
  
  
  p_list <- list()
  
  for (i in 1:nrow(var_comb)) {
    xenv <- var_comb[i, 1]
    yenv <- var_comb[i, 2]
    dfplot2 <- terra::as.data.frame(env_extra[[c(
      xenv, yenv,
      "val"
    )]]) %>%
      unique()
    
    dfplot2 <- dfplot2[c(which.min(dfplot2[[3]]), which.max(dfplot2[[3]])), ]
    
    set.seed(124)
    dfplot <- terra::as.data.frame(env_extra[[c(xenv, yenv, "val")]]) %>%
      unique() %>%
      dplyr::slice_sample(prop = prop_points)
    
    dfplot <- dplyr::bind_rows(dfplot2, dfplot)
    
    names(dfplot)[1:2] <- c("v1", "v2")
    
    training_data2 <- training_data_bg[c(xenv, yenv, pr_ab)]
    
    names(training_data2) <- c("v1", "v2", "pr_ab")
    
    
    # presence/background tag
    training_data2 <- training_data2 |>
      mutate(pr_ab = case_match(
        pr_ab,
        "0" ~ "background",
        "1" ~ "presence"
      ))
    
    
    training_data2 <- training_data2 %>%
      sample_n(n_pnts)
    
    
    replace_labels <- function(label) {
      label %>%
        stringr::str_replace_all("slope", "Slope") %>%
        stringr::str_replace_all("sand", "Sand") %>%
        stringr::str_replace_all("elevation", "Elevation") %>%
        stringr::str_replace_all("flow", "log(Area)") %>%
        stringr::str_replace_all("pH", "pH") %>%
        stringr::str_replace_all("min_temp_cm", "temp_CM") %>%
        stringr::str_replace_all("max_temp_wm", "temp_WM")
    }
    
    p_list[[i]] <- ggplot2::ggplot(
      dfplot,
      ggplot2::aes(v1, v2)
    ) +
      ggplot2::geom_point(ggplot2::aes(col = val),
                          alpha = alpha_gradient
      ) +
      ggplot2::scale_color_gradientn(colors = color_gradient) +
      ggplot2::geom_point(
        data = training_data2,
        ggplot2::aes(v1, v2, shape = pr_ab),
        color = color_p,
        alpha = alpha_p
      ) +
      ggplot2::labs(
        color = "Shape",
        x = replace_labels(xenv),
        y = replace_labels(yenv),
        shape = "Training\ndata"
      ) +
      theme +
      ggplot2::scale_y_continuous(breaks = breaks_pretty(n = 3)) +  
      ggplot2::scale_x_continuous(breaks = breaks_pretty(n = 3)) 
    
    
  }
  
  
  # combine plots
  result <- patchwork::wrap_plots(p_list, ncol = 3) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom",
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  
  return(result)
}


occfilt_env_Rose <- function(data, x, y, id, env_layer, nbins){
  
  s <- . <- l <- NULL
  
  da <- data[c(x, y, id)]
  coord <- data[c(x, y)]
  
  # Remove factor variables
  filt <- terra::is.factor(env_layer)
  names(filt) <- names(env_layer)
  if(sum(filt)>0){
    env_layer <- env_layer[[!filt]]
    message("Next categorical variables were removed: ", names(filt)[filt])
  }
  rm(filt)
  
  message("Extracting values from raster ...")
  env <- env_layer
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
  
  #terraOptions(memfrac = 0.95)
  
  
  for (i in 1:(terra::nlyr(env))) {
    
    print(paste("env layer", i))
    
    #xxx <- terra::classify(env[[i]], classes[[i]], include.lowest = TRUE)
    xxx <- terra::classify(env[[i]], nbins, include.lowest = TRUE)
    
    print("I got this far ...")
    
    env[[i]] <- xxx
    
    print("now here ....")
    
    lvs <- terra::levels(xxx)[[1]]
    lvs[[2]] <- lvs[[1]]
    levels(env[[i]]) <- lvs
    
    rm(xxx)
  }
  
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
