# helper functions --------------------------------------------------------------

# draw a circle - used to plot the PCA
circleFun <- function(center = c(0,0),diameter = 1, npoints = 100){
  r = diameter / 2
  tt <- seq(0,2*pi,length.out = npoints)
  xx <- center[1] + r * cos(tt)
  yy <- center[2] + r * sin(tt)
  return(data.frame(x = xx, y = yy))
}

# plot PCA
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
                     xend = Comp1,
                     y = 0,
                     yend = Comp2),
                 arrow = arrow(length = unit(0.025, "npc"),
                               type = "open")) +
    geom_text(data = pca.clim.asia$co,
              aes(x = Comp1 * 1.15,
                  y =  Comp2 * 1.15,
                  label = c("Slope",
                            "        Temp annual",
                            "Sand",
                            "Elevation",
                            "Flow",
                            "Soil water pH",
                            "Temp CM",
                            "Temp WM")),
              check_overlap = T,
              size = 3) +
    xlab(paste("PC1 (", var_expl[1], "%)", sep = "")) +
    ylab(paste("PC2 (", var_expl[2], "%)", sep = "")) +
    coord_equal() +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(fill = "transparent"))
  
}

fun_plot_pca(pca.clim = )

# plot niche metrics in PCA space
# z1 = output of ecospat.grid.clim.dyn() - for native range
# z2 =  output of ecospat.grid.clim.dyn() - for invasive range
# quant = quantile to draw in dotted line
install.packages("ggnewscale")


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


