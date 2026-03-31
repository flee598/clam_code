#
#
# combine the niche metric plots for hull and intersect
library(patchwork)

# combine
p_combine <- (COUE_hull + COUE_intersect) +
  plot_annotation(tag_levels = 'A') +
  plot_layout(guides = "collect") &
  theme(legend.position = 'bottom')
p_combine

# save plot
ggsave(plot = p_combine, file = "./figures/combined_COUE.jpeg",
       width = 15, height = 10, units = "cm")
