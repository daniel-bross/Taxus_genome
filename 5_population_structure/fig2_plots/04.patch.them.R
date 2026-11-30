library(patchwork)

fig <- (p_map | p_pca | p_ibd) +
  plot_layout(widths = c(1, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))

ggsave("Fig2_panel_v4.pdf", fig, width = 180, height = 64,
       units = "mm", device = cairo_pdf)

ggsave("Fig2_panel_v4.png", fig, width = 180, height = 64,
       units = "mm", dpi = 600, bg = "white")     # raster, for checking
