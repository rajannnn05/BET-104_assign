library(ggplot2)
library(readr)

BULK_ORDER <- c("Tiny", "Small", "Intermediate", "Large", "Bulky")

CURVE_COLORS <- setNames(
  c("#fcc5c0", "#fa9fb5", "#f768a1", "#c51b8a", "#7a0177"),
  BULK_ORDER
)

orientation_data <- read_tsv("analysis/angles.tsv") |>
  transform(
    size_class = factor(size_class, levels = BULK_ORDER),
    angle      = ((angle + 180) %% 360) - 180
  )

n_obs <- nrow(orientation_data)

curve_plot <- ggplot(orientation_data, aes(x = angle, color = size_class)) +
  geom_density(linewidth = 1.2, adjust = 1.2) +
  scale_color_manual(values = CURVE_COLORS) +
  scale_x_continuous(limits = c(-180, 180), breaks = seq(-180, 180, by = 50)) +
  labs(
    title  = sprintf("Tripeptide (XRX) in Helix (n = %d)", n_obs),
    x      = "Angle between adjacent C-alpha → Centroid vectors [°]",
    y      = "Norm. Freq. [A.U.]",
    color  = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background    = element_rect(fill = "#bdbdbd", color = NA),
    plot.background     = element_rect(fill = "#bdbdbd", color = NA),
    panel.grid.major.x  = element_line(color = "#dddddd", linetype = "dotted"),
    panel.grid.major.y  = element_blank(),
    panel.grid.minor    = element_blank(),
    legend.position     = c(0.2, 0.8),
    legend.background   = element_rect(fill = "white", color = "black"),
    plot.title          = element_text(hjust = 0.5)
  )

ggsave("analysis/angle_plot.png", plot = curve_plot, width = 10, height = 6, dpi = 300)
print(curve_plot)
