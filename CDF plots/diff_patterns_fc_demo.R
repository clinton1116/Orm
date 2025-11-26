library(ggplot2)
library(ggpubr)

set.seed(42)
n     <- 20000
mu    <- 2      # baseline expression level
sigma <- 0.7

# 1. DE: whole distribution shift
de_data <- rbind(
  data.frame(x = rnorm(n, mu,     sigma), group = "A"),
  data.frame(x = rnorm(n, mu * 2, sigma), group = "B")
)

# 2. DP: change in proportion of high-expression cells
dp_data <- rbind(
  data.frame(
    x = c(rnorm(n * 0.8, mu,         sigma),
          rnorm(n * 0.2, mu * 2.5,   sigma)),
    group = "A"
  ),
  data.frame(
    x = c(rnorm(n * 0.2, mu,         sigma),
          rnorm(n * 0.8, mu * 2.5,   sigma)),
    group = "B"
  )
)

# 3. DM: unimodal -> mixture (modality change)
dm_data <- rbind(
  data.frame(x = rnorm(n, mu, sigma), group = "A"),
  data.frame(
    x = c(rnorm(n / 2, mu,       sigma),   # 50% unchanged
          rnorm(n / 2, mu * 2.5, sigma)),  # 50% shifted up
    group = "B"
  )
)

# 4. DB: both mean and modality change (more extreme bimodality)
db_data <- rbind(
  data.frame(x = rnorm(n, mu * 1.75, sigma), group = "A"),  # central peak
  data.frame(
    x = c(rnorm(n / 2, mu * 0.5, sigma),     # low mode
          rnorm(n / 2, mu * 3.5, sigma)),    # high mode
    group = "B"
  )
)

# 5. DV: variance change only (moderate contrast so peak is visible)
dv_data <- rbind(
  data.frame(x = rnorm(n, mu, sigma * 0.7), group = "A"),
  data.frame(x = rnorm(n, mu, sigma * 2.0), group = "B")
)

plot_pattern <- function(data, title) {
  mean_A <- mean(data$x[data$group == "A"])
  mean_B <- mean(data$x[data$group == "B"])

  ggplot(data, aes(x = x, fill = group)) +
    geom_density(alpha = 0.6,
                 linewidth = 0.8,
                 adjust = 1.8,
                 kernel = "gaussian",
                 n = 4096) +
    geom_vline(xintercept = mean_A,
               linetype = "dashed",
               colour   = "coral2",
               linewidth = 0.5) +
    geom_vline(xintercept = mean_B,
               linetype = "dashed",
               colour   = "cyan3",
               linewidth = 0.5) +
    scale_fill_manual(values = c("A" = "coral2", "B" = "cyan3")) +
    # wider x-limits so DB/DV tails are fully visible
    coord_cartesian(xlim = c(-2, 9), ylim = c(0, 0.9)) +
    labs(
      title = title,
      x     = "",
      y     = "Density"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position   = "none",
      plot.title        = element_text(hjust = 0.5, face = "bold", size = 12),
      panel.grid.minor  = element_blank()
    )
}

p1 <- plot_pattern(de_data, "DE")
p2 <- plot_pattern(dp_data, "DP")
p3 <- plot_pattern(dm_data, "DM")
p4 <- plot_pattern(db_data, "DB")
p5 <- plot_pattern(dv_data, "DV")

# legend panel in bottom-right: extract a clean legend
legend_source <- ggplot(de_data, aes(x = x, fill = group)) +
  geom_density(alpha = 0.6) +
  scale_fill_manual(values = c("A" = "coral2", "B" = "cyan3"), name = "Group") +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold"),
    legend.text     = element_text(size = 10),
    axis.title      = element_blank(),
    axis.text       = element_blank(),
    panel.grid      = element_blank()
  )

legend_plot <- as_ggplot(get_legend(legend_source))

combined <- ggarrange(
  p1, p2, p3,
  p4, p5, legend_plot,
  ncol = 3, nrow = 2
)

combined <- annotate_figure(
  combined,
  top = text_grob(
    "Differential expression patterns (with mean shifts)",
    face = "bold", size = 14
  ),
  bottom = text_grob(
    "Dashed lines indicate group means",
    size = 10, color = "gray40"
  )
)

print(combined)

ggsave(
  "diff_patterns_fc_density_demo.pdf",
  plot   = combined,
  width  = 8.5,
  height = 6,
  units  = "in",
  dpi    = 300
)
