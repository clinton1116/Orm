set.seed(123)

library(ggplot2)
library(dplyr)

n <- 5000

simulate_pattern <- function(pattern) {
  if (pattern == "DE") {
    # Clear mean shift
    a <- rnorm(n, mean = 0, sd = 1)
    b <- rnorm(n, mean = 3, sd = 1)
  } else if (pattern == "DP") {
    # Same component means, strongly different high-expression proportions
    a <- c(rnorm(0.8 * n, mean = 0, sd = 1),
           rnorm(0.2 * n, mean = 4, sd = 1))
    b <- c(rnorm(0.2 * n, mean = 0, sd = 1),
           rnorm(0.8 * n, mean = 4, sd = 1))
  } else if (pattern == "DM") {
    # A clearly unimodal, B strongly bimodal with similar mean
    a <- rnorm(n, mean = 0, sd = 1)
    b <- c(rnorm(0.5 * n, mean = -3, sd = 1),
           rnorm(0.5 * n, mean =  3, sd = 1))  # mean ~ 0
  } else if (pattern == "DB") {
    # Both modality and mean differ (bimodal in both groups, shifted overall)
    a <- c(rnorm(0.5 * n, mean = -2, sd = 1),
           rnorm(0.5 * n, mean =  2, sd = 1))  # mean ~ 0
    b <- c(rnorm(0.5 * n, mean =  1, sd = 1),
           rnorm(0.5 * n, mean =  5, sd = 1))  # mean ~ 3
  } else if (pattern == "DV") {
    # Strong variance change, same mean
    a <- rnorm(n, mean = 0, sd = 1)
    b <- rnorm(n, mean = 0, sd = 4)
  } else {
    stop("Unknown pattern")
  }
  tibble::tibble(
    value = c(a, b),
    group = rep(c("A", "B"), each = n),
    pattern = pattern
  )
}

patterns <- c("DE", "DP", "DM", "DB", "DV")
df <- dplyr::bind_rows(lapply(patterns, simulate_pattern))

df$pattern <- factor(df$pattern, levels = patterns,
                     labels = c("DE (mean shift)",
                                "DP (proportion)",
                                "DM (modality)",
                                "DB (both)",
                                "DV (variance)"))

p <- ggplot(df, aes(x = value, colour = group, fill = group)) +
  geom_density(alpha = 0.35, linewidth = 0.7) +
  facet_wrap(~ pattern, ncol = 2, scales = "free") +
  scale_colour_manual(values = c("A" = "#E64B35", "B" = "#4DBBD5")) +
  scale_fill_manual(values   = c("A" = "#E64B35", "B" = "#4DBBD5")) +
  theme_bw() +
  labs(x = "Expression (arbitrary units)",
       y = "Density",
       colour = "Group",
       fill = "Group",
       title = "Illustrative distributions for DE / DP / DM / DB / DV") +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "bottom"
  )

print(p)

ggsave("diff_patterns_density_demo.pdf",
       plot = p,
       width = 7, height = 6, units = "in", dpi = 300)
