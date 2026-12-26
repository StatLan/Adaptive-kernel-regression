# Figure 1. Metric ranks under normal and uniform reference distributions.
library(ggplot2)
library(patchwork)

out_dir <- file.path("results", "illustrations")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

save_pdf <- function(p, filename, ...) {
  grDevices::pdf(
    file = file.path(out_dir, filename),
    useDingbats = FALSE,
    ...
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
}

rank_theme <- theme_minimal() +
  theme(
    axis.text = element_text(size = 22, colour = "black"),
    axis.title = element_text(size = 24, colour = "black"),
    axis.text.x = element_text(margin = margin(t = 6)),
    axis.text.y = element_text(margin = margin(r = 6)),
    plot.margin = margin(10, 16, 10, 10)
  )

normal_rank <- function(x) {
  integrand <- function(u) {
    r <- abs(u - x)
    dnorm(u) * (1 - (pnorm(u + r) - pnorm(u - r)))
  }
  integrate(integrand, -10, 10, subdivisions = 1000L, rel.tol = 1e-6)$value
}

rank_plot <- function(x, value, file) {
  p <- ggplot(data.frame(x, value), aes(x, value)) +
    geom_line(color = "blue", linewidth = 1) +
    labs(x = "x", y = "F") +
    rank_theme
  save_pdf(p, file, width = 7, height = 7)
}

x <- seq(-10, 10, by = 0.1)
rank_plot(x, vapply(x, normal_rank, numeric(1)), "metric_rank_normal.pdf")
x <- seq(0, 1, length.out = 500)
rank_plot(x, -3 / 2 * x^2 + 3 / 2 * x + 1 / 4, "metric_rank_uniform.pdf")

# Figure 2. Compare all three kernels on the same color scale.
K_U <- function(s, t) {
  1 / 4 + 3 / 2 * pmin(s, t) - 3 / 2 * s * t - 1 / 4 * (s - t)^2
}

K_R <- function(s, t) {
  1 /
    8 +
    1 / 3 * pmin(s, t) +
    5 / 4 * pmin(s, t)^2 -
    1 / 2 * s^2 * t^2 -
    1 / 3 * (s^3 * t + s * t^3) -
    1 / 8 * (s^4 + t^4)
}

K_L <- function(s, t) {
  7 /
    24 +
    17 / 6 * pmin(s, t) -
    4 * s * t -
    5 / 4 * pmin(s, t)^2 -
    (s^2 + t^2) +
    2 * (s^2 * t + s * t^2) -
    1 / 2 * s^2 * t^2 +
    5 / 6 * (s^3 + t^3) -
    1 / 3 * (s^3 * t + s * t^3) -
    1 / 8 * (s^4 + t^4)
}

u <- seq(0, 1, length.out = 100)
grid <- expand.grid(s = u, t = u)
values <- lapply(list(K_U, K_R, K_L), function(fn) fn(grid$s, grid$t))
zlim <- range(unlist(values))

create_heatmap <- function(value, title, show_legend = FALSE) {
  p <- ggplot(data.frame(grid, value), aes(x = s, y = t, fill = value)) +
    geom_tile() +
    scale_fill_gradientn(
      colours = topo.colors(100),
      limits = zlim,
      breaks = seq(floor(zlim[1] * 10) / 10, ceiling(zlim[2] * 10) / 10, by = 0.1)
    ) +
    labs(title = title, x = "s", y = "t", fill = "Value") +
    theme_minimal() +
    theme(
      aspect.ratio = 1,
      plot.title = element_text(hjust = 0.5, size = 12),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 10)
    ) +
    coord_fixed()

  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  }

  return(p)
}

p1 <- create_heatmap(values[[1]], expression(K[U]))
p2 <- create_heatmap(values[[2]], expression(K[R]))
p3 <- create_heatmap(values[[3]], expression(K[L]), show_legend = TRUE)
save_pdf(p1 + p2 + p3 + plot_layout(nrow = 1), "kernel heatmaps.pdf", width = 10, height = 4)
