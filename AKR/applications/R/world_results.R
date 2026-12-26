nearest_km <- function(a, d) {
  x <- xyz(d$lon, d$lat)
  batched(xyz(a$lon, a$lat), function(b) {
    u <- tcrossprod(b, x)
    6371.0088 *
      acos(pmin(1, pmax(-1, u[cbind(seq_len(nrow(b)), max.col(u, ties.method = "first"))])))
  })
}

world_grid <- function(d) {
  grid <- expand.grid(lon = seq(-180, 180, by = .75), lat = seq(-90, 90, by = .75))
  grid$land <- in_land(world_outline(), as.matrix(grid))
  grid$distance_km <- NA_real_
  grid$distance_km[grid$land] <- nearest_km(grid[grid$land, ], d)
  grid$ok <- grid$land & grid$distance_km <= 350
  grid
}

path_arc <- function(x, y, n = 251L) {
  t <- seq(0, 1, length.out = n)
  r <- acos(max(-1, min(1, sum(x * y))))
  z <- (outer(sin((1 - t) * r), x) + outer(sin(t * r), y)) / sin(r)
  z[1, ] <- x
  z[n, ] <- y
  u <- ll(z) / rad
  u$km <- t * 6371.0088 * r
  u
}
instructions <- list(
  Alps = list(
    ids = c("06720099999", "16052099999", "16059099999"),
    labels = c("Sion", "Pian Rosa", "Torino Caselle"),
    xr = c(6.15, 9.00),
    yr = c(44.99, 46.57)
  )
)
alpine_section <- function(d, a, s) {
  X <- get_geo(d)
  reg <- "Alps"
  r <- instructions[[reg]]
  j <- match(r$ids, d$station_id)
  stopifnot(!anyNA(j))
  B <- X[j, ]
  a1 <- path_arc(B[1, ], B[2, ])
  a2 <- path_arc(B[2, ], B[3, ])
  a2$km <- a2$km + max(a1$km)
  path <- rbind(a1, a2[-1, ])
  pt <- c(1, nrow(a1), nrow(path))
  path[pt, 1:2] <- d[j, 1:2]
  r$path <- path
  r$pt <- pt
  r$j <- j
  g <- expand.grid(
    lon = seq(r$xr[1], r$xr[2], length.out = 331),
    lat = seq(r$yr[1], r$yr[2], length.out = 200)
  )
  U <- get_geo(g)
  g$GCV <- akr_at(U, a)
  g$SphericalSpline <- sphere_at(U, s)
  stopifnot(all(is.finite(g$GCV)), all(is.finite(g$SphericalSpline)))
  r$grid <- g
  r$region <- reg
  r$sites <- subset(d, lon >= r$xr[1] & lon <= r$xr[2] & lat >= r$yr[1] & lat <= r$yr[2])
  r$focus <- d[j, ]
  r$method <- a$best
  r
}

w_save <- function(x, name) {
  write.csv(
    x,
    file.path("results", paste0(name, ".csv")),
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
}
w_tuning <- function(a) {
  do.call(
    rbind,
    lapply(names(a$fits), function(k) {
      z <- a$fits[[k]]
      data.frame(
        nodes = nrow(a$U),
        method = k,
        selected = a$best,
        tau = z$tau,
        ridge_shift = z$ridge_shift,
        at_lower = z$at_lower,
        df = z$df,
        gcv = z$gcv,
        initial_method = a$initial_method
      )
    })
  )
}

# Compare Pian Rosa with the other locations within 150 km.
local_summary <- function(d, sites, r, a) {
  j <- r$j
  values <- cbind(Observed = d$temp, sites)
  km <- 2 * 6371.0088 * asin(pmin(1, sqrt(d2(a$X, a$X[j[2], ])) / 2))
  ix <- which(km <= 150 & seq_len(nrow(d)) != j[2])
  stopifnot(length(ix) == 19L)
  av <- colMeans(values[ix, , drop = FALSE])
  w_save(
    data.frame(
      method = colnames(values),
      Sion = values[j[1], ],
      Pian_Rosa = values[j[2], ],
      Torino_Caselle = values[j[3], ],
      mean_150km = av,
      drop_150km_F = av - values[j[2], ]
    ),
    "Alps_check"
  )
}

world_tables <- function(d, a, s, o) {
  message("Computing the global map and the Alpine transect.")
  sites <- world_predict(a$X, a, s, o)
  stopifnot(
    max(abs(sites[, "GCV-selected"] - a$fit)) < 1e-5,
    max(abs(sites[, "SphericalSpline"] - s$fit)) < 1e-5,
    max(abs(sites[, "GaussianKRLS"] - o$fitted)) < 1e-4
  )
  sites[, "GaussianKRLS"] <- o$fitted
  rows <- data.frame(d, sites, check.names = FALSE)
  w_save(rows, "World_full")
  w_save(o$params, "GaussianKRLS_tuning")
  w_save(
    data.frame(method = "SphericalSpline", df = s$df, lambda = s$lambda),
    "SphericalSpline_tuning"
  )
  w_save(w_tuning(a), "tuning")
  grid <- world_grid(d)
  P <- world_predict(get_geo(grid[grid$ok, ]), a, s, o)
  for (key in colnames(P)) {
    grid[[key]] <- rep(NA_real_, nrow(grid))
    grid[[key]][grid$ok] <- P[, key]
  }
  w_save(grid, "World_grid")
  r <- alpine_section(d, a, s)
  r$pred <- world_predict(get_geo(r$path), a, s, o)
  stopifnot(max(abs(sites[r$j, ] - r$pred[r$pt, ])) < 1e-5)
  w_save(data.frame(r$path, r$pred, check.names = FALSE), "Alps_profile")
  w_save(rows[r$j, ], "Alps_locations")
  local_summary(d, sites, r, a)
  cache <- list(
    temperature_unit = "F",
    initial_method = a$initial_method,
    gaussian_rule = "KRLS-1.7.1-default-chord",
    merge_km = 3,
    sphere_rule = "assist::sphere",
    World_full = rows,
    World_grid = grid,
    Alps = r
  )
  saveRDS(cache, "results/World_plot_data.rds", compress = "xz")
  invisible(a$best)
}

akr_world <- function() {
  d <- world_input(out = "results")
  stopifnot(nrow(d) == 4869L)
  s <- world_sphere(d)
  a <- world_akr(d, nodes = 400L, initial = s)
  o <- gc_fit(gc_xyz(d), d$temp)
  world_tables(d, a, s, o)
}
