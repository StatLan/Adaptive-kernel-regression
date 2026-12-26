borders_us <- function() {
  o <- input_csv("US_boundaries.csv")
  lapply(split(o, interaction(o$shape, o$group, o$ring, drop = TRUE)), function(a) {
    as.matrix(a[c("lon", "lat")])
  })
}

assist_tp_fit <- function(X, y) {
  X <- as.matrix(X)
  stopifnot(ncol(X) == 2L, nrow(X) == length(y))
  dat <- data.frame(x1 = X[, 1], x2 = X[, 2], y = as.numeric(y))
  fit <- assist::ssr(y ~ x1 + x2, rk = assist::tp(cbind(x1, x2)), data = dat)
  Q <- qr(cbind(1, X))
  b <- qr.resid(Q, as.numeric(fit$coef$c)) / nrow(X)
  lin <- qr.coef(Q, as.numeric(fit$fit) - drop(assist::tp.pseudo(X) %*% b))
  obj <- list(
    X = X,
    b = b,
    lin = lin,
    fit = as.numeric(fit$fit),
    df = fit$df,
    lambda = fit$lambda
  )
  stopifnot(max(abs(assist_tp_predict(obj, X) - obj$fit)) < 1e-4)
  obj
}

assist_tp_predict <- function(obj, at) {
  at <- as.matrix(at)
  stopifnot(ncol(at) == ncol(obj$X))
  out <- numeric(nrow(at))
  for (i in seq.int(1L, nrow(at), by = 400L)) {
    j <- i:min(i + 399L, nrow(at))
    M <- at[j, , drop = FALSE]
    out[j] <- drop(cbind(1, M) %*% obj$lin + assist::tp.pseudo(M, obj$X) %*% obj$b)
  }
  out
}

# Supplementary stations enter the local comparison only.
us_methods <- c("GCV-selected", "ThinPlate", "SSANOVA", "GaussianKRLS", "AdaptivePS")

az_stations <- function() {
  ext <- input_csv("AZ_station_metadata.csv", colClasses = c(id = "character"))
  lines <- readLines(file.path(DATA_DIR, "TAVG_Feb2021.dly"), warn = FALSE)
  ids <- substr(lines, 1, 11)
  stopifnot(
    nrow(ext) == 8L,
    length(ids) == nrow(ext),
    !anyDuplicated(ids),
    !anyDuplicated(ext$id),
    setequal(ids, ext$id),
    all(nchar(lines) >= 141L)
  )
  lines <- lines[match(ext$id, ids)]
  first <- 22L + (15L - 1L) * 8L
  value <- as.numeric(substr(lines, first, first + 4L))
  stopifnot(
    all(substr(lines, 12, 21) == "202102TAVG"),
    all(substr(lines, first + 6L, first + 7L) == " U"),
    all(is.finite(value)),
    all(value != -9999)
  )
  ext$temp_F <- 32 + 0.18 * value
  ext
}

arizona_design <- function(d) {
  ext <- az_stations()
  key <- function(g) paste(g$long, g$lat)
  stopifnot(!any(key(ext) %in% key(d)))
  st <- rbind(
    data.frame(d[c("long", "lat", "temp")], source = "GSOD", name = ""),
    data.frame(
      long = ext$long,
      lat = ext$lat,
      temp = ext$temp_F,
      source = "RAWS",
      name = ext$station
    )
  )
  st <- subset(st, long >= -113.5 & long <= -110.5 & lat >= 34.60 & lat <= 38)
  mid <- ext[ext$station == "Warm Springs Canyon", ]
  stopifnot(nrow(mid) == 1L, abs(mid$lat - 36.70) < 1e-8)
  sec <- data.frame(
    long = sort(unique(round(c(seq(-113.5, -110.5, by = .001), st$long), 7))),
    lat = mid$lat
  )
  grid <- expand.grid(long = seq(-113.52, -110.48, by = .02), lat = seq(34.58, 38.02, by = .02))
  list(
    points = st,
    sec = sec,
    grid = grid,
    ext = ext,
    at = rbind(sec, grid, ext[c("long", "lat")])
  )
}

az_report <- function(az, P) {
  stopifnot(nrow(P) == nrow(az$at), identical(colnames(P), us_methods), all(is.finite(P)))
  save_part <- function(d, name) {
    write.csv(
      d,
      file.path("results", paste0(name, ".csv")),
      row.names = FALSE,
      fileEncoding = "UTF-8"
    )
  }
  i <- seq_len(nrow(az$sec))
  j <- length(i) + seq_len(nrow(az$grid))
  k <- length(i) + length(j) + seq_len(nrow(az$ext))
  save_part(az$points, "AZ_points")
  save_part(data.frame(az$sec, P[i, , drop = FALSE], check.names = FALSE), "section_Warm_Springs")
  save_part(data.frame(az$grid, P[j, , drop = FALSE], check.names = FALSE), "AZ_surface")
  save_part(data.frame(az$ext, P[k, , drop = FALSE], check.names = FALSE), "AZ_stations")
}

akr_us <- function() {
  suppressPackageStartupMessages(library(mgcv))

  read_us <- function() {
    raw <- input_csv("NOAA_20210215_US.csv", colClasses = c(id = "character"))
    state <- ifelse(
      grepl(", [A-Z][A-Z] US$", raw$name),
      sub("^.*, ([A-Z][A-Z]) US$", "\\1", raw$name),
      ""
    )
    use <- with(
      raw,
      date == "2021-02-15" &
        nobs == 24 &
        is.finite(temp_F) &
        temp_F != 9999.9 &
        is.finite(lon) &
        is.finite(lat) &
        lon >= -125 &
        lon <= -66 &
        lat >= 24 &
        lat <= 50
    ) &
      state %in% c(setdiff(state.abb, c("AK", "HI")), "DC")
    s <- raw[which(use), ]
    b <- aggregate(
      temp ~ long + lat,
      data = data.frame(temp = s$temp_F, long = s$lon, lat = s$lat),
      FUN = mean
    )
    b <- b[c("long", "lat", "temp")]
    stopifnot(nrow(s) == 2147L, nrow(b) == 2145L, all(complete.cases(b)), !anyDuplicated(b[1:2]))
    b
  }

  spline_at <- function(model, pts) {
    assist_tp_predict(model, as.matrix(pts[c("long", "lat")]))
  }

  # Evaluate the Hessian norm on the integration grid.
  akrr_diff_rows <- function(z, axis, order) {
    m <- length(axis)
    steps <- diff(axis)
    h <- mean(steps)
    if (m < 3L || nrow(z) != m || !is.finite(h) || h <= 0 || any(abs(steps - h) > 1e-08 * h)) {
      stop("Derivatives require at least three equally spaced increasing coordinates.")
    }
    i <- seq.int(2L, m - 1L)
    out <- matrix(0, m, ncol(z))
    if (order == 1L) {
      out[i, ] <- (z[i + 1L, , drop = FALSE] - z[i - 1L, , drop = FALSE]) /
        (2 *
          h)
      out[1L, ] <- (-3 * z[1L, ] + 4 * z[2L, ] - z[3L, ]) / (2 * h)
      out[m, ] <- (3 * z[m, ] - 4 * z[m - 1L, ] + z[m - 2L, ]) / (2 * h)
    } else {
      out[i, ] <- (z[i + 1L, , drop = FALSE] -
        2 * z[i, , drop = FALSE] +
        z[
          i -
            1L,
          ,
          drop = FALSE
        ]) /
        h^2
      if (m >= 4L) {
        out[1L, ] <- (2 * z[1L, ] - 5 * z[2L, ] + 4 * z[3L, ] - z[4L, ]) / h^2
        out[m, ] <- (2 * z[m, ] - 5 * z[m - 1L, ] + 4 * z[m - 2L, ] - z[m - 3L, ]) / h^2
      } else {
        out[1L, ] <- out[m, ] <- out[2L, ]
      }
    }
    out
  }
  pilot_grid <- function(train, mdl, ng = 20L) {
    u <- seq(min(train$long), max(train$long), length.out = ng)
    v <- seq(min(train$lat), max(train$lat), length.out = ng)
    g <- expand.grid(long = u, lat = v)
    z <- matrix(spline_at(mdl, g), ng, ng)
    xx <- akrr_diff_rows(z, u, 2L)
    yy <- t(akrr_diff_rows(t(z), v, 2L))
    xy <- t(akrr_diff_rows(t(akrr_diff_rows(z, u, 1L)), v, 1L))
    pf <- as.vector(sqrt(xx^2 + 2 * xy^2 + yy^2))
    U <- as.matrix(g)
    stopifnot(all(is.finite(pf)), mean(pf) > 0)
    list(U = U, w = pf, pilot = as.vector(z))
  }

  model_us <- function(train, ng = 20L) {
    mdl <- assist_tp_fit(as.matrix(train[c("long", "lat")]), train$temp)
    G <- pilot_grid(train, mdl, ng)
    X <- as.matrix(train[c("long", "lat")])
    K <- gram_all(X, G$U, G$w)
    fits <- lapply(K, ridge, y = train$temp)
    rm(K)
    scores <- data.frame(
      method = names(fits),
      do.call(
        rbind,
        lapply(fits, function(r) unlist(r[c("df", "tau", "ridge_shift", "at_lower", "gcv")]))
      ),
      row.names = NULL
    )
    best <- scores$method[which.min(scores$gcv)]
    stopifnot(best %in% c("C1", "C2", "C3"))

    list(X = X, mdl = mdl, G = G, fits = fits, best = best, scores = scores)
  }
  predict_us <- function(m, pts, all_types = TRUE) {
    keys <- if (all_types) {
      names(m$fits)
    } else {
      m$best
    }
    P <- ball_predict(m$X, as.matrix(pts[c("long", "lat")]), m$G$U, m$G$w, m$fits[keys])
    P <- cbind(P, `GCV-selected` = P[, m$best])
    stopifnot(all(is.finite(P)))
    P
  }

  batched <- function(x, fun, size = 500L) {
    ix <- seq_len(nrow(x))
    unlist(
      lapply(split(ix, ceiling(ix / size)), function(i) as.numeric(fun(x[i, , drop = FALSE]))),
      use.names = FALSE
    )
  }
  fit_ps <- function(formula, data) {
    has_converged <- function(model) {
      isTRUE(model$converged) && identical(model$outer.info$conv, "full convergence")
    }
    model <- mgcv::gam(formula, data = data, method = "REML")
    if (!has_converged(model)) {
      model <- mgcv::gam(formula, data = data, method = "REML", optimizer = c("outer", "bfgs"))
    }
    if (!has_converged(model)) {
      stop("AdaptivePS did not converge under REML.")
    }
    model
  }

  krls_lower_bound <- local({
    prev <- NULL
    function(x, sigma) {
      if (!is.null(prev) && identical(x, prev$x) && identical(sigma, prev$sigma)) {
        return(prev$L)
      }
      z <- scale(x, center = colMeans(x), scale = apply(x, 2L, stats::sd))
      G <- exp(-as.matrix(stats::dist(z))^2 / sigma)
      e <- eigen(G, symmetric = TRUE, only.values = TRUE)$values
      if (min(e) < -100 * .Machine$double.eps * nrow(G) * max(e)) {
        stop("Unexpected negative eigenvalue in the Gaussian Gram matrix.")
      }
      e <- pmax(e, 0)
      q <- which.min(abs(e - max(e) / 1000))
      L <- .Machine$double.eps
      while (sum(e / (e + L)) > q) {
        L <- L + 0.05
      }
      prev <<- list(x = x, sigma = sigma, L = L)
      L
    }
  })

  predict_benchmarks <- function(train, at, pilot) {
    X <- as.matrix(train[c("long", "lat")])
    A <- as.matrix(at[c("long", "lat")])
    colnames(X) <- colnames(A) <- c("x1", "x2")
    y <- train$temp
    dat <- data.frame(X, y = y)
    new <- as.data.frame(A)

    ps <- fit_ps(y ~ s(x1, x2, bs = "ad", k = c(8, 8), m = c(3, 3)), dat)
    ss <- gss::ssanova(y ~ x1 * x2, data = dat, method = "v", alpha = 1, seed = 123L)

    kr <- KRLS::krls(
      X = X,
      y = y,
      sigma = 2,
      whichkernel = "gaussian",
      derivative = FALSE,
      vcov = FALSE,
      print.level = 0,
      L = krls_lower_bound(X, 2),
      cat_columns = integer(0),
      approx = "none",
      lambda_method = "loo"
    )
    pred <- cbind(
      AdaptivePS = batched(new, function(a) predict(ps, newdata = a)),
      SSANOVA = batched(new, function(a) predict(ss, newdata = a)),
      GaussianKRLS = batched(A, function(a) predict(kr, newdata = a)$fit, 300L)
    )
    rm(kr)
    pred <- cbind(pred, "ThinPlate" = assist_tp_predict(pilot, A))
    stopifnot(nrow(pred) == nrow(at), all(is.finite(pred)))
    pred
  }

  nearest_km <- function(a, d) {
    unit_xyz <- function(b) {
      u <- b$long * pi / 180
      v <- b$lat * pi / 180
      cbind(cos(v) * cos(u), cos(v) * sin(u), sin(v))
    }
    x <- unit_xyz(d)
    batched(unit_xyz(a), function(b) {
      u <- tcrossprod(b, x)
      6371.0088 *
        acos(pmin(1, pmax(-1, u[cbind(seq_len(nrow(b)), max.col(u, ties.method = "first"))])))
    })
  }
  store <- function(a, key) {
    write.csv(a, file.path("results", paste0(key, ".csv")), row.names = FALSE, na = "")
  }

  # Predict at stations, on the map and along the same transect.
  surface_us <- function(key, d, a) {
    g <- expand.grid(long = seq(-125, -66, by = 0.2), lat = seq(24, 50, by = 0.2))
    land <- which(in_land(borders_us(), as.matrix(g)))
    use <- land[nearest_km(g[land, ], d) <= 200]
    az <- arizona_design(d)
    pts <- rbind(g[use, ], az$at)
    P <- predict_us(a$model, pts, FALSE)[, "GCV-selected", drop = FALSE]
    stations <- a$P

    message("Fitting the US comparison methods.")
    all_pts <- rbind(d[c("long", "lat")], pts)
    extra <- predict_benchmarks(d, all_pts, a$model$mdl)
    train_rows <- seq_len(nrow(d))
    stations <- cbind(stations, extra[train_rows, , drop = FALSE])
    P <- cbind(P, extra[-train_rows, , drop = FALSE])[, us_methods, drop = FALSE]
    stations <- stations[, c("C1", "C2", "C3", us_methods), drop = FALSE]
    stopifnot(
      nrow(P) == nrow(pts),
      all(is.finite(P)),
      nrow(stations) == nrow(d),
      all(is.finite(stations))
    )
    store(data.frame(d, stations, check.names = FALSE), paste0(key, "_full"))
    for (name in colnames(P)) {
      g[[name]] <- NA_real_
      g[[name]][use] <- P[seq_along(use), name]
    }
    store(g, paste0(key, "_grid"))
    az_report(az, tail(P, nrow(az$at)))
    invisible(NULL)
  }

  d <- read_us()
  m <- model_us(d)
  P <- predict_us(m, d)
  stopifnot(
    max(abs(P[, names(m$fits)] - sapply(m$fits, "[[", "fit"))) < 1e-4,
    max(abs(spline_at(m$mdl, d) - m$mdl$fit)) < 0.01
  )
  store(
    data.frame(n = nrow(d), selected = m$best, initial = "ThinPlate", m$scores),
    "tuning_full"
  )
  surface_us("Daily", d, list(model = m, P = P))
  m$best
}
