suppressPackageStartupMessages(library(assist))
suppressPackageStartupMessages(library(mgcv))
# Construct equally weighted Fibonacci nodes.
fib <- function(m) {
  k <- seq_len(m) - 1L
  z <- 1 - 2 * (k + 0.5) / m
  a <- pi * (3 - sqrt(5)) * k
  r <- sqrt(1 - z * z)
  cbind(r * cos(a), r * sin(a), z)
}

batched <- function(x, fun, size = 750L) {
  ix <- seq_len(nrow(x))
  unlist(
    lapply(split(ix, ceiling(ix / size)), function(i) as.numeric(fun(x[i, , drop = FALSE]))),
    use.names = FALSE
  )
}

cart <- function(a) data.frame(x1 = a[, 1], x2 = a[, 2], x3 = a[, 3])
predict_initial <- function(mdl, z) {
  (sphere_at(z, mdl) - mdl$mu) / mdl$sy
}

# Estimate the spherical Hessian along four great-circle directions.
derivatives <- function(mdl, U, fun = predict_initial, h = 5 * rad) {
  lo <- atan2(U[, 2], U[, 1])
  la <- asin(U[, 3])
  E <- cbind(-sin(lo), cos(lo), 0)
  N <- cbind(-sin(la) * cos(lo), -sin(la) * sin(lo), cos(la))
  center <- fun(mdl, U)
  D <- function(v) {
    (fun(mdl, cos(h) * U + sin(h) * v) -
      2 * center +
      fun(
        mdl,
        cos(h) *
          U -
          sin(h) * v
      )) /
      h^2
  }
  data.frame(H_EE = D(E), H_EN = (D((E + N) / sqrt(2)) - D((E - N) / sqrt(2))) / 2, H_NN = D(N))
}

roughness <- function(H, mixed = 2) with(H, sqrt(H_EE^2 + mixed * H_EN^2 + H_NN^2))
# Fit the spherical spline once for both initialization and comparison.
world_sphere <- function(d) {
  X <- get_geo(d)
  mu <- mean(d$temp)
  sy <- sd(d$temp)
  dat <- ll(X)
  dat$y <- (d$temp - mu) / sy
  stopifnot(identical(sphere, assist::sphere))
  fit <- assist::ssr(y ~ 1, rk = sphere(cbind(lon, lat)), data = dat)
  list(
    X = X,
    mu = mu,
    sy = sy,
    fit = mu + sy * as.numeric(fit$fit),
    df = as.numeric(fit$df),
    lambda = as.numeric(fit$lambda),
    c = drop(fit$coef$c),
    d = drop(fit$coef$d)
  )
}

world_akr <- function(d, nodes = 400L, initial = world_sphere(d)) {
  X <- get_geo(d)
  mu <- mean(d$temp)
  sy <- sd(d$temp)
  y <- (d$temp - mu) / sy
  U <- fib(nodes)
  stopifnot(
    identical(X, initial$X),
    identical(mu, initial$mu),
    identical(sy, initial$sy),
    length(initial$fit) == length(y)
  )
  H <- derivatives(initial, U, fun = predict_initial)
  stopifnot(all(is.finite(as.matrix(H))))
  w <- roughness(H)
  message("  AKR  ", nodes, " spherical integration nodes")
  K <- gram_all(X, U, w)
  fits <- list()
  for (j in seq_len(3L)) {
    key <- names(K)[j]
    message("  ", key, "  GCV ...")
    fits[[key]] <- ridge(K[[j]], y, spherical = TRUE)
    K[j] <- list(NULL)
    invisible(gc())
  }
  best <- names(fits)[which.min(vapply(fits, function(z) z$gcv, numeric(1)))]
  p <- list(
    X = X,
    U = U,
    w = w,
    mu = mu,
    sy = sy,
    best = best,
    fit = mu + sy * fits[[best]]$fit,
    df = fits[[best]]$df,
    fits = fits,
    H = H,
    initial_method = "SphericalSpline"
  )
  stopifnot(max(abs(ball_predict(X, X, U, w, fits) - sapply(fits, '[[', 'fit'))) < 1e-5)
  message("  GCV selected ", best)
  p
}

akr_at <- function(A, a) a$mu + a$sy * drop(ball_predict(a$X, A, a$U, a$w, a$fits[a$best]))
sphere_at <- function(A, s) {
  z <- as.matrix(ll(s$X))
  s$mu + s$sy * (s$d + batched(as.matrix(ll(A)), function(g) assist::sphere(g, z) %*% s$c, 350L))
}

# Preserve unit-sphere chord lengths in a local copy of the KRLS routines.
gc_xyz <- function(d) {
  la <- d$lat * pi / 180
  lo <- d$lon * pi / 180
  cbind(x = cos(la) * cos(lo), y = cos(la) * sin(lo), z = sin(la))
}

chord_sq <- function(A, B) {
  D <- tcrossprod(A, B)
  D[D > 1] <- 1
  D[D < -1] <- -1
  2 * (1 - D)
}

gc_fit <- function(X, y) {
  X <- as.matrix(X)
  stopifnot(nrow(X) == length(y), ncol(X) == 3L, max(abs(rowSums(X^2) - 1)) < 1e-10)
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    {
      do.call(RNGkind, as.list(old_kind))
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(list = ".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(1234L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  ns <- asNamespace("KRLS")
  env <- new.env(parent = ns)
  for (nm in c("krls", "b_maxvarK", ".fit_krls_nystrom")) {
    f <- get(nm, envir = ns, inherits = FALSE)
    environment(f) <- env
    env[[nm]] <- f
  }
  ctr <- colMeans(X)
  sc <- apply(X, 2L, sd)
  restore <- function(Xs) {
    raw <- sweep(sweep(Xs, 2, sc, "*"), 2, ctr, "+")
    stopifnot(max(abs(rowSums(raw^2) - 1)) < 1e-10)
    raw / sqrt(rowSums(raw^2))
  }
  D2 <- chord_sq(X, X)
  diag(D2) <- 0
  env$gausskernel <- function(X, sigma) {
    stopifnot(max(abs(restore(X) - baseX)) < 1e-10)
    exp(-D2 / sigma)
  }
  baseX <- X
  env$.gauss_cross_kernel <- function(A, B, sigma) {
    d2 <- chord_sq(restore(A), restore(B))
    if (identical(A, B)) {
      diag(d2) <- 0
    }
    exp(-d2 / sigma)
  }
  invisible(capture.output(fit <- env$krls(X = X, y = y)))
  stopifnot(fit$approx == "nystrom", fit$nystrom_m == 500L, fit$lambda_method == "loo")
  id <- fit$landmark_indices
  W <- exp(-D2[id, id] / fit$sigma)
  e <- eigen(W, symmetric = TRUE, only.values = TRUE)$values
  list(
    params = data.frame(
      KRLS = as.character(packageVersion("KRLS")),
      n = nrow(X),
      sigma_chord2 = fit$sigma,
      kernel_distance = "unit_sphere_chord",
      lambda = fit$lambda,
      lambda_method = fit$lambda_method,
      approx = fit$approx,
      seed = 1234L,
      nystrom_m = length(id),
      landmark_method = fit$landmark_method,
      W_min_eigenvalue = min(e),
      W_negative_below_minus_1e_8 = sum(e < -1e-8),
      W_floored = fit$floored_count,
      trace_H = sum(fit$Sigma2 / (fit$Sigma2 + fit$lambda))
    ),
    fitted = as.numeric(fit$fitted),
    anchor = X[id, , drop = FALSE],
    id = id,
    alpha = as.numeric(fit$coeffs),
    sy = sd(y),
    mu = mean(y)
  )
}

gc_predict <- function(A, obj) {
  batched(
    A,
    function(pts) {
      K <- exp(-chord_sq(pts, obj$anchor) / obj$params$sigma_chord2)
      drop(obj$mu + obj$sy * (K %*% obj$alpha))
    },
    size = 350L
  )
}

world_predict <- function(x, a, s, o) {
  z <- cbind(
    "GCV-selected" = akr_at(x, a),
    GaussianKRLS = gc_predict(x, o),
    SphericalSpline = sphere_at(x, s)
  )
  stopifnot(nrow(z) == nrow(x), all(is.finite(z)))
  z
}
