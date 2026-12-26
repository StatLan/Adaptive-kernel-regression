# Tables 1-2. Keep training, integration and evaluation points separate.
AKRR_SETTINGS <- list(
  cases = c("case1", "case2"),
  sizes = c(100L, 200L, 300L),
  n_sim = 100L,
  figure_n = c(case1 = 200L, case2 = 300L),
  figure_id = c(case1 = 17L, case2 = 93L),
  noise_sd = 0.1,
  seed = 123L,
  seed_offset = c(case1 = 0, case2 = 900000000),
  peak = list(A = 1, k = 75, center = c(0.5, -0.5)),
  window_2d = list(x1 = c(-1, 1), x2 = c(-1, 1)),
  eval_1d = 1000L,
  eval_2d = c(100L, 100L),
  grid_1d = 100L,
  grid_2d = c(20L, 20L),
  tau_grid = NULL,
  methods_1d = c(
    "ThinPlate",
    "SSANOVA",
    "GaussianKRLS",
    "AdaptivePS",
    "Cubic",
    "Lokern",
    "DDASS"
  ),
  methods_2d = c("ThinPlate", "SSANOVA", "GaussianKRLS", "AdaptivePS"),
  output_dir = "results/simulation"
)

MODEL_SETTINGS <- list(
  ssanova_alpha = 1,
  ssanova_seed = 123L,
  gaussian_sigma = NULL
)

run_akrr_experiments <- function(
  output_dir = AKRR_SETTINGS$output_dir,
  sizes = AKRR_SETTINGS$sizes,
  n_sim = AKRR_SETTINGS$n_sim,
  seed = AKRR_SETTINGS$seed,
  interval = AKRR_SETTINGS$window_2d,
  cases = AKRR_SETTINGS$cases
) {
  unknown <- setdiff(cases, names(akrr_examples))
  if (!is.character(cases) || !length(cases) || anyDuplicated(cases) || length(unknown)) {
    stop("Choose unique cases from ", paste(names(akrr_examples), collapse = ", "))
  }
  runs <- list()
  for (case in cases) {
    run <- simulate_akrr(case, sizes = sizes, n_sim = n_sim, seed = seed, interval = interval)
    runs[[case]] <- run
    message(case, ": grid MSE x 100, mean (SD) over ", n_sim, " replicates")
    print(akrr_comparison_table(run$summary), row.names = FALSE)
  }
  print(gcv_results(runs)[c("case", "n", "B", "C1", "C2", "C3", "MSE_x100")], row.names = FALSE)
  export_akrr_tables(runs, output_dir)
  invisible(runs)
}

# Generate a common random sample for all methods in each replicate.
peak_centers <- function(p = AKRR_SETTINGS$peak) {
  list(p$center, -p$center)
}

peak_value <- function(z, p = AKRR_SETTINGS$peak) {
  sum(vapply(
    peak_centers(p),
    function(mu) {
      p$A * exp(-p$k * ((z[1L] - mu[1L])^2 + (z[2L] - mu[2L])^2))
    },
    numeric(1L)
  ))
}

akrr_examples <- list(
  case1 = list(d = 1L, f = function(x) 0.3 * cos(2 * pi * x) + (4 * x - floor(4 * x))),
  case2 = list(d = 2L, f = peak_value)
)

akrr_design <- function(n, d, interval = AKRR_SETTINGS$window_2d) {
  if (d == 1L) {
    return(matrix(sort(runif(n)), ncol = 1L, dimnames = list(NULL, "x1")))
  }
  bounds <- akrr_window(interval)
  cbind(
    x1 = runif(n, bounds[[1]][1], bounds[[1]][2]),
    x2 = runif(n, bounds[[2]][1], bounds[[2]][2])
  )
}

akrr_sample <- function(
  case,
  n,
  replicate,
  seed = AKRR_SETTINGS$seed,
  interval = AKRR_SETTINGS$window_2d,
  noise_sd = AKRR_SETTINGS$noise_sd
) {
  offset <- unname(AKRR_SETTINGS$seed_offset[case])
  stopifnot(
    length(offset) == 1L,
    is.finite(offset),
    n >= 5,
    n < 10000,
    replicate >= 1,
    replicate <= 10000,
    n == floor(n),
    replicate == floor(replicate),
    is.finite(seed),
    seed == floor(seed)
  )
  draw_seed <- as.integer((as.double(seed) + offset + n * 10000 + replicate - 1) %% 2147483647)
  set.seed(draw_seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  spec <- akrr_examples[[case]]
  x <- akrr_design(n, spec$d, interval)
  truth <- apply(x, 1L, spec$f)
  y <- truth + rnorm(n, sd = noise_sd)
  list(x = x, truth = truth, y = y, draw_seed = draw_seed)
}

select_benchmarks <- function(benchmarks, dimension) {
  catalog <- akrr_method_catalog()
  available <- catalog$method[grepl(as.character(dimension), catalog$dimension, fixed = TRUE)]
  if (is.null(benchmarks)) {
    benchmarks <- available
  }
  if (any(!benchmarks %in% available) || anyDuplicated(benchmarks)) {
    stop("Choose methods from ", paste(available, collapse = ", "), ". Do not repeat a method.")
  }
  pkgs <- unique(catalog$package[match(benchmarks, catalog$method)])
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Missing R packages: ",
      paste(missing, collapse = ", "),
      ". Use benchmarks = character(0) to fit AKR alone."
    )
  }
  if (
    "GaussianKRLS" %in%
      benchmarks &&
      package_version(getNamespaceVersion("KRLS")) != package_version("1.7-1")
  ) {
    stop("KRLS 1.7-1 is required. Run setup.R and restart R.")
  }
  benchmarks
}

akrr_method_label <- function(type) {
  labels <- c(type1 = "C1", type2 = "C2", type3 = "C3", auto = "GCV-selected")
  out <- as.character(type)
  use <- out %in% names(labels)
  out[use] <- unname(labels[out[use]])
  out
}

fit_simulation_kernels <- function(x, y, spec, N, tau_grid, interval) {
  fit <- adaptive_kernel_regression(
    x,
    y,
    N = N,
    d = spec$d,
    type = "auto",
    tau_grid = tau_grid,
    interval = interval
  )
  chosen <- fit$comparison[fit$comparison$type == fit$type, , drop = FALSE]
  chosen$type <- "auto"
  fit$comparison <- rbind(fit$comparison, chosen)
  fit$comparison$selected_type <- c(rep(NA_character_, 3L), fit$type)
  fit$comparison$status <- "ok"
  fit$comparison$note <- ""
  fit$fitted_by_type <- cbind(fit$fitted_by_type, auto = fit$fitted.values)
  fit
}

# Estimate weights from the noisy sample and score on the fixed grid.
simulate_akrr <- function(
  case = "case2",
  sizes = AKRR_SETTINGS$sizes,
  n_sim = AKRR_SETTINGS$n_sim,
  seed = AKRR_SETTINGS$seed,
  interval = AKRR_SETTINGS$window_2d,
  N = NULL,
  tau_grid = AKRR_SETTINGS$tau_grid,
  benchmarks = NULL,
  noise_sd = AKRR_SETTINGS$noise_sd,
  replicate_ids = seq_len(n_sim),
  figure_n = AKRR_SETTINGS$figure_n[[case]],
  figure_id = AKRR_SETTINGS$figure_id[[case]],
  progress = interactive()
) {
  case <- match.arg(case, names(akrr_examples))
  if (
    !length(sizes) ||
      anyDuplicated(sizes) ||
      any(!is.finite(sizes)) ||
      any(sizes < 5L | sizes != floor(sizes)) ||
      length(n_sim) != 1L ||
      !is.finite(n_sim) ||
      n_sim < 1L ||
      n_sim != floor(n_sim)
  ) {
    stop("Sample sizes must be distinct integers >= 5 and n_sim must be a positive integer.")
  }
  spec <- akrr_examples[[case]]
  if (!is.numeric(noise_sd) || length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0) {
    stop("noise_sd must be finite and nonnegative.")
  }
  if (is.null(N)) {
    N <- if (spec$d == 1L) AKRR_SETTINGS$grid_1d else AKRR_SETTINGS$grid_2d
  }
  if (is.null(benchmarks)) {
    benchmarks <- if (spec$d == 1L) AKRR_SETTINGS$methods_1d else AKRR_SETTINGS$methods_2d
  }
  benchmarks <- select_benchmarks(benchmarks, spec$d)
  methods <- list(estimated = c("type1", "type2", "type3", "auto"))
  if (length(benchmarks)) {
    methods$benchmark <- benchmarks
  }
  if (
    !length(replicate_ids) ||
      anyDuplicated(replicate_ids) ||
      any(replicate_ids < 1 | replicate_ids > n_sim | replicate_ids != floor(replicate_ids))
  ) {
    stop("Replicate IDs must be unique integers in 1:n_sim.")
  }
  eva <- evaluation_grid(case, interval)
  illustration <- NULL
  eval_index <- NULL
  rows <- points <- vector("list", length(sizes) * length(replicate_ids))
  at <- 0L
  for (n in sizes) {
    for (b in replicate_ids) {
      at <- at + 1L
      a <- akrr_sample(case, n, b, seed, interval, noise_sd)
      x <- a$x
      keep <- n == figure_n && b == figure_id && length(benchmarks) > 0L
      scores <- values <- list()
      for (src in names(methods)) {
        fit <- if (src == "benchmark") {
          akrr_benchmarks(x, a$y, benchmarks, eva$x, check = (b == 1L), keep_models = keep)
        } else {
          fit_simulation_kernels(
            x,
            a$y,
            spec,
            N,
            tau_grid,
            if (spec$d == 1L) c(0, 1) else interval
          )
        }
        if (src != "benchmark") {
          if (is.null(eval_index)) {
            eval_index <- make_eval_index(akrr_points(fit$u_grid, fit$d), eva$x)
          }
          fit$grid_by_type <- akrr_eval_all(fit, eva$x, eval_index, check = (b == 1L))
          fit$comparison$outside_gss <- 0L
        }
        scores[[src]] <- data.frame(
          case = case,
          n = n,
          replicate = b,
          draw_seed = a$draw_seed,
          source = src,
          akrr_sim_scores(fit, a$truth, eva$truth),
          row.names = NULL
        )
        if (keep && src == "estimated") {
          selected_fit <- fit
        }
        if (keep && src == "benchmark") {
          illustration <- figure_data(case, a, selected_fit, fit, eva)
          rm(selected_fit)
        }
        pred <- fit$fitted_by_type[, methods[[src]], drop = FALSE]
        colnames(pred) <- akrr_method_label(colnames(pred))
        values[[src]] <- pred
      }
      rows[[at]] <- do.call(rbind, unname(scores))
      points[[at]] <- data.frame(
        case = case,
        n = n,
        replicate = b,
        draw_seed = a$draw_seed,
        i = seq_len(n),
        x1 = x[, 1],
        x2 = if (ncol(x) == 2L) x[, 2] else NA_real_,
        truth = a$truth,
        observed = a$y,
        do.call(cbind, unname(values)),
        check.names = FALSE,
        row.names = NULL
      )
      if (progress && (b %% 10 == 0 || b == replicate_ids[1])) {
        message(case, "  n=", n, "  b=", b, "/", n_sim)
      }
    }
  }
  ans <- akrr_collect(do.call(rbind, rows), do.call(rbind, points))
  ans$illustration <- illustration
  ans$eval_grid <- data.frame(eva$x, truth = eva$truth)
  ans
}

akrr_collect <- function(draws, pointwise) {
  rownames(draws) <- rownames(pointwise) <- NULL
  sizes <- unique(draws$n)
  sources <- unique(draws$source)
  types <- c("auto", "type1", "type2", "type3")
  benchmarks <- unique(draws$type[draws$source == "benchmark"])
  B <- length(unique(draws$replicate))
  stopifnot(
    length(unique(draws$case)) == 1L,
    !anyDuplicated(draws[c("n", "replicate", "source", "type")]),
    all(table(draws$n, draws$replicate) > 0),
    nrow(pointwise) == sum(sizes) * B
  )
  summary <- summarize_replicates(draws, sizes, sources, types, benchmarks, B)
  summary$method <- akrr_method_label(summary$type)
  draws$method <- akrr_method_label(draws$type)
  gcv <- summarize_gcv_selection(draws, summary)
  list(
    summary = summary,
    replicates = draws,
    pointwise = pointwise,
    gcv_summary = gcv$summary,
    gcv_replicates = gcv$replicates
  )
}

akrr_points <- function(x, d) {
  if (length(d) != 1L || !(d %in% 1:2)) {
    stop("Use d = 1 or 2.")
  }
  if (is.null(dim(x))) {
    if (d == 2L && length(x) != 2L) {
      stop("Supply a two-column matrix or data frame.")
    }
    x <- matrix(x, ncol = d)
  } else {
    x <- as.matrix(x)
  }
  if (!is.numeric(x) || ncol(x) != d || nrow(x) == 0L || any(!is.finite(x))) {
    stop("Supply finite coordinates with one point per row.")
  }
  storage.mode(x) <- "double"
  unname(x)
}

akrr_window <- function(interval) {
  if (is.numeric(interval) && is.null(dim(interval))) {
    interval <- list(interval, interval)
  }
  if (!is.list(interval) || length(interval) != 2L) {
    stop("Specify a common interval or a list of two intervals.")
  }
  if (!is.null(names(interval))) {
    if (!setequal(names(interval), c("x1", "x2"))) {
      stop("Name the intervals x1 and x2.")
    }
    interval <- interval[c("x1", "x2")]
  }
  valid <- vapply(
    interval,
    function(r) is.numeric(r) && length(r) == 2L && all(is.finite(r)) && r[1L] < r[2L],
    logical(1L)
  )
  if (!all(valid)) {
    stop("Each interval requires two finite increasing endpoints.")
  }
  interval
}

# Use k/N on the unit interval and include both endpoints in two dimensions.
akrr_grid <- function(x, N, interval = NULL) {
  d <- ncol(x)
  if (
    !is.numeric(N) ||
      !(length(N) %in% c(1L, d)) ||
      any(!is.finite(N)) ||
      any(N < 2 | N != floor(N))
  ) {
    stop("Use integer grid sizes >= 2.")
  }
  bounds <- apply(x, 2L, range)
  if (!is.null(interval) && d == 1L) {
    if (
      !is.numeric(interval) ||
        length(interval) != 2L ||
        any(!is.finite(interval)) ||
        interval[1] >= interval[2]
    ) {
      stop("The bounds must be finite and increasing.")
    }
    bounds[, 1L] <- interval
  }
  if (!is.null(interval) && d == 2L) {
    bounds <- do.call(cbind, akrr_window(interval))
  }
  if (any(bounds[2L, ] <= bounds[1L, ])) {
    stop("Each coordinate needs a positive range.")
  }
  if (d == 1L) {
    axis <- if (all(bounds[, 1L] == c(0, 1))) {
      seq_len(N) / N
    } else {
      seq(bounds[1L, 1L], bounds[2L, 1L], length.out = N)
    }
    return(list(axes = list(axis), nodes = matrix(axis, ncol = 1L)))
  }
  counts <- rep_len(N, 2L)
  axes <- lapply(1:2, function(j) seq(bounds[1L, j], bounds[2L, j], length.out = counts[j]))
  nodes <- as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE))
  list(axes = axes, nodes = unname(nodes))
}

akrr_diff_rows <- function(z, axis, order) {
  m <- length(axis)
  steps <- diff(axis)
  h <- mean(steps)
  if (m < 3L || nrow(z) != m || !is.finite(h) || h <= 0 || any(abs(steps - h) > 1e-8 * h)) {
    stop("Differences require at least three equally spaced increasing points.")
  }
  i <- seq.int(2L, m - 1L)
  out <- matrix(0, m, ncol(z))
  if (order == 1L) {
    out[i, ] <- (z[i + 1L, , drop = FALSE] - z[i - 1L, , drop = FALSE]) / (2 * h)
    out[1L, ] <- (-3 * z[1L, ] + 4 * z[2L, ] - z[3L, ]) / (2 * h)
    out[m, ] <- (3 * z[m, ] - 4 * z[m - 1L, ] + z[m - 2L, ]) / (2 * h)
  } else {
    out[i, ] <- (z[i + 1L, , drop = FALSE] -
      2 * z[i, , drop = FALSE] +
      z[i - 1L, , drop = FALSE]) /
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

akrr_hessian <- function(z, axes) {
  xx <- akrr_diff_rows(z, axes[[1L]], 2L)
  yy <- t(akrr_diff_rows(t(z), axes[[2L]], 2L))
  dx <- akrr_diff_rows(z, axes[[1L]], 1L)
  xy <- t(akrr_diff_rows(t(dx), axes[[2L]], 1L))
  list(Pf = sqrt(xx^2 + 2 * xy^2 + yy^2), f_xx = xx, f_xy = xy, f_yy = yy)
}

# Evaluate the spline derivatives on the integration grid.
akrr_curvature <- function(x, y, grid) {
  d <- ncol(x)
  if (!requireNamespace("assist", quietly = TRUE)) {
    stop("Install assist for the pilot spline.")
  }
  if (d == 1L) {
    t <- x[, 1L]
    u <- grid$axes[[1L]]
    if (length(unique(t)) < 4L) {
      stop("The cubic spline requires at least four distinct values.")
    }
    if (any(c(t, u) < 0 | c(t, u) > 1)) {
      stop("The cubic spline requires inputs in [0, 1].")
    }
    fit <- fit_cubic(x, data.frame(x1 = t, y = y))$model
    k2 <- function(z) ((z - 0.5)^2 - 1 / 12) / 2
    d2 <- matrix(k2(t), nrow = length(u), ncol = length(t), byrow = TRUE) -
      k2(abs(outer(u, t, "-")))
    second <- drop(d2 %*% as.numeric(fit$coef$c))
    second[u <= min(t) | u >= max(t)] <- 0
    Pf <- abs(second)
  } else {
    q <- qr(cbind(1, x))
    if (q$rank < 3L) {
      stop("The thin-plate spline needs noncollinear points.")
    }
    dat <- data.frame(x1 = x[, 1L], x2 = x[, 2L], y = y)
    fit <- fit_thinplate(x, dat)$model
    beta <- qr.resid(q, as.numeric(fit$coef$c)) / nrow(x)
    affine <- qr.coef(q, as.numeric(fit$fit) - drop(assist::tp.pseudo(x) %*% beta))
    values <- cbind(1, grid$nodes) %*% affine + assist::tp.pseudo(grid$nodes, x) %*% beta
    z <- matrix(values, nrow = length(grid$axes[[1L]]))
    Pf <- as.vector(akrr_hessian(z, grid$axes)$Pf)
  }
  if (length(Pf) != nrow(grid$nodes) || any(!is.finite(Pf))) {
    stop("Invalid curvature of the pilot spline.")
  }
  Pf
}

akrr_dist2 <- function(points, center) {
  v <- (points[, 1L] - center[1L])^2
  if (ncol(points) == 2L) {
    v <- v + (points[, 2L] - center[2L])^2
  }
  v
}

akrr_radii <- function(nodes, i) {
  r2 <- akrr_dist2(nodes, nodes[i, ])
  ord <- order(r2, method = "radix")
  ord <- ord[ord != i]
  list(ord = ord, radii = r2[ord] + 64 * .Machine$double.eps * max(r2))
}

# Accumulate weights for closed balls containing both inputs.
akrr_kernels <- function(left, right, nodes, pf, types) {
  m <- nrow(nodes)
  if (m < 2L || length(pf) != m || any(!is.finite(pf)) || any(pf < 0)) {
    stop("Supply at least two nodes and one finite nonnegative weight per node.")
  }
  nr <- nrow(left)
  nc <- nrow(right)
  keys <- c("type1", "type2", "type3")
  if (any(!types %in% keys)) {
    stop("Choose type1, type2 or type3.")
  }
  use <- keys %in% types
  K <- setNames(lapply(types, function(type) matrix(0, nr, nc)), types)
  gram <- identical(left, right)
  for (i in seq_len(m)) {
    center <- nodes[i, ]
    balls <- akrr_radii(nodes, i)
    ord <- balls$ord
    radii <- balls$radii
    a <- findInterval(akrr_dist2(left, center), radii, left.open = TRUE)
    b <- if (gram) a else findInterval(akrr_dist2(right, center), radii, left.open = TRUE)
    below <- outer(a, b, pmax.int)
    if (use[1L]) {
      K$type1 <- K$type1 + pf[i] * ((m - 1L) - below)
    }
    if (use[2L] || use[3L]) {
      suffix <- c(rev(cumsum(rev(pf[ord]))), 0)
      mass <- matrix(suffix[below + 1L], nr, nc)
      if (use[2L]) {
        K$type2 <- K$type2 + mass
      }
      if (use[3L]) K$type3 <- K$type3 + pf[i] * mass
    }
  }
  lapply(K, function(a) a / (as.double(m) * (m - 1L)))
}

# Search over diagonal shifts n * tau and minimize GCV.
akrr_ridge <- function(K, y, tau_grid) {
  eig <- eigen(K, symmetric = TRUE)
  tolerance <- 100 * .Machine$double.eps * nrow(K) * max(abs(eig$values))
  if (min(eig$values) < -tolerance) {
    stop("The negative eigenvalue exceeds numerical tolerance.")
  }
  eigenvalues <- pmax(eig$values, 0)
  rotated_y <- drop(crossprod(eig$vectors, y))
  if (is.null(tau_grid)) {
    scale <- if (eigenvalues[1L] > 0) eigenvalues[1L] else 1
    shifts <- scale * 10^seq(-8, 2, by = 0.1)
  } else {
    if (!is.numeric(tau_grid)) {
      stop("tau_grid must be numeric.")
    }
    shifts <- length(y) * tau_grid
  }
  if (!length(shifts) || any(!is.finite(shifts) | shifts <= 0)) {
    stop("Use finite positive values for tau_grid.")
  }
  gcv <- vapply(
    shifts,
    function(shift) {
      residual_weight <- shift / (eigenvalues + shift)
      mean((residual_weight * rotated_y)^2) / mean(residual_weight)^2
    },
    numeric(1L)
  )
  best_index <- which.min(gcv)
  shift <- shifts[best_index]
  tau <- shift / length(y)
  fit_weight <- eigenvalues / (eigenvalues + shift)
  fitted <- drop(eig$vectors %*% (fit_weight * rotated_y))
  df <- sum(fit_weight)
  mse <- mean((y - fitted)^2)
  list(
    coef = drop(eig$vectors %*% (rotated_y / (eigenvalues + shift))),
    fitted = fitted,
    scores = data.frame(
      tau = tau,
      ridge_shift = shift,
      at_lower = (shift == min(shifts)),
      df = df,
      GCV = gcv[best_index],
      MSE = mse
    )
  )
}

adaptive_kernel_regression <- function(
  x,
  y,
  x_new = x,
  N = if (d == 1L) AKRR_SETTINGS$grid_1d else AKRR_SETTINGS$grid_2d,
  d = NCOL(x),
  type = "auto",
  tau_grid = NULL,
  interval = NULL
) {
  d <- as.integer(match.arg(as.character(d), c("1", "2")))
  type <- match.arg(type, c("type1", "type2", "type3", "auto"))
  x <- akrr_points(x, d)
  x_new <- akrr_points(x_new, d)
  if (!is.numeric(y) || length(y) != nrow(x) || any(!is.finite(y))) {
    stop("Supply one finite response per design point.")
  }
  y <- as.vector(y)
  grid <- akrr_grid(x, N, interval)
  pf <- akrr_curvature(x, y, grid)
  types <- if (type == "auto") c("type1", "type2", "type3") else type
  kernels <- akrr_kernels(x, x, grid$nodes, pf, types)
  fits <- lapply(kernels, akrr_ridge, y = y, tau_grid = tau_grid)
  scores <- do.call(rbind, lapply(fits, function(fit) fit$scores))
  scores <- data.frame(type = types, scores, row.names = NULL)
  if (any(!is.finite(scores$GCV))) {
    stop("Nonfinite GCV score. Check the response, interpolation and tuning grid.")
  }
  best <- scores$type[which.min(scores$GCV)]
  fit <- fits[[best]]
  fitted_all <- do.call(cbind, lapply(fits, function(a) a$fitted))
  result <- structure(
    list(
      type = best,
      best_lambda = fit$scores$ridge_shift,
      best_tau = fit$scores$tau,
      K = kernels[[best]],
      Pf_values = pf,
      u_grid = if (d == 1L) drop(grid$nodes) else grid$nodes,
      x = x,
      d = d,
      coefficients = fit$coef,
      fitted.values = fit$fitted,
      comparison = scores,
      fitted_by_type = fitted_all
    ),
    class = "akrr_fit"
  )
  result$coef_by_type <- lapply(fits, function(z) z$coef)
  result$y_pred <- predict.akrr_fit(result, x_new)
  result
}

predict.akrr_fit <- function(object, newdata = object$x, ...) {
  newdata <- akrr_points(newdata, object$d)
  if (identical(newdata, object$x)) {
    return(matrix(object$fitted.values, ncol = 1L))
  }
  matrix(akrr_predict_values(object, newdata), ncol = 1L)
}

akrr_predict_values <- function(object, newdata) {
  nodes <- akrr_points(object$u_grid, object$d)
  m <- nrow(nodes)
  q <- object$Pf_values
  out <- numeric(nrow(newdata))
  for (i in seq_len(m)) {
    center <- nodes[i, ]
    balls <- akrr_radii(nodes, i)
    train_d2 <- akrr_dist2(object$x, center)
    ix <- order(train_d2)
    last <- findInterval(balls$radii, train_d2[ix])
    mass <- c(0, cumsum(object$coefficients[ix]))[1L + last]
    weights <- switch(
      object$type,
      type1 = q[i],
      type2 = q[balls$ord],
      type3 = q[i] * q[balls$ord]
    )
    suffix <- c(rev(cumsum(rev(mass * weights))), 0)
    below <- findInterval(akrr_dist2(newdata, center), balls$radii, left.open = TRUE)
    out <- out + suffix[1L + below]
  }
  out / (as.double(m) * (m - 1L))
}

akrr_method_catalog <- function() {
  data.frame(
    method = c("ThinPlate", "SSANOVA", "GaussianKRLS", "AdaptivePS", "Cubic", "Lokern", "DDASS"),
    dimension = c("1,2", "1,2", "1,2", "1,2", "1", "1", "1"),
    package = c("assist", "gss", "KRLS", "mgcv", "assist", "lokern", "stats")
  )
}

design_fit <- function(value, df = NA_real_, model = NULL) {
  list(value = as.numeric(value), df = df, model = model)
}

# Use identical benchmark fits for the tables and figures.
fit_ssanova <- function(x, dat) {
  if (ncol(x) == 1L) {
    form <- y ~ x1
  } else {
    form <- y ~ x1 * x2
  }
  model <- gss::ssanova(
    form,
    data = dat,
    method = "v",
    alpha = MODEL_SETTINGS$ssanova_alpha,
    seed = MODEL_SETTINGS$ssanova_seed
  )
  design_fit(stats::fitted(model), model = model)
}

fit_gaussian_krls <- function(x, dat) {
  sigma <- MODEL_SETTINGS$gaussian_sigma
  if (is.null(sigma)) {
    sigma <- ncol(x)
  }
  model <- KRLS::krls(
    X = x,
    y = dat$y,
    whichkernel = "gaussian",
    sigma = sigma,
    derivative = FALSE,
    vcov = FALSE,
    print.level = 0
  )
  design_fit(model$fitted, model = model)
}

fit_lokern <- function(x, dat) {
  model <- lokern::lokerns(x = dat$x1, y = dat$y, x.out = dat$x1, is.rand = TRUE)
  design_fit(model$est[match(dat$x1, model$x.out)], model = model)
}

fit_adaptive_ps <- function(x, dat) {
  n <- nrow(x)
  d <- ncol(x)
  if (d == 1L) {
    k <- min(40L, length(unique(dat$x1)), n - 1L)
    form <- y ~ s(x1, bs = "ad", k = k, m = 3)
  } else {
    distinct <- vapply(dat[c("x1", "x2")], function(a) length(unique(a)), integer(1L))
    k <- pmin(distinct, 8L, floor(sqrt(n - 1L)))
    if (any(k < 5L)) {
      stop("The adaptive basis requires five distinct values per axis and n > 25.")
    }
    form <- y ~ s(x1, x2, bs = "ad", k = k, m = c(3, 3))
  }
  model <- mgcv::gam(form, data = dat, method = "REML")
  if (!isTRUE(model$converged) || !identical(model$outer.info$conv, "full convergence")) {
    model <- mgcv::gam(form, data = dat, method = "REML", optimizer = c("outer", "bfgs"))
    if (!isTRUE(model$converged) || !identical(model$outer.info$conv, "full convergence")) {
      stop("REML optimization failed.")
    }
  }
  design_fit(stats::fitted(model), sum(model$edf), model)
}

# Fit the piecewise penalty of Liu and Guo (2010).
liu_guo <- function(x, y, J = NULL) {
  stopifnot(
    is.numeric(x),
    is.numeric(y),
    is.null(dim(x)) || NCOL(x) == 1L,
    length(x) == length(y),
    length(y) >= 4L,
    all(is.finite(x)),
    all(is.finite(y))
  )
  x <- as.numeric(x)
  n <- length(y)
  x_range <- range(x)
  x_width <- diff(x_range)
  if (x_width == 0) {
    stop("The design points must be distinct.")
  }
  t <- (x - x_range[1L]) / x_width
  if (is.null(J)) {
    J <- max(0, floor(log2(n / 25)))
  }
  stopifnot(length(J) == 1L, J >= 0, J == floor(J), 2^J <= n)
  leaves <- 2^J
  if (any(tabulate(pmin(floor(t * leaves) + 1, leaves), nbins = leaves) == 0)) {
    stop("An initial segment is empty. Reduce J.")
  }

  Q <- qr.Q(qr(cbind(1, t)), complete = TRUE)[, -(1:2), drop = FALSE]
  z <- drop(crossprod(Q, y))
  d <- length(z)
  if (sum(z^2) <= .Machine$double.eps^2 * sum(y^2) || all(y == y[1L])) {
    stop("The residual variance is zero. No finite GML optimum exists.")
  }

  segment_kernel <- function(a, b) {
    s <- pmax(t - a, 0)
    h <- pmin(outer(s, s, pmin), b - a)
    h * (tcrossprod(s) - 0.5 * h * outer(s, s, "+") + h^2 / 3)
  }
  blocks <- lapply(seq_len(leaves), function(i) {
    K <- segment_kernel((i - 1) / leaves, i / leaves)
    crossprod(Q, K %*% Q)
  })

  fit_partition <- function(edges, initial) {
    k <- length(edges) - 1L
    G <- lapply(seq_len(k), function(j) {
      Reduce("+", blocks[seq(edges[j] + 1, edges[j + 1L])])
    })
    evaluate <- function(theta, full = FALSE) {
      V <- diag(d)
      for (j in seq_len(k)) {
        V <- V + exp(theta[j]) * G[[j]]
      }
      R <- chol(V)
      u <- forwardsolve(t(R), z)
      variance <- sum(u^2) / d
      nll <- sum(log(diag(R))) + d / 2 * (log(2 * pi * variance) + 1)
      if (!full) {
        return(nll)
      }
      residual <- drop(Q %*% backsolve(R, u))
      list(
        fitted = y - residual,
        sigma2 = variance,
        GAIC = nll + k,
        lambda = exp(-theta),
        edges = edges
      )
    }
    gradient <- function(theta) {
      weighted <- Map(function(M, w) M * w, G, exp(theta))
      R <- chol(Reduce("+", weighted, init = diag(d)))
      inv <- chol2inv(R)
      v <- drop(inv %*% z)
      variance <- sum(z * v) / d
      vapply(
        weighted,
        function(M) {
          (sum(inv * M) - sum(v * (M %*% v)) / variance) / 2
        },
        numeric(1L)
      )
    }

    scan <- seq(-18, 23, length.out = 24L)
    scores <- vapply(scan, function(value) evaluate(rep(value, k)), numeric(1L))
    start <- rep(scan[which.min(scores)], k)
    if (evaluate(initial) < min(scores)) {
      start <- initial
    }
    opt <- stats::optim(
      start,
      evaluate,
      gradient,
      method = "L-BFGS-B",
      lower = -18,
      upper = 23,
      control = list(maxit = 250)
    )
    if (opt$convergence != 0L) {
      opt <- stats::nlminb(
        opt$par,
        evaluate,
        gradient,
        lower = -18,
        upper = 23,
        control = list(rel.tol = 1e-7)
      )
    }
    if (opt$convergence != 0L && k == 1L) {
      scalar <- stats::optimize(function(value) evaluate(value), c(-18, 23))
      opt <- list(par = scalar$minimum, convergence = 0L)
    }
    if (opt$convergence != 0L) {
      stop("GML optimization failed: ", opt$message)
    }
    result <- evaluate(opt$par, full = TRUE)
    result$at_bound <- any(abs(opt$par + 18) < 1e-4 | abs(opt$par - 23) < 1e-4)
    result
  }

  best <- fit_partition(0:leaves, rep(7, leaves))
  if (J > 0) {
    for (level in rev(seq_len(J)) - 1L) {
      width <- leaves / 2^level
      for (a in seq(0, leaves - width, by = width)) {
        edges <- best$edges
        remove <- edges > a & edges < a + width
        if (!any(remove)) {
          next
        }
        new_edges <- edges[!remove]
        starts <- head(edges, -1L)
        initial <- vapply(
          seq_len(length(new_edges) - 1L),
          function(i) {
            inside <- starts >= new_edges[i] & starts < new_edges[i + 1L]
            mean(-log(best$lambda[inside]))
          },
          numeric(1L)
        )
        candidate <- fit_partition(new_edges, initial)
        if (candidate$GAIC < best$GAIC) best <- candidate
      }
    }
  }
  best$breaks <- x_range[1L] + x_width * best$edges / leaves
  best$J <- J
  best
}

fit_ddass <- function(x, dat) {
  model <- liu_guo(x, dat$y)
  design_fit(model$fitted, model = model)
}

fit_cubic <- function(x, dat) {
  stopifnot(ncol(x) == 1L)
  model <- assist::ssr(y ~ x1, rk = assist::cubic(x1), data = dat)
  design_fit(model$fit, as.numeric(model$df), model)
}

fit_thinplate <- function(x, dat) {
  stopifnot(ncol(x) %in% c(1L, 2L))
  model <- if (ncol(x) == 1L) {
    assist::ssr(y ~ x1, rk = assist::tp(x1), data = dat)
  } else {
    assist::ssr(y ~ x1 + x2, rk = assist::tp(cbind(x1, x2)), data = dat)
  }
  design_fit(model$fit, as.numeric(model$df), model)
}

benchmark_fitters <- list(
  SSANOVA = fit_ssanova,
  GaussianKRLS = fit_gaussian_krls,
  Lokern = fit_lokern,
  AdaptivePS = fit_adaptive_ps,
  DDASS = fit_ddass,
  "Cubic" = fit_cubic,
  "ThinPlate" = fit_thinplate
)

akrr_benchmark_fit <- function(method, x, dat) {
  fitter <- benchmark_fitters[[method]]
  if (is.null(fitter)) {
    stop("Unknown method: ", method)
  }
  fitter(x, dat)
}

akrr_benchmarks <- function(x, y, methods, Z = NULL, check = FALSE, keep_models = FALSE) {
  models <- list()
  grid_values <- matrix(
    NA_real_,
    nrow = if (is.null(Z)) 0L else nrow(Z),
    ncol = length(methods),
    dimnames = list(NULL, methods)
  )
  outside <- integer(length(methods))
  dat <- as.data.frame(x)
  names(dat) <- paste0("x", seq_len(ncol(x)))
  dat$y <- y
  values <- matrix(NA_real_, nrow(x), length(methods), dimnames = list(NULL, methods))
  scores <- data.frame(
    type = methods,
    tau = NA_real_,
    ridge_shift = NA_real_,
    at_lower = NA,
    df = NA_real_,
    GCV = NA_real_,
    selected_type = NA_character_,
    status = "ok",
    note = ""
  )
  for (i in seq_along(methods)) {
    messages <- character()
    model <- tryCatch(
      withCallingHandlers(
        {
          result <- akrr_benchmark_fit(methods[i], x, dat)
          if (length(result$value) != nrow(x) || any(!is.finite(result$value))) {
            stop("Invalid fitted values at the design points.")
          }
          if (!is.null(Z)) {
            grid_pred <- grid_benchmark(methods[i], result$model, dat, x, Z)
            if (length(grid_pred) != nrow(Z) || any(!is.finite(grid_pred))) {
              stop("Invalid predictions on the evaluation grid.")
            }
            if (!is.null(attr(grid_pred, "outside"))) {
              outside[i] <- attr(grid_pred, "outside")
            }
            grid_values[, i] <- grid_pred
            if (check) {
              back <- grid_benchmark(methods[i], result$model, dat, x, x)
              stopifnot(max(abs(back - result$value)) < 2e-4)
            }
          }
          result
        },
        warning = function(w) {
          messages <<- unique(c(messages, conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    if (inherits(model, "error")) {
      scores$status[i] <- "failed"
      messages <- c(messages, conditionMessage(model))
    } else {
      if (keep_models) {
        models[[methods[i]]] <- model$model
      }
      values[, i] <- model$value
      scores$df[i] <- model$df
      if (length(messages)) scores$status[i] <- "warning"
    }
    scores$note[i] <- paste(gsub("[[:space:]]+", " ", messages), collapse = " | ")
  }
  scores$MSE <- unname(colMeans((values - y)^2))
  scores$outside_gss <- outside
  list(fitted_by_type = values, comparison = scores, grid_by_type = grid_values, models = models)
}

# Evaluate the truth at fixed cell centers, independently of the sample.
evaluation_grid <- function(case, interval = AKRR_SETTINGS$window_2d) {
  axis <- function(ab, n) {
    stopifnot(length(n) == 1L, n >= 2, n == as.integer(n))
    ab[1] + diff(ab) * (seq_len(n) - 0.5) / n
  }
  if (case == "case1") {
    X <- cbind(x1 = axis(c(0, 1), AKRR_SETTINGS$eval_1d))
  } else {
    lim <- akrr_window(interval)
    k <- AKRR_SETTINGS$eval_2d
    if (length(k) != 2L) {
      stop("eval_2d must give the two grid sizes.")
    }
    X <- as.matrix(expand.grid(
      x1 = axis(lim[[1]], k[1]),
      x2 = axis(lim[[2]], k[2]),
      KEEP.OUT.ATTRS = FALSE
    ))
  }
  list(x = X, truth = apply(X, 1L, akrr_examples[[case]]$f))
}

make_eval_index <- function(nodes, Z) {
  m <- nrow(nodes)
  balls <- lapply(seq_len(m), function(i) akrr_radii(nodes, i))
  pos <- lapply(seq_len(m), function(i) {
    1L + findInterval(akrr_dist2(Z, nodes[i, ]), balls[[i]]$radii, left.open = TRUE)
  })
  list(nodes = nodes, balls = balls, pos = pos)
}

akrr_eval_all <- function(fit, Z, index, check = FALSE) {
  nodes <- index$nodes
  m <- nrow(nodes)
  q <- fit$Pf_values
  stopifnot(identical(nodes, akrr_points(fit$u_grid, fit$d)))
  value <- matrix(0, nrow(Z), 3L, dimnames = list(NULL, c("type1", "type2", "type3")))
  for (i in seq_len(m)) {
    v <- akrr_dist2(fit$x, nodes[i, ])
    ix <- order(v)
    balls <- index$balls[[i]]
    last <- findInterval(balls$radii, v[ix]) + 1L
    for (k in 1:3) {
      mass <- c(0, cumsum(fit$coef_by_type[[k]][ix]))[last]
      weight <- switch(k, q[i], q[balls$ord], q[i] * q[balls$ord])
      suffix <- c(rev(cumsum(rev(mass * weight))), 0)
      value[, k] <- value[, k] + suffix[index$pos[[i]]]
    }
  }
  value <- value / (as.double(m) * (m - 1L))
  if (check) {
    p <- unique(round(seq(1, nrow(Z), length.out = 13)))
    cross <- akrr_kernels(Z[p, , drop = FALSE], fit$x, nodes, q, colnames(value))
    for (k in 1:3) {
      stopifnot(max(abs(value[p, k] - cross[[k]] %*% fit$coef_by_type[[k]])) < 1e-5)
    }
  }
  cbind(value, auto = value[, fit$type])
}

# Extend the spline linearly just beyond its training range.
ssanova_grid <- function(model, Z) {
  envs <- lapply(colnames(Z), function(j) model$terms[[j]]$rk$env$env)
  outside <- rep(FALSE, nrow(Z))
  for (i in seq_along(envs)) {
    e <- envs[[i]]
    stopifnot(length(e$min) == 1L, length(e$max) == 1L)
    outside <- outside | Z[, i] < e$min | Z[, i] > e$max
  }
  at <- function(X, i) {
    if (i > ncol(X)) {
      return(in_batches(X, function(z) stats::predict(model, newdata = as.data.frame(z))))
    }
    e <- envs[[i]]
    u <- X[, i]
    X[, i] <- pmin(e$max, pmax(e$min, u))
    ix <- which(u != X[, i])
    v <- at(X, i + 1L)
    if (length(ix)) {
      B <- X[ix, , drop = FALSE]
      h <- sign(B[, i] - u[ix]) * (e$max - e$min) * 1e-5
      B[, i] <- B[, i] + h
      v[ix] <- v[ix] + (u[ix] - X[ix, i]) * (at(B, i + 1L) - v[ix]) / h
    }
    v
  }
  v <- at(Z, 1L)
  attr(v, "outside") <- sum(outside)
  v
}

predict_ddass <- function(model, x, y, at) {
  limits <- range(x)
  unit <- function(z) (z - limits[1]) / diff(limits)
  edges <- unit(model$breaks)
  train <- unit(x)
  residual <- y - model$fitted
  component <- function(z) {
    kernel <- matrix(0, length(z), length(train))
    for (j in seq_along(model$lambda)) {
      a <- pmax(0, z - edges[j])
      b <- pmax(0, train - edges[j])
      h <- pmin(outer(a, b, pmin), diff(edges)[j])
      block <- h * (outer(a, b) - h * outer(a, b, "+") / 2 + h^2 / 3)
      kernel <- kernel + block / model$lambda[j]
    }
    drop(kernel %*% residual)
  }
  linear <- lm.fit(cbind(1, train), model$fitted - component(train))
  stopifnot(max(abs(linear$residuals)) < 2e-4 * max(1, max(abs(y))))
  drop(cbind(1, unit(at)) %*% linear$coefficients) + component(unit(at))
}

in_batches <- function(x, fun, size = 512L) {
  rows <- seq_len(nrow(x))
  batches <- split(rows, ceiling(rows / size))
  unlist(lapply(batches, function(i) as.numeric(fun(x[i, , drop = FALSE]))), use.names = FALSE)
}

thinplate_values <- function(model, x, new_x) {
  if (ncol(x) == 1L) {
    curve <- stats::splinefun(x[, 1L], as.numeric(model$fit), method = "natural")
    return(curve(new_x[, 1L]))
  }
  P <- cbind(1, x)
  T0 <- assist::tp.pseudo(x)
  system_matrix <- rbind(cbind(T0, P), cbind(t(P), matrix(0, 3L, 3L)))
  coef <- solve(system_matrix, c(as.numeric(model$fit), 0, 0, 0))
  in_batches(new_x, function(z) drop(cbind(assist::tp.pseudo(z, x), 1, z) %*% coef))
}

grid_benchmark <- function(method, model, dat, x, Z) {
  if (method == "Cubic") {
    return(as.numeric(
      cbind(1, Z[, 1]) %*% model$coef$d + assist::cubic(Z[, 1], x[, 1]) %*% model$coef$c
    ))
  }
  if (method == "ThinPlate") {
    return(thinplate_values(model, x, Z))
  }
  if (method == "SSANOVA") {
    return(ssanova_grid(model, Z))
  }
  if (method == "AdaptivePS") {
    return(as.numeric(stats::predict(model, newdata = as.data.frame(Z))))
  }
  if (method == "GaussianKRLS") {
    return(in_batches(Z, function(z) stats::predict(model, newdata = z)$fit))
  }
  if (method == "DDASS") {
    return(predict_ddass(model, dat$x1, dat$y, Z[, 1]))
  }
  if (method == "Lokern") {
    u <- sort(unique(Z[, 1]))
    p <- stats::predict(model, x = u)$y
    return(p[match(Z[, 1], u)])
  }
  stop("No grid predictor is available for this method.")
}

akrr_sim_scores <- function(fit, truth, grid_truth) {
  stopifnot(
    length(truth) == nrow(fit$fitted_by_type),
    length(grid_truth) == nrow(fit$grid_by_type),
    identical(colnames(fit$grid_by_type), colnames(fit$fitted_by_type)),
    identical(as.character(fit$comparison$type), colnames(fit$grid_by_type))
  )
  bad <- fit$comparison$status == "failed"
  if (any(bad)) {
    stop(paste(fit$comparison$type[bad], fit$comparison$note[bad], collapse = " | "))
  }
  mse_design <- colMeans((fit$fitted_by_type - as.numeric(truth))^2)
  error <- fit$grid_by_type - as.numeric(grid_truth)
  imse <- unname(colMeans(error^2))
  stopifnot(all(is.finite(imse)), all(is.finite(mse_design)))
  data.frame(
    fit$comparison,
    MSE_obs = fit$comparison$MSE,
    MSE_design = unname(mse_design),
    grid_size = length(grid_truth),
    MSE_truth = imse
  )
}

summarize_replicates <- function(draws, sizes, sources, types, benchmarks, n_sim) {
  group <- c("case", "n", "source", "type")
  metrics <- c("MSE_design", "MSE_obs", "MSE_truth")
  means <- aggregate(draws[metrics], draws[group], mean)
  sds <- aggregate(draws[metrics], draws[group], stats::sd)
  summary <- merge(means, sds, by = group, suffixes = c("_mean", "_sd"))
  summary$B <- n_sim
  completed <- aggregate(list(B_ok = is.finite(draws$MSE_truth)), draws[group], sum)
  summary <- merge(summary, completed, by = group)
  summary <- summary[c(
    group,
    "B",
    "B_ok",
    "MSE_design_mean",
    "MSE_design_sd",
    "MSE_obs_mean",
    "MSE_obs_sd",
    "MSE_truth_mean",
    "MSE_truth_sd"
  )]
  summary <- summary[
    order(
      match(summary$n, sizes),
      match(summary$source, sources),
      match(summary$type, c(types, benchmarks))
    ),
  ]
  rownames(summary) <- NULL
  if (any(summary$B_ok < summary$B)) {
    warning("Check B_ok and the replicate status for incomplete fits.", call. = FALSE)
  }
  summary
}

summarize_gcv_selection <- function(draws, summary) {
  d <- draws[draws$source == "estimated", , drop = FALSE]
  picked <- d[d$type == "auto", , drop = FALSE]
  keys <- c("case", "n", "replicate")
  stopifnot(!anyDuplicated(picked[keys]), nrow(d) == 4L * nrow(picked))
  detail <- picked[c(keys, "draw_seed", "tau", "GCV")]
  detail$selected <- akrr_method_label(picked$selected_type)
  for (id in c("type1", "type2", "type3")) {
    candidate <- d[d$type == id, , drop = FALSE]
    stopifnot(
      nrow(candidate) == nrow(picked),
      all(candidate$n == picked$n),
      all(candidate$replicate == picked$replicate)
    )
    take <- picked$selected_type == id
    stopifnot(
      all(picked$GCV <= candidate$GCV),
      all(picked$GCV[take] == candidate$GCV[take]),
      all(picked$tau[take] == candidate$tau[take]),
      all(picked$MSE_truth[take] == candidate$MSE_truth[take])
    )
    detail[[paste0("GCV_", akrr_method_label(id))]] <- candidate$GCV
    detail[[paste0("tau_", akrr_method_label(id))]] <- candidate$tau
  }
  detail$MSE_y <- picked$MSE_obs
  detail$df <- picked$df
  detail$MSE_f0 <- picked$MSE_truth
  detail$MSE_design <- picked$MSE_design
  tab <- summary[
    summary$source == "estimated" & summary$type == "auto",
    c("case", "n", "method", "B", "MSE_truth_mean", "MSE_truth_sd")
  ]
  names(tab)[5:6] <- c("MSE_f0_mean", "MSE_f0_sd")
  for (id in c("C1", "C2", "C3")) {
    tab[[id]] <- vapply(
      tab$n,
      function(n) sum(detail$n == n & detail$selected == id),
      integer(1L)
    )
  }
  stopifnot(all(tab$C1 + tab$C2 + tab$C3 == tab$B))
  tab$MSE_x100 <- format_mse_x100(tab$MSE_f0_mean, tab$MSE_f0_sd, tab$B)
  rownames(tab) <- rownames(detail) <- NULL
  list(summary = tab, replicates = detail)
}

gcv_results <- function(runs) {
  if (!is.null(runs$summary)) {
    runs <- list(runs)
  }
  tab <- do.call(rbind, lapply(runs, function(r) r$gcv_summary))
  rownames(tab) <- NULL
  tab
}

format_mse_x100 <- function(avg, sd, B) {
  ifelse(B == 1L, sprintf("%.3f", 100 * avg), sprintf("%.3f (%.3f)", 100 * avg, 100 * sd))
}

akrr_comparison_table <- function(summary) {
  tab <- summary
  tab$method <- akrr_method_label(tab$type)
  tab$result <- format_mse_x100(tab$MSE_truth_mean, tab$MSE_truth_sd, tab$B)
  incomplete <- tab$B_ok < tab$B
  tab$result[incomplete] <- paste0("Completed ", tab$B_ok[incomplete], "/", tab$B[incomplete])
  out <- reshape(
    tab[c("case", "method", "B", "n", "result")],
    direction = "wide",
    timevar = "n",
    idvar = c("case", "method", "B")
  )
  names(out) <- sub("^result[.]", "n=", names(out))
  out
}

akrr_tex <- function(runs, file) {
  rows <- character()
  for (r in runs) {
    s <- r$summary
    id <- match(s$case[1], c("case1", "case2"))
    if (is.na(id) || any(s$B_ok < s$B) || any(s$B < 2)) {
      next
    }
    ns <- unique(s$n)
    methods <- unique(c("GCV-selected", s$method))
    cells <- do.call(
      cbind,
      lapply(ns, function(n) {
        w <- s[s$n == n, ]
        w <- w[match(methods, w$method), ]
        avg <- sprintf("%.3f", 100 * w$MSE_truth_mean)
        best <- which.min(w$MSE_truth_mean)
        avg[best] <- paste0("\\textbf{", avg[best], "}")
        sprintf("%s (%.3f)", avg, 100 * w$MSE_truth_sd)
      })
    )
    label <- c("tab:sim-sawtooth", "tab:sim-peaks")[id]
    title <- c("sawtooth wave", "two Gaussian peaks")[id]
    size <- unique(r$replicates$grid_size)
    stopifnot(length(size) == 1L)
    caption <- paste0(
      "\\caption{Case~",
      id,
      " (",
      title,
      "). Mean $\\operatorname{MSE}_{f_0}$ on the evaluation grid of $",
      prettyNum(size, big.mark = "{,}", scientific = FALSE),
      "$ points under a random design. ",
      "Parentheses give the standard deviation across ",
      s$B[1],
      " replicates. ",
      "Both statistics are multiplied by 100. Boldface marks the lowest mean in each column.}"
    )
    rows <- c(
      rows,
      "\\begin{table}[htbp]",
      "\\centering",
      caption,
      paste0("\\label{", label, "}"),
      "\\small",
      paste0(
        "\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}l",
        strrep("c", length(ns)),
        "@{}}"
      ),
      "\\toprule",
      paste0("Method & ", paste0("$n=", ns, "$", collapse = " & "), " \\\\"),
      "\\midrule"
    )
    for (i in seq_along(methods)) {
      name <- sub("^C([123])$", "$C=\\1$", methods[i])
      rows <- c(rows, paste0(name, " & ", paste(cells[i, ], collapse = " & "), " \\\\"))
      if (methods[i] == "C3" && i < length(methods)) rows <- c(rows, "\\midrule")
    }
    rows <- c(rows, "\\bottomrule", "\\end{tabular*}", "\\end{table}", "")
  }
  writeLines(rows, file, useBytes = TRUE)
}

# Evaluate both sides of the one-dimensional integration nodes.
prediction_grid <- function(x) {
  if (ncol(x) == 1L) {
    knots <- (0:AKRR_SETTINGS$grid_1d) / AKRR_SETTINGS$grid_1d
    u <- sort(unique(c(
      seq(0, 1, length.out = 1201L),
      x[, 1L],
      knots,
      pmax(0, knots - 1e-8),
      pmin(1, knots + 1e-8)
    )))
    return(cbind(x1 = u))
  }
  u <- (-100:100) / 100
  as.matrix(expand.grid(x1 = u, x2 = u, KEEP.OUT.ATTRS = FALSE))
}

# Save plot values from the exact fits used for the table.
figure_data <- function(case, a, ak, bm, eva) {
  spec <- akrr_examples[[case]]
  x <- a$x
  n <- nrow(x)
  at <- prediction_grid(x)
  new_x <- rbind(at, x)
  dat <- data.frame(x, y = a$y)
  other <- vapply(
    names(bm$models),
    function(m) {
      grid_benchmark(m, bm$models[[m]], dat, x, new_x)
    },
    numeric(nrow(new_x))
  )
  values <- cbind("GCV-selected" = akrr_predict_values(ak, new_x), other)
  fitted <- cbind("GCV-selected" = ak$fitted.values, bm$fitted_by_type)
  eval_pred <- cbind("GCV-selected" = ak$grid_by_type[, "auto"], bm$grid_by_type)
  stopifnot(all(is.finite(values)), all(is.finite(fitted)))
  err <- apply(abs(tail(values, n) - fitted), 2, max)
  if (any(err > 2e-4)) {
    bad <- err[err > 2e-4]
    stop(
      case,
      " design-point check failed. Maximum error was ",
      paste(names(bad), signif(bad, 4), collapse = ", ")
    )
  }
  scores <- ak$comparison[ak$comparison$type != "auto", c("type", "tau", "df", "GCV", "MSE")]
  stopifnot(scores$type[which.min(scores$GCV)] == ak$type)
  scores$selected <- scores$type == ak$type
  scores$type <- akrr_method_label(scores$type)
  names(scores)[names(scores) == "MSE"] <- "MSE_y"
  list(
    x = x,
    y = a$y,

    seed = a$draw_seed,
    settings = AKRR_SETTINGS,
    model_settings = MODEL_SETTINGS,
    grid = at,
    truth = apply(at, 1L, spec$f),
    pred = head(values, nrow(at)),

    grid_size = nrow(eva$x),

    mse = colMeans((eval_pred - eva$truth)^2),
    mse_design = colMeans((fitted - a$truth)^2),
    selected = akrr_method_label(ak$type),
    selection_scores = scores,
    max_design_discrepancy = err
  )
}

# Round only the displayed statistics.
export_akrr_tables <- function(runs, output_dir = "results/simulation") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(value, name) {
    write.csv(value, file.path(output_dir, name), row.names = FALSE, na = "")
  }
  combine <- function(key) do.call(rbind, lapply(runs, function(r) r[[key]]))
  save_table(akrr_comparison_table(combine("summary")), "mse_x100.csv")
  save_table(combine("replicates"), "replicates.csv")
  save_table(combine("gcv_summary"), "gcv_summary.csv")
  save_table(combine("gcv_replicates"), "gcv_replicates.csv")
  for (r in runs) {
    case <- r$summary$case[1]
    path <- file.path(output_dir, paste0(case, "_figure.rds"))
    if (is.null(r$illustration)) unlink(path) else saveRDS(r$illustration, path)
  }
  akrr_tex(runs, file.path(output_dir, "tables.tex"))
  capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
  message("Tables saved in ", normalizePath(output_dir))
}

if (sys.nframe() == 0L) {
  results <- run_akrr_experiments()
}
