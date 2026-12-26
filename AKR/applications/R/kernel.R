# Closed metric balls on the plane and the unit sphere.
# Chord length and great-circle distance order spherical radii identically.
d2 <- function(X, u) {
  v <- (X[, 1] - u[1])^2 + (X[, 2] - u[2])^2
  if (ncol(X) == 3) {
    v <- v + (X[, 3] - u[3])^2
  }
  v
}

gram_all <- function(x, U, w) {
  n <- nrow(x)
  m <- nrow(U)
  ranks <- matrix(0L, n, m)
  ss <- matrix(0, m, m)
  for (i in seq_len(m)) {
    dist <- d2(U, U[i, ])
    g <- order(dist, method = "radix")
    g <- g[g != i]
    radii <- dist[g] + 64 * .Machine$double.eps * max(dist)
    ranks[, i] <- findInterval(d2(x, U[i, ]), radii, left.open = TRUE)
    ss[, i] <- c(rev(cumsum(rev(w[g]))), 0)
  }
  if (is.loaded("ball_gram3")) {
    a <- .C(
      "ball_gram3",
      n,
      m,
      ranks,
      ss,
      w,
      double(n * n),
      double(n * n),
      double(n * n)
    )
    K <- lapply(a[6:8], function(v) matrix(v, n, n))
  } else {
    K <- rep(list(matrix(0, n, n)), 3L)
    for (i in seq_len(m)) {
      b <- outer(ranks[, i], ranks[, i], pmax.int)
      mass <- matrix(ss[, i][b + 1L], n, n)
      K[[1]] <- K[[1]] + w[i] * (m - 1L - b)
      K[[2]] <- K[[2]] + mass
      K[[3]] <- K[[3]] + w[i] * mass
    }
  }
  names(K) <- c("C1", "C2", "C3")
  lapply(K, function(v) v / (m * (m - 1)))
}

# Search the same relative ridge shifts for all three weight choices.
ridge <- function(K, y, spherical = FALSE) {
  z <- eigen(K, symmetric = TRUE)
  if (spherical) {
    stopifnot(min(z$values) > -1e-07 * max(z$values))
  } else {
    stopifnot(min(z$values) >= -100 * .Machine$double.eps * nrow(K) * max(abs(z$values)))
  }
  mu <- pmax(z$values, 0)
  v <- drop(crossprod(z$vectors, y))
  T <- max(mu) * 10^seq(-8, 2, 0.1)
  gcv <- vapply(
    T,
    function(t) {
      r <- t / (mu + t)
      mean((v * r)^2) / mean(r)^2
    },
    numeric(1)
  )
  t <- T[which.min(gcv)]
  h <- mu / (mu + t)
  yhat <- drop(z$vectors %*% (v * h))
  list(
    alpha = drop(z$vectors %*% (v / (mu + t))),
    fit = yhat,
    df = sum(h),
    tau = t / length(y),
    ridge_shift = t,
    at_lower = (t == min(T)),
    gcv = min(gcv)
  )
}

ball_predict <- function(x, at, U, w, fits) {
  m <- nrow(U)
  val <- matrix(0, nrow(at), length(fits), dimnames = list(NULL, names(fits)))
  for (i in seq_len(m)) {
    a <- U[i, ]
    z <- d2(U, a)
    g <- order(z, method = "radix")
    g <- g[g != i]
    rr <- z[g] + 64 * .Machine$double.eps * max(z)
    dx <- d2(x, a)
    ii <- order(dx, method = "radix")
    r <- findInterval(rr, dx[ii]) + 1L
    k <- findInterval(d2(at, a), rr, left.open = TRUE) + 1L
    for (key in names(fits)) {
      b <- switch(key, C1 = w[i], C2 = w[g], C3 = w[i] * w[g])
      amount <- c(0, cumsum(fits[[key]]$alpha[ii]))[r] * b
      val[, key] <- val[, key] + c(rev(cumsum(rev(amount))), 0)[k]
    }
  }
  val / (m * (m - 1))
}

in_land <- function(out, g) {
  inside <- rep(FALSE, nrow(g))
  for (v in out) {
    ix <- which(
      g[, 1] >= min(v[, 1]) &
        g[, 1] <= max(v[, 1]) &
        g[, 2] >= min(v[, 2]) &
        g[, 2] <= max(v[, 2])
    )
    if (length(ix)) {
      inside[ix] <- xor(inside[ix], mgcv::in.out(v, g[ix, , drop = FALSE]))
    }
  }
  inside
}
