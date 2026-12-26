# Merge co-located sites and then pool sites less than 3 km apart.
rad <- pi / 180
xyz <- function(lon, lat) {
  cbind(
    cos(lat * rad) * cos(lon * rad),
    cos(lat * rad) *
      sin(lon * rad),
    sin(lat * rad)
  )
}
ll <- function(X) data.frame(lon = atan2(X[, 2], X[, 1]), lat = asin(pmax(-1, pmin(1, X[, 3]))))
get_geo <- function(d, world = TRUE) xyz(d$lon, d$lat)

same_coordinate_sites <- function(input_csv) {
  # Retain the location order used for the random KRLS landmarks.
  d <- input_csv("world_20210811_24obs.csv")
  raw <- input_csv(
    "stations_20210811.csv",
    colClasses = c(station_id = "character"),
    fileEncoding = "UTF-8"
  )
  stopifnot(
    all(raw$date == "2021-08-11"),
    nrow(raw) == 10848L,
    !anyDuplicated(raw$station_id),
    all(abs(raw$lon) <= 180),
    all(abs(raw$lat) <= 90),
    all(is.finite(raw$temp_C)),
    max(abs(raw$temp_C - (raw$temp_F - 32) * 5 / 9)) < 1e-8
  )
  p <- subset(raw, nobs == 24 & is.finite(temp_F) & temp_F != 9999.9)
  stopifnot(nrow(p) == 4937L, nrow(d) == 4934L, identical(names(d), c("lon", "lat", "temp")))
  key <- function(g) paste(g$lon, g$lat)
  i <- match(key(d), key(p))
  stopifnot(!anyNA(i), !anyDuplicated(key(d)))
  check <- aggregate(temp_F ~ lon + lat, p, mean)
  j <- match(key(d), key(check))
  stopifnot(
    nrow(check) == nrow(d),
    !anyNA(j),
    max(abs(check$temp_F[j] - (d$temp * 9 / 5 + 32))) < 1e-7
  )
  d$temp <- check$temp_F[j]
  d$name <- p$name[i]
  d$station_id <- p$station_id[i]
  d$records <- as.integer(table(factor(key(p), levels = key(d))))
  d$elevation_m <- p$elevation_m[i]
  d$elevation_m[d$records > 1] <- NA
  d$station_id[d$records > 1] <- NA
  d$name[d$records > 1] <- 'Co-located stations'
  d
}

earth <- 6371.0088
pairs_lt <- function(d, km = 3) {
  X <- get_geo(d)
  lim <- (2 * sin(km / (2 * earth)))^2
  n <- nrow(X)
  res <- vector("list", n - 1L)
  min2 <- Inf
  for (i in seq_len(n - 1L)) {
    jj <- (i + 1L):n
    sq <- d2(X, X[i, ])[jj]
    min2 <- min(min2, sq)
    k <- which(sq < lim)
    if (length(k)) {
      res[[i]] <- data.frame(a = i, b = jj[k], km = 2 * earth * asin(sqrt(sq[k]) / 2))
    }
  }
  list(pairs = do.call(rbind, res), min_km = 2 * earth * asin(sqrt(min2) / 2))
}

pool3 <- function(d0, out = NULL) {
  pp <- pairs_lt(d0)$pairs
  classes <- seq_len(nrow(d0))
  for (k in seq_len(nrow(pp))) {
    i <- classes[pp$a[k]]
    j <- classes[pp$b[k]]
    classes[classes == j] <- i
  }
  ids <- split(seq_len(nrow(d0)), classes)
  len <- lengths(ids)
  stopifnot(nrow(pp) == sum(choose(len, 2)), nrow(pp) == 66L)
  X <- get_geo(d0)
  A <- d0
  A$ref <- seq_len(nrow(d0))
  for (g in ids[len > 1]) {
    k <- min(g)
    z <- colMeans(X[g, , drop = FALSE])
    loc <- ll(matrix(z / sqrt(sum(z^2)), 1, 3)) / rad
    A$lon[k] <- loc$lon
    A$lat[k] <- loc$lat
    A$temp[k] <- mean(d0$temp[g])
    A$records[k] <- sum(d0$records[g])
    A$name[k] <- paste0("Merged (", length(g), ") ", paste(d0$name[g], collapse = " + "))
    A$station_id[k] <- NA_character_
    A$elevation_m[k] <- NA_real_
    A$ref[g] <- k
  }
  d <- A[!duplicated(A$ref), ]
  d <- d[order(d$lat, d$lon), ]
  ix <- match(A$ref, d$ref)
  d$ref <- NULL
  rownames(d) <- NULL
  check <- pairs_lt(d)
  stopifnot(
    nrow(d) == 4869L,
    all(is.finite(d$temp)),
    is.null(check$pairs),
    sum(d$records) == 4937L,
    !anyNA(ix),
    sum(len == 1L) == 4805L
  )
  map <- data.frame(
    old_row = seq_along(ix),
    new_row = ix,
    group_size = tabulate(ix)[ix],
    d0,
    lon_new = d$lon[ix],
    lat_new = d$lat[ix],
    temp_new_F = d$temp[ix]
  )
  if (!is.null(out)) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    write.csv(map, file.path(out, "location_map.csv"), row.names = FALSE, na = "")
    write.csv(pp, file.path(out, "pairs_3km.csv"), row.names = FALSE)
    write.csv(d, file.path(out, "locations_3km.csv"), row.names = FALSE, na = "")
  }
  message(
    "World locations after merging ",
    nrow(d),
    " with minimum separation ",
    signif(check$min_km, 9),
    " km"
  )
  d
}

world_input <- function(out = NULL) pool3(same_coordinate_sites(input_csv), out)

world_outline <- function() {
  o <- input_csv("World_boundaries.csv")
  lapply(split(o, interaction(o$shape, o$group, o$ring, drop = TRUE)), function(a) {
    as.matrix(a[c("lon", "lat")])
  })
}
