# Common map utilities and method selection.
plot_name <- function(x) gsub("-", "\u00ad", x, fixed = TRUE)
need <- function(path) {
  if (!file.exists(path)) {
    stop("Run in fit mode first. Missing file ", path)
  }
  path
}

verify_fields <- function(df, methods, tag) {
  missing <- setdiff(methods, colnames(df))
  if (length(missing)) stop(tag, " requires ", paste(missing, collapse = ", "))
}

band <- function(z, edges, cols) {
  stopifnot(length(edges) == length(cols) + 1, all(diff(edges) > 0))
  if (any(z < min(edges) | z > max(edges), na.rm = TRUE)) {
    stop("Temperature outside scale.")
  }
  cols[findInterval(z, edges, all.inside = TRUE)]
}

field <- function(x, y, z, px, py) {
  a <- (px - x[1]) / diff(x[1:2]) + 1
  b <- (py - y[1]) / diff(y[1:2]) + 1
  m <- length(x)
  n <- length(y)
  outside <- a < 0.5 | a >= m + 0.5 | b < 0.5 | b >= n + 0.5 | !is.finite(a + b)
  a[outside] <- b[outside] <- 1
  a <- pmin(m, pmax(1, a))
  b <- pmin(n, pmax(1, b))
  i <- pmin(m - 1, floor(a))
  j <- pmin(n - 1, floor(b))
  distx <- a - i
  disty <- b - j
  id <- i + (j - 1) * m
  v <- ((1 - distx) * z[id] + distx * z[id + 1]) *
    (1 - disty) +
    ((1 - distx) *
      z[id + m] +
      distx * z[id + m + 1]) *
      disty
  no <- is.na(v)
  v[no] <- z[round(a[no]) + (round(b[no]) - 1) * m]
  v[outside] <- NA_real_
  v
}

temperature_plots <- function(root, id, methods) {
  key_order <- c("GCV-selected", "GaussianKRLS", "SphericalSpline")
  options <- if (id == "US") us_methods[-1L] else key_order[-1L]
  if (identical(methods, "all")) {
    methods <- options
  }
  stopifnot(is.character(methods), !anyDuplicated(methods), all(methods %in% options))
  keep <- c("GCV-selected", methods)
  folder <- file.path(root, "figures")
  if (!identical(methods, options)) {
    folder <- file.path(folder, id, paste(keep, collapse = "_"))
  }
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  if (id == "US") {
    return(plot_US_Warm_Springs(root, folder, keep))
  }

  # Figures 7 and 8 use the same fitted models for both maps and the section.
  draw_global <- function(od, cached, methods, outline) {
    ink <- "#102639"
    slate <- "#405568"
    sheet <- function(key, w, h) {
      pdf(
        file.path(od, paste0(key, ".pdf")),
        width = w,
        height = h,
        pointsize = 11,
        useDingbats = FALSE,
        encoding = "ISOLatin1.enc",
        family = "Helvetica",
        bg = "white"
      )
      par(
        mar = rep(0, 4),
        las = 1,
        col = ink,
        col.axis = slate,
        fg = ink,
        xaxs = "i",
        yaxs = "i",
        lend = "round",
        ljoin = "round"
      )
      plot.new()
      plot.window(c(0, 1), c(0, 1))
    }
    vp <- function(loc, x, y) {
      par(fig = loc, new = TRUE, mar = rep(0, 4))
      plot.new()
      plot.window(x, y)
    }
    back <- function() vp(c(0, 1, 0, 1), c(0, 1), c(0, 1))
    edges <- seq(-76, 122, 9)
    cols <- c(
      "#192951",
      "#253D73",
      "#345D97",
      "#508DBA",
      "#86BFDB",
      "#C9E5EF",
      "#FFF1CB",
      "#FAC77B",
      "#EB8850",
      "#C84437",
      "#791E43"
    )
    cols <- grDevices::colorRampPalette(cols, space = "Lab")(length(edges) - 1L)
    ticks <- seq.int(1L, length(edges), by = 2L)
    if (
      any(vapply(
        methods,
        function(k) {
          x <- cached$World_grid[[k]]
          any(x < min(edges) | x > max(edges), na.rm = TRUE)
        },
        logical(1)
      ))
    ) {
      edges <- c(-Inf, edges, Inf)
      cols <- c("#452560", cols, "#420E1D")
      ticks <- ticks + 1L
    }
    cutoff <- 86

    draw_maps <- function() {
      d <- cached$World_full
      m <- cached$World_grid
      labels <- c("Observed", plot_name(methods))
      ok <- is.finite(m[[methods[1L]]])
      stopifnot(all(vapply(methods, function(k) identical(is.finite(m[[k]]), ok), logical(1))))
      a <- unique(m$lon)
      b <- unique(m$lat)
      stopifnot(all(m$lon == rep(a, length(b))), all(m$lat == rep(b, each = length(a))))
      theta <- seq(-pi / 2, pi / 2, length.out = 18001)
      theta_at <- approxfun((2 * theta + sin(2 * theta)) / pi, theta, rule = 2)
      project <- function(v) {
        t <- theta_at(sin(v[, 2] * rad))
        cbind(v[, 1] / 90 * cos(t), sin(t))
      }
      outer_line <- seq(0, 2 * pi, length.out = 1201)
      shape <- lapply(outline, project)
      stations <- project(as.matrix(d[c("lon", "lat")]))
      nx <- 1200L
      ny <- nx %/% 2L
      x <- rep(((seq_len(nx) - 0.5) / nx - 0.5) * 4, ny)
      y <- rep(((seq_len(ny) - 0.5) / ny - 0.5) * 2, each = nx)
      inside <- which((x / 2)^2 + y^2 <= 1)
      t <- asin(y[inside])
      lon <- 90 * x[inside] / cos(t)
      lat <- asin(pmax(-1, pmin(1, (2 * t + sin(2 * t)) / pi))) / rad
      ix <- round((lon - min(a)) / diff(a[1:2])) +
        1 +
        length(a) * round((lat - min(b)) / diff(b[1:2]))
      ix[lat < min(b) | lat > max(b)] <- NA_integer_
      n <- length(labels)
      nc <- if (n %in% c(2L, 4L)) 2L else 3L
      nr <- ceiling(n / nc)
      W <- 12.6
      w <- .99 / nc - .008
      panel_height <- w * W / 2
      row_height <- panel_height + .522
      H <- nr * row_height + .825
      h <- panel_height / H
      sheet("World_daily", W, H)
      on.exit(dev.off())
      for (j in seq_along(labels)) {
        row <- (j - 1L) %/% nc
        count <- min(nc, n - row * nc)
        left <- .009 + ((j - 1L) %% nc + (nc - count) / 2) * .99 / nc
        bottom <- (.825 + (nr - row - 1L) * row_height) / H
        back()
        text(left + w / 2, bottom + h + .266 / H, labels[j], font = 2, cex = 1.25)
        vp(c(left, left + w, bottom, bottom + h), c(-2, 2), c(-1, 1))
        buf <- rep(NA_character_, nx * ny)
        buf[inside] <- ifelse(!is.na(ix) & m$land[ix], "#E2E8E8", "#F6F9FC")
        if (j > 1) {
          z <- matrix(m[[methods[j - 1L]]], length(a), length(b))
          v <- field(a, b, z, lon, lat)
          sel <- which(is.finite(v) & !is.na(ix) & ok[ix])
          buf[inside[sel]] <- band(v[sel], edges, cols)
        }
        rasterImage(as.raster(t(matrix(buf, nx, ny)[, ny:1])), -2, -1, 2, 1, interpolate = FALSE)
        for (k in seq(-120, 120, 60)) {
          lines(project(cbind(k, seq(-90, 90, by = 0.5))), col = "#47677936", lwd = 0.49)
        }
        for (k in seq(-60, 60, 30)) {
          lines(project(cbind(seq(-180, 180, by = 0.5), k)), col = "#47677936", lwd = 0.49)
        }
        for (v in shape) {
          lines(v, col = "#3C526765", lwd = 0.48)
        }
        if (j == 1) {
          points(
            stations,
            pch = 21,
            cex = 0.35,
            bg = band(d$temp, edges, cols),
            col = "#142F4877",
            lwd = 0.23
          )
        } else {
          cc <- contourLines(a, b, z, levels = cutoff)
          for (path in cc) {
            v <- project(cbind(path$x, path$y))
            lines(v, col = "#FFFFFFC8", lwd = 1.85)
            lines(v, col = ink, lwd = 0.95)
          }
        }
        lines(2 * cos(outer_line), sin(outer_line), lwd = 0.85, col = "#8A9FAF")
      }
      back()
      xs <- seq(.188, .806, length.out = length(edges))
      rect(head(xs, -1), .45 / H, tail(xs, -1), .624 / H, col = cols, border = NA)
      rect(xs[1], .45 / H, tail(xs, 1), .624 / H, border = "#536778", lwd = .6)
      segments(xs, .45 / H, xs, .40 / H, col = slate, lwd = .7)
      text(xs[ticks], .257 / H, edges[ticks], cex = .97)
      text(.164, .537 / H, "Temperature (°F)", adj = 1, font = 2)
      segments(.835, .537 / H, .865, .537 / H, lwd = 1.75, col = ink)
      text(.874, .537 / H, "86°F isotherm", adj = 0, cex = .98)
    }
    draw_maps()
  }

  draw_section <- function(z, od, keep) {
    g <- z$grid
    d <- z$sites
    u <- z$focus
    p <- z$path
    m <- z$pred[, keep, drop = FALSE]
    km <- p$km
    anchors <- km[z$pt]
    stopifnot(nrow(m) == length(km), length(anchors) == 3L, z$labels[2L] == "Pian Rosa")

    dual <- "SphericalSpline" %in% keep
    if (dual && !"SphericalSpline" %in% names(g)) {
      stop("Missing the spherical spline grid. Refit the global example.", call. = FALSE)
    }
    if (dual) {
      W <- 14
      H <- 321 / 72
      maps <- list(c(45, 262) / 1008, c(281, 498) / 1008)
      section_x <- c(564, 981) / 1008
      panel_y <- c(.18, .864)
    } else {
      W <- 10.65
      H <- 4.17
      maps <- list(c(.076, .337))
      section_x <- c(.411, .971)
      panel_y <- c(.17, .84)
    }
    ink <- "#102639"
    ax <- "#3C5465"
    accent <- "#A82F4A"
    muted <- "#697E8F"
    frame <- "#97A7AF"
    pdf(
      file.path(od, "Alps_daily.pdf"),
      width = W,
      height = H,
      pointsize = 11,
      bg = "white",
      family = "Helvetica",
      encoding = "ISOLatin1.enc",
      useDingbats = FALSE
    )
    on.exit(dev.off())
    par(
      mar = rep(0, 4),
      las = 1,
      col = ink,
      col.axis = ax,
      fg = ink,
      xaxs = "i",
      yaxs = "i",
      lend = "round",
      ljoin = "round",
      mgp = c(2, .43, 0),
      tcl = -.21
    )
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    panel <- function(fig, x, y) {
      par(fig = fig, new = TRUE, mar = rep(0, 4))
      plot.new()
      plot.window(x, y)
    }
    ticks <- function(side, at, labs = at) {
      axis(side, at, labs, lwd = 0, lwd.ticks = .75, cex.axis = .97, col.ticks = ax)
    }
    x <- unique(g$lon)
    y <- unique(g$lat)
    stopifnot(all(g$lon == rep(x, length(y))), all(g$lat == rep(y, each = length(x))))
    base_ratio <- (10.65 * .261) / (4.17 * .67)
    span <- diff(z$yr) * base_ratio / cos(mean(z$yr) * pi / 180)
    xr <- mean(range(d$lon)) + c(-.5, .5) * span
    xr <- xr - max(0, max(xr) - max(x))
    xr <- xr + max(0, min(x) - min(xr))
    stopifnot(all(range(c(d$lon, p$lon)) >= xr[1]), all(range(c(d$lon, p$lon)) <= xr[2]))
    shades <- c("#376E9F", "#84BBDE", "#CCE3EE", "#F5E9CF", "#F4C288", "#E58956")
    levels <- c(-148, 57.2, 60.8, 64.4, 68, 71.6, 212)
    fields <- c("GCV", if (dual) "SphericalSpline")
    for (i in seq_along(maps)) {
      Z <- matrix(g[[fields[i]]], length(x), length(y))
      stopifnot(all(is.finite(Z)))
      panel(c(maps[[i]], panel_y), xr, z$yr)
      image(x, y, Z, breaks = levels, col = shades, add = TRUE, useRaster = TRUE)
      xt <- seq(7, 8.5, .5)
      yt <- seq(45, 46.5, .5)
      abline(v = xt, h = yt, col = "#FFFFFFBF", lwd = .8)
      for (v in contourLines(x, y, Z, levels = levels[2:6])) {
        lines(v$x, v$y, lwd = .72, col = "#16364E68")
      }
      lines(p$lon, p$lat, col = "white", lwd = 3)
      lines(p$lon, p$lat, col = accent, lwd = 1.7, lty = "53")
      points(d$lon, d$lat, pch = 21, bg = muted, col = "white", cex = 1.10, lwd = 1)
      points(
        u$lon,
        u$lat,
        pch = 21,
        bg = c(ink, accent, ink),
        col = "white",
        lwd = 1.2,
        cex = 1.45
      )
      text(
        u$lon + c(-.17, .12, .12),
        u$lat + c(.10, .03, .03),
        z$labels,
        adj = c(0, .5),
        font = 2,
        cex = 1.0,
        col = c(ink, accent, ink)
      )
      ticks(1, xt, paste0(xt, "°E"))
      if (i == 1L) {
        ticks(2, yt, paste0(yt, "°N"))
      }
      box(col = frame, lwd = .75)
    }

    section_range <- c(36, 88)
    panel(c(section_x, panel_y), c(-.03, 1.03) * max(km), section_range)
    ticks_y <- seq(40, 80, 5)
    abline(h = ticks_y, col = "#DCE4EB", lwd = .83)
    segments(anchors[2], u$temp[2], anchors[2], 79.5, col = "#BC6B7E", lwd = 1, lty = "22")
    ids <- match(keep, key_order)
    cols <- c("#122C40", "#8C4D91", "#007D66")[ids]
    styles <- c("solid", "8313", "3313")[ids]
    widths <- c(2.35, 1.85, 1.85)[ids]
    for (i in rev(seq_along(keep))) {
      lines(km, m[, i], col = cols[i], lwd = widths[i], lty = styles[i])
    }
    points(
      anchors,
      u$temp,
      pch = 21,
      bg = c(muted, accent, muted),
      col = "white",
      lwd = 1.1,
      cex = c(1.35, 1.48, 1.35)
    )
    text(
      anchors[2],
      u$temp[2] - 3.25,
      sprintf("Pian Rosa  %.1f°F", u$temp[2]),
      col = accent,
      font = 2,
      cex = 1.02
    )
    ticks(1, seq(0, 120, 20))
    ticks(2, ticks_y)
    box(col = frame, lwd = .75)
    mtext("Temperature (°F)", side = 2, las = 0, line = 2.15, cex = 1.02)
    legend(
      "topright",
      inset = c(.005, .006),
      legend = c("Observed", plot_name(keep)),
      pch = c(16, rep(NA_integer_, length(keep))),
      col = c(muted, cols),
      lty = c("blank", styles),
      lwd = c(1, widths),
      ncol = ceiling((length(keep) + 1L) / 2),
      cex = .85,
      seg.len = 2.25,
      x.intersp = .65,
      y.intersp = 1.10,
      bty = "n",
      text.col = ink
    )

    panel(c(0, 1, 0, 1), c(0, 1), c(0, 1))
    if (dual) {
      text(
        c(vapply(maps, mean, numeric(1)), mean(section_x)),
        .94,
        c(plot_name("GCV-selected"), "SphericalSpline", "Section through Pian Rosa"),
        font = 2,
        cex = 1.22
      )
      text(56 / 1008, .057, "Temperature (°F)", adj = 0, cex = .96)
      br <- seq(148 / 1008, 377 / 1008, length.out = length(levels))
      segments(404 / 1008, .057, 430 / 1008, .057, col = accent, lwd = 1.73, lty = "53")
      text(437 / 1008, .057, "Transect", adj = 0, cex = .96)
    } else {
      text(
        c(mean(maps[[1]]), mean(section_x)),
        .91,
        c("Western Alps", "Section through Pian Rosa"),
        font = 2,
        cex = 1.22
      )
      text(.032, .057, plot_name("GCV-selected (°F)"), adj = 0, cex = .90)
      br <- seq(.154, .364, length.out = length(levels))
    }
    rect(head(br, -1), .059, tail(br, -1), .089, col = shades, border = NA)
    rect(br[1], .059, tail(br, 1), .089, border = "#637786", lwd = .50)
    text(br[2:6], .032, levels[2:6], cex = if (dual) .91 else .81)
    text(mean(section_x), .057, "Distance from Sion (km)", cex = 1.02)
    invisible(NULL)
  }

  z <- readRDS(need(file.path(root, "World", "results", "World_plot_data.rds")))
  stopifnot(
    identical(z$temperature_unit, "F"),
    z$merge_km == 3,
    identical(z$initial_method, "SphericalSpline"),
    identical(z$gaussian_rule, "KRLS-1.7.1-default-chord"),
    nrow(z$World_full) == 4869L,
    z$Alps$labels[2L] == "Pian Rosa"
  )
  verify_fields(z$World_full, keep, "Global sites")
  verify_fields(z$World_grid, keep, "Global grid")
  verify_fields(z$Alps$pred, keep, "Alpine transect")
  draw_global(folder, z, keep, world_outline())
  draw_section(z$Alps, folder, keep)
  files <- file.path(folder, c("World_daily.pdf", "Alps_daily.pdf"))
  stopifnot(all(file.exists(files)), all(file.size(files) > 1000))
  message("Global figures saved in ", normalizePath(folder))
  invisible(files)
}
