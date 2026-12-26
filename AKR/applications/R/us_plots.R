# Figures 5 and 6. Distinguish fitting sites from supplementary observations.
plot_US_Warm_Springs <- function(root, od, methods, band_deg = 0.10) {
  read_in <- function(f) {
    data <- read.csv(
      need(file.path(root, "US", "results", f)),
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8"
    )
    data
  }
  st <- read_in("AZ_points.csv")
  z <- read_in("AZ_surface.csv")
  extras <- read_in("AZ_stations.csv")
  names_all <- c("GCV-selected", "ThinPlate", "SSANOVA", "GaussianKRLS", "AdaptivePS")
  stopifnot(
    length(methods) > 0L,
    !anyDuplicated(methods),
    all(methods %in% names_all),
    is.finite(band_deg),
    band_deg >= 0
  )
  verify_fields(z, "GCV-selected", "US detail")
  verify_fields(extras, methods, "Supplementary stations")
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  draw_US <- function() {
    d <- read_in("Daily_full.csv")
    g <- read_in("Daily_grid.csv")
    verify_fields(g, methods, "US map")
    ink <- "#102639"
    slate <- "#405568"
    accent <- "#B50D46"
    base <- function(w, h, name, draw) {
      pdf(
        file.path(od, paste0(name, ".pdf")),
        width = w,
        height = h,
        pointsize = 11,
        family = "Helvetica",
        encoding = "ISOLatin1.enc",
        useDingbats = FALSE,
        bg = "white"
      )
      on.exit(dev.off())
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
      draw()
    }
    panels <- function(lo, hi) {
      function(loc, x, y) {
        loc[3:4] <- lo + (hi - lo) * loc[3:4]
        par(fig = loc, new = TRUE, mar = rep(0, 4))
        plot.new()
        plot.window(x, y)
      }
    }
    vp <- panels(0, 1)
    full_range <- range(c(d$temp, as.matrix(g[, methods, drop = FALSE])), na.rm = TRUE)
    lev <- seq(
      min(-30, 10 * floor(full_range[1] / 10)),
      max(90, 10 * ceiling(full_range[2] / 10)),
      10
    )
    pal <- colorRampPalette(c(
      "#243966",
      "#34659C",
      "#4C92C0",
      "#93CBE0",
      "#D6EDF2",
      "#FFF0CE",
      "#F9C274",
      "#E68748",
      "#C34D32",
      "#801F36"
    ))(length(lev) - 1)
    isolines <- function(x, y, z, edges, project = identity, mono = FALSE) {
      cc <- contourLines(x, y, z, levels = sort(unique(c(32, edges[-c(1, length(edges))]))))
      for (q in cc) {
        if (q$level != 32) {
          v <- project(cbind(q$x, q$y))
          lines(
            v,
            col = if (mono) {
              "#20252B6B"
            } else if (q$level < 15 || q$level > 50) {
              "#FFFFFFA6"
            } else {
              "#304B6066"
            },
            lwd = 0.51
          )
        }
      }
      for (q in cc) {
        if (q$level == 32) {
          v <- project(cbind(q$x, q$y))
          lines(v, col = "#FFFFFFEC", lwd = 2.8)
          lines(
            v,
            col = if (mono) {
              "black"
            } else {
              "#0C2032"
            },
            lwd = 1.6
          )
        }
      }
    }
    borders <- borders_us()
    x <- unique(g$long)
    y <- unique(g$lat)
    stopifnot(
      nrow(d) == (2145L),
      all(g$long == rep(x, length(y))),
      all(g$lat == rep(y, each = length(x)))
    )
    step <- 0.2 / 5
    xx <- seq(min(x) - 0.1 + step / 2, max(x) + 0.1 - step / 2, by = step)
    yy <- seq(min(y) - 0.1 + step / 2, max(y) + 0.1 - step / 2, by = step)
    mask <- is.finite(g[[methods[1L]]])
    stopifnot(all(vapply(methods, function(k) identical(is.finite(g[[k]]), mask), logical(1))))
    layers <- lapply(methods, function(k) {
      z <- matrix(g[[k]], length(x), length(y))
      list(z = z, temp = field(x, y, z, rep(xx, length(yy)), rep(yy, each = length(xx))))
    })
    map <- function(loc, which_fit = 0, mono = FALSE, compact = FALSE) {
      cols <- if (mono) {
        gray(seq(0.13, 0.965, length.out = length(lev) - 1))
      } else {
        pal
      }
      vp(loc, c(-126, -65.5), c(23.6, 50.45))
      for (a in borders) {
        polygon(a, col = "#EEF1F3", border = NA)
      }
      if (which_fit > 0) {
        D <- layers[[which_fit]]
        pix <- matrix(band(D$temp, lev, cols), length(xx), length(yy))
        rasterImage(
          as.raster(t(pix[, ncol(pix):1])),
          min(x) - 0.1,
          min(y) - 0.1,
          max(x) + 0.1,
          max(y) + 0.1,
          interpolate = FALSE
        )
      }
      for (a in borders) {
        lines(
          a,
          lwd = if (which_fit == 0) {
            0.52
          } else {
            0.42
          },
          col = if (which_fit == 0) {
            "#74899A93"
          } else {
            "#465B6B5A"
          }
        )
      }
      if (which_fit == 0) {
        points(
          d$long,
          d$lat,
          pch = 21,
          bg = band(d$temp, lev, cols),
          col = "#152C486B",
          cex = if (compact) {
            0.49
          } else {
            0.56
          },
          lwd = 0.38
        )
      } else {
        isolines(x, y, D$z, lev, mono = mono)
      }
      ax <- seq(-120, -70, 10)
      ay <- c(25, 35, 45)
      axis(
        1,
        ax,
        paste0(abs(ax), "°W"),
        mgp = c(1, 0.29, 0),
        tck = -0.015,
        cex.axis = if (compact) {
          0.90
        } else {
          0.96
        },
        lwd = 0,
        lwd.ticks = 0.65
      )
      axis(
        2,
        ay,
        paste0(ay, "°N"),
        mgp = c(1, 0.27, 0),
        tck = -0.013,
        cex.axis = if (compact) {
          0.90
        } else {
          0.96
        },
        lwd = 0,
        lwd.ticks = 0.65
      )
      box(col = "#9AAAB6", lwd = 0.65)
    }

    marker <- function() {
      rect(-113.5, 34.6, -110.5, 38, border = "white", lwd = 3.9)
      rect(-113.5, 34.6, -110.5, 38, border = accent, lwd = 2.1)
    }
    titles <- c("Observed", methods)
    n <- length(titles)
    nc <- if (n %in% c(2, 4)) 2L else 3L
    nr <- ceiling(n / nc)
    w <- 12.6
    slot <- if (nc == 2L) 4.22 else 2.88
    h <- nr * slot + 1.06
    slots <- if (n == 5L) c(3L, 2L) else rep(nc, nr)
    national <- function(lo = 0, hi = 1) {
      vp <<- panels(lo, hi)
      back <- function() vp(c(0, 1, 0, 1), c(0, 1), c(0, 1))
      for (i in seq_along(titles)) {
        row <- sum(i > cumsum(slots))
        j <- i - 1L - sum(slots[seq_len(row)])
        last <- slots[row + 1L]
        center <- (j + 0.5 + (nc - last) / 2) / nc + .011
        dx <- .414 / nc
        bottom <- (1.06 + (nr - row - 1) * slot + .32) / h
        top <- bottom + (.752 * slot) / h
        back()
        text(center, top + .275 / h, plot_name(titles[i]), font = 2, cex = 1.24)
        map(c(center - dx, center + dx, bottom, top), which_fit = i - 1L, compact = TRUE)

        marker()
      }
      back()
      xs <- seq(.25, .89, length.out = length(lev))
      rect(head(xs, -1), .78 / h, tail(xs, -1), .945 / h, col = pal, border = NA)
      rect(xs[1], .78 / h, tail(xs, 1), .945 / h, border = "#536778", lwd = .6)
      segments(xs, .78 / h, xs, .735 / h, col = slate, lwd = .7)
      text(xs, .595 / h, lev, cex = .97)
      text(.231, .86 / h, "Temperature (°F)", adj = 1, font = 2, cex = 1.01)
      ys <- .243 / h
      segments(.286, ys, .321, ys, lwd = 2.0, col = "#0C2032")
      text(.331, ys, "32°F isotherm", adj = 0, cex = 1.01)
      rect(.487, ys - .068 / h, .51, ys + .068 / h, border = accent, lwd = 1.95)
      text(.522, ys, "Northern Arizona and southern Utah", adj = 0, cex = 1.01)
    }
    base(w, h, "US_AZ_locator", national)
  }
  draw_US()

  ix <- match(methods, names_all)
  cols <- c("#122C40", "#BB471F", "#2867B0", "#8C4D91", "#007D66")[ix]
  styles <- c("solid", "63", "21", "8313", "3313")[ix]
  widths <- c(2.22, 1.85, 1.77, 1.77, 1.77)[ix]
  ink <- "#102639"
  axes <- "#3C5465"
  accent <- "#A82F4A"
  cold <- "#D2E6F6"
  gsod_col <- "#84909B"
  raws_col <- "#103665"
  station_labels <- c(GSOD = "Fitting stations", RAWS = "Supplementary stations")
  stopifnot(
    all(st$source %in% c("GSOD", "RAWS")),
    all(st$source[st$name == "Warm Springs Canyon"] == "RAWS")
  )
  station_points <- function(lon, y, data, profile = FALSE) {
    stopifnot(length(lon) == nrow(data), length(y) == nrow(data))
    gsod <- data$source == "GSOD"
    canyon <- data$name == "Warm Springs Canyon"
    raws <- !gsod & !canyon
    mark <- function(id, shape, fill, size) {
      if (any(id)) {
        points(
          lon[id],
          y[id],
          pch = shape,
          bg = fill,
          col = "white",
          lwd = if (profile) 1.25 else 1.03,
          cex = size
        )
      }
    }
    mark(gsod, 22, gsod_col, if (profile) 1.21 else .96)
    mark(raws, 21, raws_col, if (profile) 1.43 else 1.23)
    mark(canyon, 21, accent, if (profile) 1.59 else 1.50)
  }
  x <- sort(unique(z$long))
  y <- sort(unique(z$lat))
  stopifnot(all(z$long == rep(x, length(y))), all(z$lat == rep(y, each = length(x))))
  map_keys <- intersect(c("GCV-selected", "ThinPlate"), methods)
  verify_fields(z, map_keys, "US detail")
  pair <- length(map_keys) == 2L
  xx <- seq(-113.5, -110.5, length.out = 1101)
  yy <- seq(34.6, 38, length.out = 1201)
  draw_map <- function(key, pos, mid, show_lat = TRUE) {
    fit <- matrix(z[[key]], length(x), length(y))
    stopifnot(all(is.finite(fit)))
    r1 <- apply(fit, 2, function(v) approx(x, v, xx)$y)
    r2 <- t(apply(r1, 1, function(v) approx(y, v, yy)$y))
    panel(pos, range(xx), range(yy))
    image(
      xx,
      yy,
      r2,
      breaks = c(min(32, min(r2)) - 1, 32, max(32, max(r2)) + 1),
      col = c(cold, "#F7F5EF"),
      add = TRUE,
      useRaster = TRUE
    )
    abline(v = -113:-111, h = 35:37, col = "#FFFFFFC0", lwd = .8)
    abline(h = 37, col = "#A0A9A6", lwd = .85)
    if (min(fit) < 32 && max(fit) > 32) {
      contour(x, y, fit, add = TRUE, levels = 32, drawlabels = FALSE, col = "#101F29", lwd = 1.65)
    }
    abline(h = mid$lat, col = "white", lwd = 3.0)
    abline(h = mid$lat, col = accent, lty = "53", lwd = 1.7)
    station_points(st$long, st$lat, st)
    segments(-112.26, 36.636, -112.65, 36.30, col = accent, lwd = .88)
    text(-112.978, 36.064, "Warm Springs\nCanyon", font = 2, cex = .94, col = accent)
    segments(-112.628, 36.669, -112.775, 36.576, col = ink, lwd = .8)
    text(-113.075, 36.53, "Gunsight", font = 2, cex = .92)
    text(-111.061, 37.242, "Four Springs", font = 2, cex = .92)
    segments(-112.017, 36.853, -111.457, 37.182, col = ink, lwd = .8)
    segments(-111.765, 36.704, -111.526, 36.58, col = ink, lwd = .8)
    text(-111.13, 36.549, "Paria Point", font = 2, cex = .92)
    tick(1, -113:-111, paste0(113:111, "°W"))
    if (show_lat) {
      tick(2, 35:38, paste0(35:38, "°N"))
    }
    box(col = "#97A7AF", lwd = .72)
  }
  panel <- function(fig, x, y) {
    par(fig = fig, new = TRUE, mar = rep(0, 4))
    plot.new()
    plot.window(x, y)
  }
  tick <- function(side, at, labs = at) {
    axis(side, at, labs, lwd = 0, lwd.ticks = .75, cex.axis = .98, col.ticks = axes)
  }
  draw <- function() {
    loc <- "Warm Springs Canyon"
    mid <- st[which(st$name == loc), , drop = FALSE]
    s <- read_in("section_Warm_Springs.csv")
    verify_fields(s, methods, "Warm Springs Canyon transect")
    across <- "long"
    fixed <- "lat"
    value <- mid[[fixed]]
    along <- s[[across]]
    use <- abs(st[[fixed]] - value) <= band_deg + 1e-10
    selected <- st[use, ]
    stopifnot(nrow(mid) == 1L, all(abs(s[[fixed]] - value) < 1e-8), !is.unsorted(along))
    if (abs(band_deg - .1) < 1e-8) {
      stopifnot(nrow(selected) == 4L, all(selected$source == "RAWS"))
    }
    center <- which.min(abs(along - mid[[across]]))
    k <- match(loc, extras$station)
    stopifnot(abs(along[center] - mid[[across]]) < 1e-8)
    for (nm in methods) {
      stopifnot(abs(s[[nm]][center] - extras[[nm]][k]) < 1e-5)
    }
    key <- "US_AZ_Warm_Springs"
    path <- file.path(od, paste0(key, ".pdf"))
    dual <- pair
    base_h <- if (dual) 321 else 329
    add_h <- 22
    H <- base_h + add_h
    Y <- function(v) (v * base_h + add_h) / H
    if (dual) {
      maps <- list(c(45, 262) / 1008, c(281, 498) / 1008)
      py <- Y(c(.18, .864))
    } else {
      maps <- list(c(.055, .326))
      py <- Y(c(.166, .877))
    }
    pdf(
      path,
      width = if (dual) 14 else 849 / 72,
      height = H / 72,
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
      col.axis = axes,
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
    for (i in seq_along(map_keys)) {
      draw_map(map_keys[i], c(maps[[i]], py), mid, show_lat = i == 1L)
    }
    left <- if (dual) 564 / 1008 else .41
    right <- if (dual) 981 / 1008 else .966
    centerx <- (left + right) / 2
    ticks <- seq(24, 48, 4)
    vals <- range(c(as.matrix(s[, methods, drop = FALSE]), selected$temp))
    yr <- c(min(20, vals[1] - 2.5), max(48.5, vals[2] + 6))
    if (yr[1] < 20 || yr[2] > 48.5) {
      ticks <- pretty(yr, 7)
    }
    panel(c(left, right, py), range(along), yr)
    abline(h = ticks, col = "#DCE4EB", lwd = .83)
    mark <- mid[[across]]
    segments(mark, mid$temp, mark, 42.2, col = "#BC6B7E", lwd = 1.04, lty = "22")
    abline(h = 32, col = "#506474", lwd = 1.28, lty = "55")
    for (i in rev(seq_along(methods))) {
      lines(along, s[[methods[i]]], col = cols[i], lwd = widths[i], lty = styles[i])
    }
    station_points(selected[[across]], selected$temp, selected, profile = TRUE)
    text(
      mark,
      mid$temp - 1.8,
      sprintf("%s  %.1f°F", loc, mid$temp),
      col = accent,
      font = 2,
      cex = 1.02
    )
    axis_vals <- seq(-113.5, -110.5, .5)
    tick(1, axis_vals, paste0(abs(axis_vals), "°W"))
    tick(2, ticks)
    box(col = "#97A7AF", lwd = .75)
    mtext("Temperature (°F)", side = 2, las = 0, line = 2.13, cex = 1.02)
    obs_src <- intersect(c("GSOD", "RAWS"), unique(selected$source))
    n_obs <- length(obs_src)
    obs_labels <- if (n_obs == 1L) "Observed" else unname(station_labels[obs_src])
    legend(
      "topright",
      inset = c(.006, .003),
      legend = c(obs_labels, plot_name(methods)),
      pch = c(c(GSOD = 15L, RAWS = 16L)[obs_src], rep(NA_integer_, length(methods))),
      col = c(c(GSOD = gsod_col, RAWS = raws_col)[obs_src], cols),
      lty = c(rep("blank", n_obs), styles),
      lwd = c(rep(1, n_obs), widths),
      ncol = ceiling((length(methods) + n_obs) / 2),
      cex = .89,
      seg.len = 2.37,
      x.intersp = .69,
      y.intersp = 1.13,
      bty = "n",
      text.col = ink
    )
    panel(c(0, 1, 0, 1), c(0, 1), c(0, 1))
    coord <- "36.70°N"
    title <- paste("Section through", loc)
    ytitle <- Y(if (dual) .94 else .953)
    text(centerx, ytitle, title, font = 2, cex = 1.22)
    if (dual) {
      text(vapply(maps, mean, numeric(1)), ytitle, plot_name(map_keys), font = 2, cex = 1.22)
    } else {
      text(.19, ytitle, "Northern Arizona", font = 2, cex = 1.22)
    }
    x0 <- maps[[1]][1]
    x1 <- maps[[length(maps)]][2]
    unit <- 1 / (par("pin")[1] * 72)
    key_line <- function(labels, widths, sy, draw_symbol) {
      cex <- if (dual) .96 else .91
      left <- if (dual) x0 else .016
      right <- if (dual) x1 else .403
      sw <- strwidth(labels, cex = cex)
      gap <- 5 * unit
      room <- right - left - sum(widths * unit + gap) - (length(labels) - 1) * 9 * unit
      if (sum(sw) > room) {
        cex <- max(0.70, floor(11 * cex * room / sum(sw)) / 11)
        sw <- strwidth(labels, cex = cex)
      }
      size <- sw + widths * unit + gap
      sep <- min(28 * unit, (right - left - sum(size)) / (length(labels) - 1))
      left <- (left + right - sum(size) - sep * (length(labels) - 1)) / 2
      for (i in seq_along(labels)) {
        last <- left + widths[i] * unit
        draw_symbol(i, left, last, sy)
        text(last + gap, sy, labels[i], adj = c(0, .5), cex = cex)
        left <- left + size[i] + sep
      }
    }
    key_line(
      c("Fit below 32°F", "32°F isotherm", coord),
      if (dual) c(17, 23, 23) else c(15, 18, 18),
      38 / H,
      function(i, a, b, y) {
        if (i == 1) {
          rect(a, y - 5 / H, b, y + 5 / H, col = cold, border = ink, lwd = .9)
        }
        if (i == 2) {
          segments(a, y, b, y, col = "#101F29", lwd = 1.75)
        }
        if (i == 3) segments(a, y, b, y, col = accent, lwd = 1.73, lty = "53")
      }
    )
    lbl <- c(unname(station_labels), loc)
    key_line(lbl, c(8, 8, 9), 16 / H, function(i, a, b, y) {
      points(
        (a + b) / 2,
        y,
        pch = c(22, 21, 21)[i],
        bg = c(gsod_col, raws_col, accent)[i],
        col = "white",
        lwd = .65,
        cex = c(1.08, 1.25, 1.45)[i]
      )
    })
    text(centerx, 38 / H, "Longitude", cex = 1.02)
    message(loc, "    ", nrow(selected), " stations in the section band.")
    invisible(path)
  }
  draw()
  files <- file.path(od, c("US_AZ_locator.pdf", "US_AZ_Warm_Springs.pdf"))
  stopifnot(all(file.exists(files)), all(file.size(files) > 1000))
  message("US figures saved in ", normalizePath(od))
  invisible(files)
}
