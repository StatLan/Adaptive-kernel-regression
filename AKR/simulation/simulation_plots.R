# Figures 3 and 4 use single random-design replicates from Tables 1 and 2.
FIGURE_SETTINGS <- list(
  cases = c("case1", "case2"),
  n = c(case1 = 200L, case2 = 300L),
  replicate_id = c(case1 = 17L, case2 = 93L),
  output_dir = "../results/figures_random",
  zoom = c(0.44, 0.56)
)

plot_script_dir <- function() {
  files <- unlist(lapply(rev(sys.frames()), function(fr) fr[["ofile"]]))
  args <- commandArgs(trailingOnly = FALSE)
  files <- c(files, sub("^--file=", "", grep("^--file=", args, value = TRUE)))
  if ("-f" %in% args) {
    files <- c(files, args[match("-f", args) + 1L])
  }
  if (
    interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()
  ) {
    files <- c(files, rstudioapi::getSourceEditorContext()$path)
  }
  folders <- unique(c(dirname(files[nzchar(files)]), getwd(), file.path(getwd(), "simulation")))
  found <- folders[file.exists(file.path(folders, "simulation.R"))]
  if (!length(found)) {
    stop("Keep simulation.R and simulation_plots.R together.")
  }
  normalizePath(found[1L], mustWork = TRUE)
}

make_random_figures <- local({
  base_dir <- plot_script_dir()
  source(file.path(base_dir, "simulation.R"), local = TRUE, encoding = "UTF-8")

  # Reuse table fits when available. A standalone run fits just the requested samples.
  fit_one_case <- function(case, n, replicate_id) {
    path <- file.path(base_dir, "..", AKRR_SETTINGS$output_dir, paste0(case, "_figure.rds"))
    if (file.exists(path)) {
      r <- readRDS(path)
      a <- akrr_sample(case, n, replicate_id)
      if (
        identical(r$settings, AKRR_SETTINGS) &&
          identical(r$model_settings, MODEL_SETTINGS) &&
          identical(r$seed, a$draw_seed) &&
          identical(r$x, a$x) &&
          identical(r$y, a$y)
      ) {
        message("Using the saved table fit for ", case)
        return(r)
      }
    }
    result <- simulate_akrr(
      case,
      sizes = n,
      replicate_ids = replicate_id,
      figure_n = n,
      figure_id = replicate_id,
      progress = FALSE
    )
    result$illustration
  }

  draw_saw_truth <- function(color, width, lty) {
    for (j in 0:3) {
      u <- seq(j / 4, (j + 1) / 4, length.out = 251)
      lines(u, 0.3 * cos(2 * pi * u) + 4 * u - j, col = color, lwd = width, lty = lty)
    }
    jumps <- (1:4) / 4
    after <- 0.3 * cos(2 * pi * jumps)
    points(jumps, after + 1, pch = 21, cex = .53, bg = "white", col = color, lwd = .85)
    points(jumps, after, pch = 16, cex = .47, col = color)
  }

  pdf_method_label <- function(label) sub("-", "\u00ad", label, fixed = TRUE)

  # Compare the curves on the full interval and near the central jump.
  draw_curve_pdf <- function(r, file, zoom = c(.44, .56)) {
    styles <- data.frame(
      row.names = c(
        "Truth",
        "GCV-selected",
        "ThinPlate",
        "SSANOVA",
        "GaussianKRLS",
        "AdaptivePS",
        "Cubic",
        "Lokern",
        "DDASS"
      ),
      color = c(
        "#9F291F",
        "#18242D",
        "#705695",
        "#AD4A83",
        "#CC521D",
        "#007A62",
        "#2665AB",
        "#A97010",
        "#478FA5"
      ),
      lty = c("solid", "solid", "solid", "7122", "72", "33", "44", "7313", "2622"),
      lwd = c(1.9, 1.7, 1.9, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3),
      stringsAsFactors = FALSE
    )
    methods <- colnames(r$pred)
    stopifnot(all(methods %in% rownames(styles)))
    styles <- styles[rownames(styles) %in% c("Truth", methods), , drop = FALSE]
    cols <- setNames(styles$color, rownames(styles))
    lty <- setNames(styles$lty, rownames(styles))
    widths <- setNames(styles$lwd, rownames(styles))
    labels <- c("Observed", names(cols))
    grDevices::pdf(
      file,
      width = 10.7,
      height = 4.5,
      useDingbats = FALSE,
      encoding = "ISOLatin1.enc"
    )
    on.exit(dev.off(), add = TRUE)
    layout(rbind(c(1, 1), c(2, 3)), widths = c(2.7, 1.28), heights = c(.50, 2.25))
    par(
      family = "sans",
      cex = .94,
      bg = "white",
      fg = "#34434B",
      col.lab = "#25313B",
      col.axis = "#394650",
      col.main = "#24313A",
      tcl = -.25,
      las = 1,
      mgp = c(2.45, .55, 0),
      xaxs = "i",
      yaxs = "i",
      bty = "l",
      oma = c(.15, .5, .25, .45),
      mar = rep(0, 4)
    )
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    key_x <- rep(seq(.055, .84, length.out = 5L), each = 2L)[seq_along(labels)]
    key_y <- rep(c(.68, .31), 5L)[seq_along(labels)]
    points(key_x[1] + .019, key_y[1], pch = 16, cex = .70, col = "#89929A")
    segments(
      key_x[-1],
      key_y[-1],
      key_x[-1] + .038,
      key_y[-1],
      col = cols,
      lty = lty,
      lwd = widths
    )
    text(
      key_x + .048,
      key_y,
      pdf_method_label(labels),
      adj = c(0, .5),
      cex = .86,
      col = "#24313A"
    )
    for (detail in c(FALSE, TRUE)) {
      lim <- if (detail) zoom else c(0, 1)
      obs <- r$x[, 1] >= lim[1] & r$x[, 1] <= lim[2]
      idx <- r$grid[, 1] >= lim[1] & r$grid[, 1] <= lim[2]
      yr <- extendrange(range(r$y[obs], r$truth[idx], r$pred[idx, ]), f = .075)
      par(mar = if (detail) c(3.55, 3.25, 2.4, .6) else c(3.55, 4.1, 2.4, .7))
      plot(
        NA,
        xlim = if (detail) lim else extendrange(lim, f = .012),
        ylim = yr,
        xlab = expression(x),
        ylab = if (detail) "" else expression(y),
        cex.axis = .89,
        cex.lab = .96
      )
      abline(h = axTicks(2), col = "#E7EBED", lwd = .72)
      if (!detail) {
        abline(v = zoom, lty = 3, col = "#A4ADB2", lwd = .85)
      }
      points(r$x[, 1], r$y, pch = 16, cex = if (detail) .70 else .54, col = "#89929A")
      for (method in c(setdiff(names(cols), c("Truth", "GCV-selected")), "GCV-selected")) {
        lines(
          r$grid[, 1],
          r$pred[, method],
          col = cols[method],
          lty = lty[method],
          lwd = widths[method]
        )
      }
      draw_saw_truth(cols["Truth"], widths["Truth"], lty["Truth"])
      label <- if (detail) sprintf("Detail at x = %.2f to %.2f", zoom[1], zoom[2]) else "Case 1"
      title(
        label,
        adj = .5,
        line = .7,
        font.main = if (detail) 1L else 2L,
        cex.main = if (detail) .97 else 1.12
      )
    }
  }

  draw_surface <- function(u, z, name, limits, label_z) {
    center <- unlist(peak_centers(), use.names = FALSE)
    idx <- sort(unique(c(
      seq.int(1L, length(u), by = 5L),
      vapply(center, function(a) which.min(abs(u - a)), integer(1L))
    )))
    v <- u[idx]
    zz <- matrix(z, nrow = length(u))[idx, idx]
    n <- length(v)
    faces <- (zz[-1L, -1L] + zz[-n, -1L] + zz[-1L, -n] + zz[-n, -n]) / 4
    palette <- grDevices::hcl.colors(129, "Blue-Red 3", rev = FALSE)
    scale_max <- max(abs(limits))
    face.col <- palette[findInterval(
      faces,
      seq(-scale_max, scale_max, length.out = 130L),
      all.inside = TRUE
    )]
    view <- persp(
      v,
      v,
      zz,
      theta = -33,
      phi = 28,
      expand = 0.69,
      d = 4.5,
      zlim = limits,
      col = face.col,
      border = "#3443577D",
      lwd = 0.43,
      shade = NA,
      box = FALSE,
      axes = FALSE
    )

    lo <- min(v)
    hi <- max(v)
    z0 <- limits[1]
    project <- function(x, y, z) trans3d(x, y, z, view)
    axis_col <- "#536875"

    lines(project(c(lo, hi), lo, z0), col = axis_col)
    lines(project(lo, c(lo, hi), z0), col = axis_col)
    lines(project(lo, hi, limits), col = axis_col)

    axis_text <- function(x, y, z, label, dx, dy, ...) {
      p <- project(x, y, z)
      text(p$x + xinch(dx), p$y + yinch(dy), labels = label, col = axis_col, xpd = NA, ...)
    }

    axis_text(lo, lo, z0, lo, 0, -0.075, cex = 0.77)
    axis_text(c(0, hi), lo, z0, c(0, hi), 0.02, -0.075, cex = 0.77)
    axis_text(lo, c(0, hi), z0, c(0, hi), -0.075, -0.045, cex = 0.77)

    zticks <- pretty(limits, n = 4)
    zticks <- zticks[zticks >= z0 & zticks <= limits[2]]
    axis_text(lo, hi, zticks, zticks, -0.045, 0, adj = c(1, 0.5), cex = 0.77)

    axis_text(0, lo, z0, expression(x[1]), 0.067, -0.221, srt = 20, cex = 0.92)
    axis_text(lo, 0, z0, expression(x[2]), -0.235, -0.142, srt = -43, cex = 0.92)
    if (label_z) {
      mtext(expression(y), side = 2, line = 0.84, cex = 0.98)
    }
    title(pdf_method_label(name), line = .02, cex.main = 1.05)
  }

  # Use a common view and vertical scale for the six surfaces.
  draw_bivariate_pdf <- function(r, file) {
    surfaces <- cbind("True surface" = r$truth, r$pred)
    u <- sort(unique(r$grid[, 1L]))
    stopifnot(length(u)^2 == nrow(surfaces))
    limits <- c(
      min(-.3, floor(10 * min(surfaces)) / 10),
      max(AKRR_SETTINGS$peak$A * 1.05, ceiling(10 * max(surfaces)) / 10)
    )
    grDevices::pdf(
      file,
      width = 10,
      height = 6.75,
      useDingbats = FALSE,
      encoding = "ISOLatin1.enc"
    )
    on.exit(dev.off(), add = TRUE)
    par(
      mfrow = c(2, 3),
      mar = c(.8, 1.95, 1.35, .6),
      oma = c(0, .45, .3, .05),
      cex = 1,
      ps = 11,
      family = "Helvetica"
    )
    for (j in seq_len(ncol(surfaces))) {
      draw_surface(u, surfaces[, j], colnames(surfaces)[j], limits, (j - 1L) %% 3L == 0L)
    }
  }

  function(
    cases = FIGURE_SETTINGS$cases,
    n = FIGURE_SETTINGS$n,
    replicate_id = FIGURE_SETTINGS$replicate_id,
    output_dir = FIGURE_SETTINGS$output_dir,
    zoom = FIGURE_SETTINGS$zoom
  ) {
    if (is.numeric(cases)) {
      cases <- paste0("case", cases)
    }
    if (length(n) == 1L && is.null(names(n))) {
      n <- setNames(rep(n, length(cases)), cases)
    }
    stopifnot(
      length(cases) > 0L,
      !anyDuplicated(cases),
      all(cases %in% names(akrr_examples)),
      all(cases %in% names(n)),
      all(n[cases] %in% c(100L, 200L, 300L)),
      length(zoom) == 2L,
      0 <= zoom[1],
      zoom[1] < zoom[2],
      zoom[2] <= 1
    )
    if (length(replicate_id) == 1L && is.null(names(replicate_id))) {
      replicate_id <- setNames(rep(replicate_id, length(cases)), cases)
    }
    stopifnot(
      !anyDuplicated(names(replicate_id)),
      all(cases %in% names(replicate_id)),
      all(replicate_id[cases] %in% seq_len(AKRR_SETTINGS$n_sim))
    )
    dest <- if (grepl("^(/|[A-Za-z]:)", output_dir)) {
      output_dir
    } else {
      file.path(base_dir, output_dir)
    }
    if (!dir.exists(dest)) {
      dir.create(dest, recursive = TRUE)
    }
    if (!dir.exists(dest)) {
      stop("Cannot create directory ", dest)
    }
    results <- list()
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has_seed) {
      saved_seed <- get(".Random.seed", envir = .GlobalEnv)
    }
    old_kind <- RNGkind()
    on.exit(
      {
        do.call(RNGkind, as.list(old_kind))
        if (has_seed) {
          assign(".Random.seed", saved_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      },
      add = TRUE
    )
    for (case in cases) {
      size <- unname(n[case])
      id <- replicate_id[[case]]
      message(sprintf("Drawing %s, n = %d, random replicate = %d", case, size, id))
      r <- fit_one_case(case, size, id)
      r$replicate_id <- id
      stem <- file.path(dest, sprintf("%s_random_n%d_rep%03d", case, size, id))
      file <- file.path(dest, sprintf("%s_random_n%d.pdf", case, size))
      if (case == "case1") {
        draw_curve_pdf(r, file, zoom)
      } else {
        draw_bivariate_pdf(r, file)
      }
      info <- data.frame(case = case, n = size, replicate = id, seed = r$seed)
      scores <- data.frame(info, r$selection_scores, row.names = NULL)
      check <- data.frame(
        info,
        method = names(r$mse),
        grid_size = r$grid_size,
        MSE_f0 = unname(r$mse),
        MSE_design = unname(r$mse_design),
        max_abs_diff_at_design = unname(r$max_design_discrepancy),
        row.names = NULL
      )
      write.csv(scores, paste0(stem, "_GCV.csv"), row.names = FALSE)
      write.csv(check, paste0(stem, "_check.csv"), row.names = FALSE)
      if (case == "case2") {
        centers <- do.call(rbind, peak_centers())
        idx <- vapply(
          seq_len(nrow(centers)),
          function(i) {
            err <- rowSums(abs(sweep(r$grid, 2L, centers[i, ], "-")))
            if (min(err) <= 1e-10) which.min(err) else NA_integer_
          },
          integer(1L)
        )
        if (!anyNA(idx)) {
          center_values <- data.frame(
            x1 = centers[, 1L],
            x2 = centers[, 2L],
            truth = r$truth[idx],
            r$pred[idx, , drop = FALSE],
            check.names = FALSE,
            row.names = NULL
          )
          write.csv(center_values, paste0(stem, "_centers.csv"), row.names = FALSE)
        } else {
          message("Peak centers fall outside the plotting grid.")
        }
      }
      message(sprintf(
        "GCV-selected = %s | tau = %.6g | GCV = %.6g",
        r$selected,
        scores$tau[scores$selected],
        scores$GCV[scores$selected]
      ))
      message(normalizePath(file))
      results[[case]] <- r
    }
    invisible(results)
  }
})

random_results <- make_random_figures()
