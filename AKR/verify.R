# Check the local tables against the individual replicate errors.
verify_results <- function() {
  csv <- function(...) read.csv(file.path(...), check.names = FALSE, fileEncoding = "UTF-8-BOM")
  sim <- file.path("results", "simulation")
  actual <- csv(sim, "mse_x100.csv")
  draws <- csv(sim, "replicates.csv")
  selected <- csv(sim, "gcv_replicates.csv")
  stopifnot(
    !anyDuplicated(actual[c("case", "method")]),
    nrow(actual) == 19L,
    nrow(draws) == 5700L,
    nrow(selected) == 600L,
    all(actual$B == 100L),
    !anyDuplicated(draws[c("case", "n", "replicate", "method")]),
    all(draws$status != "failed"),
    all(is.finite(draws$MSE_truth)),
    all(draws$grid_size == ifelse(draws$case == "case1", 1000, 10000))
  )
  for (n in c(100, 200, 300)) {
    key <- paste0("n=", n)
    values <- vapply(
      seq_len(nrow(actual)),
      function(i) {
        x <- draws[draws$case == actual$case[i] & draws$n == n & draws$method == actual$method[i], ]
        stopifnot(identical(sort(x$replicate), seq_len(100)))
        sprintf("%.3f (%.3f)", 100 * mean(x$MSE_truth), 100 * sd(x$MSE_truth))
      },
      character(1)
    )
    stopifnot(all(values == actual[[key]]))
  }
  message("Both simulation tables agree with the replicate errors.")

  # Verify that the figure diagnostics come from the corresponding table fits.
  figs <- file.path("results", "figures_random")
  for (i in 1:2) {
    cs <- paste0("case", i)
    n <- c(200, 300)[i]
    id <- c(17, 93)[i]
    stem <- sprintf("%s_random_n%d_rep%03d", cs, n, id)
    f <- csv(figs, paste0(stem, "_check.csv"))
    x <- draws[draws$case == cs & draws$n == n & draws$replicate == id, ]
    x <- x[match(f$method, x$method), ]
    scores <- csv(figs, paste0(stem, "_GCV.csv"))
    chosen <- selected[selected$case == cs & selected$n == n & selected$replicate == id, ]
    stopifnot(
      nrow(f) == c(8, 5)[i],
      all(f$seed == x$draw_seed),
      nrow(chosen) == 1L,
      sum(scores$selected) == 1L,
      chosen$selected == scores$type[scores$selected],
      max(abs(f$MSE_f0 - x$MSE_truth)) < 1e-9
    )
  }

  # Check the application sample sizes, selected weights and local contrasts.
  app <- file.path("results", "applications")
  us <- file.path(app, "US", "results")
  world <- file.path(app, "World", "results")
  az <- csv(us, "AZ_stations.csv")
  canyon <- az[az$station == "Warm Springs Canyon", ]
  alps <- csv(world, "Alps_check.csv")
  check_gcv <- function(scores) {
    stopifnot(nrow(scores) == 3L, all(is.finite(scores$gcv)),
              all(scores$selected == scores$method[which.min(scores$gcv)]))
  }
  check_gcv(csv(us, "tuning_full.csv"))
  check_gcv(csv(world, "tuning.csv"))
  stopifnot(
    nrow(csv(us, "Daily_full.csv")) == 2145L,
    nrow(az) == 8L,
    nrow(canyon) == 1L,
    abs(canyon$temp_F - 24.44) < 1e-6,
    is.finite(canyon[["GCV-selected"]]),
    nrow(csv(world, "World_full.csv")) == 4869L,
    csv(world, "GaussianKRLS_tuning.csv")$KRLS == "1.7.1"
  )
  stopifnot(
    all(c("Observed", "GCV-selected", "SphericalSpline", "GaussianKRLS") %in% alps$method),
    all(is.finite(alps$drop_150km_F)),
    all(abs(alps$drop_150km_F - (alps$mean_150km - alps$Pian_Rosa)) < 1e-8)
  )
  pdfs <- c(
    file.path(
      "results",
      "illustrations",
      c("metric_rank_normal.pdf", "metric_rank_uniform.pdf", "kernel heatmaps.pdf")
    ),
    file.path(figs, c("case1_random_n200.pdf", "case2_random_n300.pdf")),
    file.path(
      app,
      "figures",
      c("US_AZ_locator.pdf", "US_AZ_Warm_Springs.pdf", "World_daily.pdf", "Alps_daily.pdf")
    )
  )
  stopifnot(all(file.exists(pdfs)), all(file.size(pdfs) > 1000L))
  message("The simulation figures and the two application checks passed.")
  invisible(TRUE)
}
verification <- verify_results()
