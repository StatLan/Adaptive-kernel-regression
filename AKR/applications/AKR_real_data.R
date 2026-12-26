# Choose the applications, fit or redraw, and select comparison methods.
MODE <- "fit"
CASES <- c("US", "World")
US_METHODS <- c("ThinPlate", "SSANOVA", "GaussianKRLS", "AdaptivePS")
WORLD_METHODS <- c("GaussianKRLS", "SphericalSpline")

AKR_HOME <- local({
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
  folders <- unique(c(dirname(files[nzchar(files)]), getwd(), file.path(getwd(), "applications")))
  found <- folders[file.exists(file.path(folders, "R/figures.R"))]
  if (!length(found)) {
    stop("Open the project and source AKR_real_data.R.")
  }
  normalizePath(found[1L], mustWork = TRUE)
})
DATA_DIR <- file.path(AKR_HOME, "data")
OUTPUT_DIR <- file.path(dirname(AKR_HOME), "results", "applications")

input_csv <- function(file, ...) {
  read.csv(file.path(DATA_DIR, file), stringsAsFactors = FALSE, check.names = FALSE, ...)
}

run_application <- function(id, mode, methods) {
  stopifnot(id %in% c("US", "World"), mode %in% c("fit", "redraw", "auto"))
  folder <- file.path(OUTPUT_DIR, id)
  dir.create(file.path(folder, "results"), recursive = TRUE, showWarnings = FALSE)
  old <- setwd(folder)
  on.exit(setwd(old), add = TRUE)
  modules <- if (id == "US") {
    c("us_temperature", "us_plots")
  } else {
    c("world_data", "world_models", "world_results")
  }
  for (module in c("kernel", modules, "figures")) {
    source(file.path(AKR_HOME, "R", paste0(module, ".R")), local = TRUE, encoding = "UTF-8")
  }
  if (
    !requireNamespace("KRLS", quietly = TRUE) ||
      package_version(getNamespaceVersion("KRLS")) != package_version("1.7-1")
  ) {
    stop("KRLS 1.7-1 is required. Run setup.R and restart R.")
  }
  cache <- if (id == "US") {
    c(
      "Daily_full.csv",
      "Daily_grid.csv",
      "AZ_surface.csv",
      "AZ_points.csv",
      "AZ_stations.csv",
      "section_Warm_Springs.csv"
    )
  } else {
    "World_plot_data.rds"
  }
  ready <- all(file.exists(file.path("results", c(cache, "completed_1_7_1.txt"))))
  if (mode == "redraw" && !ready) {
    stop("Run fit mode first for ", id)
  }
  if (mode == "fit" || !ready) {
    unlink("results/completed_1_7_1.txt")
    dll <- file.path(AKR_HOME, "R", paste0("ball_gram", .Platform$dynlib.ext))
    if (file.exists(dll) && !is.loaded("ball_gram3")) {
      dyn.load(dll)
      on.exit(dyn.unload(dll), add = TRUE)
    }
    set.seed(1234L)
    selected <- if (id == "US") akr_us() else akr_world()
    writeLines(
      c(paste("GCV selected", selected), capture.output(sessionInfo())),
      "results/completed_1_7_1.txt"
    )
    message(id, " selected ", selected)
  }
  temperature_plots(OUTPUT_DIR, id, methods)
}

for (id in CASES) {
  run_application(id, MODE, if (id == "US") US_METHODS else WORLD_METHODS)
}
