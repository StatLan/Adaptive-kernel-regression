# Spatially adaptive nonparametric regression via weighted metric ball kernels

This repository reproduces Tables 1–2 and Figures 1–8 of the paper. It contains the two random-design simulations, the US and global temperature analyses, and the data required to run them. All temperatures are in degrees Fahrenheit.

## Quick start

1. Open `AKR.Rproj` in RStudio. Run `source("setup.R")` once and restart R.
2. Run `source("run_all.R")` from the project root. This fits 600 simulated datasets and the two temperature examples, writes all tables and figures under `results/` and checks them.
3. Open `report/report.Rmd` and click **Knit** to create or update `AKR_results.html` in the project root. The offline report shows Tables 1–2 and Figures 3–8 using only your local outputs.

The setup script installs missing packages and pins KRLS to the bundled version 1.7-1 (displayed as 1.7.1 in R). Use a fresh R session and an internet connection for missing dependencies. Pandoc ships with RStudio.

To run from a terminal with Pandoc installed, use

```sh
Rscript setup.R
Rscript run_all.R
Rscript -e 'rmarkdown::render("report/report.Rmd", output_file = "AKR_results.html", output_dir = getwd())'
```

For a quick figure check, run `Rscript simulation/simulation_plots.R`. This only needs the two illustrated replicates. The full simulation fits 600 datasets. Global fitting uses dense matrices and can take several minutes or longer.

## Outputs

Run scripts from the project root. Each command below also works on its own after setup.

| Command | Contents | Generated directory |
| --- | --- | --- |
| `Rscript illustrations.R` | Figure 1, normal and uniform metric ranks, and Figure 2, three kernel heatmaps | `results/illustrations/` |
| `Rscript simulation/simulation.R` | Tables 1–2, raw replicate losses, GCV selections and LaTeX | `results/simulation/` |
| `Rscript simulation/simulation_plots.R` | Figures 3–4, tuning scores, grid errors and peak heights | `results/figures_random/` |
| `Rscript applications/AKR_real_data.R` | Figures 5–8, station fits, map grids and transects | `results/applications/` |
| `Rscript verify.R` | Internal consistency checks after the full run | Console |

In the R console, `source("simulation/simulation.R")` loads the simulation functions. Call `runs <- run_akrr_experiments()` to generate the tables. The LaTeX file requires `amsmath` and `booktabs`.

## Simulation design

Each setting uses 100 independent samples, sample sizes 100, 200 and 300, and independent Gaussian noise with standard deviation 0.1. Each replicate uses the same observations for every method. The seed is `123 + offset + 10000 * n + replicate - 1`, with offsets 0 and 900000000 in Cases 1 and 2.

| Setting | Case 1 | Case 2 |
| --- | --- | --- |
| Regression function | Sawtooth plus a cosine trend | Sum of two Gaussian peaks, each with height parameter 1 and decay 75 |
| Design | Uniform on [0, 1] | Uniform on the square from −1 to 1 in both coordinates |
| Feature locations | Interior jumps at 0.25, 0.50 and 0.75 | Centers at (0.5, −0.5) and (−0.5, 0.5) |
| Initial fit | Cubic smoothing spline | Thin-plate spline |
| Integration nodes | 100 right endpoints | 20 × 20, including endpoints |
| Evaluation points | 1,000 midpoints | 100 × 100 cell centers |
| Illustration | n = 200, replicate 17 | n = 300, replicate 93 |

The pilot splines use `assist::ssr`. The roughness measure is the absolute second derivative in one dimension and the Frobenius norm of the Hessian in two dimensions. The squared mixed derivative has coefficient 2. Each kernel uses all distinct ordered pairs of integration nodes and closed metric balls. GCV chooses the regularization parameter for each weighting scheme and then selects the scheme with the lowest GCV. Only the evaluation grid enters the reported mean squared error against the true regression function. The tables multiply the mean and sample standard deviation of these errors by 100.

The figures use selected illustrations. Case 1 favors coverage on both sides of all three interior jumps. For Case 2, the original selection first identified replicates in which the GCV-selected fit had smaller grid MSE and smaller absolute errors at both peak centers than ThinPlate, then favored coverage near both centers. Use the 100-replicate tables for performance comparisons. The scripts keep these replicate IDs fixed across machines.

When tables are run first, the plotting script reuses predictions from the very same fits. It checks the simulation settings, seed, predictors and responses. Without matching files it fits only the requested replicates. Rebuild the tables after changing the model implementation. To explore other draws, change `FIGURE_SETTINGS` in `simulation/simulation_plots.R`. Verification assumes the manuscript settings.

## Temperature data

The data files in `applications/data/` are extracts from the [NOAA 2021 Global Surface Summary of the Day archive](https://www.ncei.noaa.gov/data/global-summary-of-the-day/archive/2021.tar.gz), [NOAA GHCN-Daily](https://www.ncei.noaa.gov/pub/data/ghcn/daily/) and [Natural Earth](https://www.naturalearthdata.com/). The boundary files support mapping. The station files contain the dates used in the paper.

- **United States, 15 February 2021.** The analysis averages 2,147 qualifying records at identical coordinates to obtain 2,145 fitting locations. All five methods use this full sample. The pilot is a thin-plate spline on longitude and latitude with a 20 × 20 integration grid. Eight additional RAWS observations from GHCN-Daily are plotted for local comparison only. Four are within 0.10° of the 36.70°N transect through Warm Springs Canyon.
- **World, 11 August 2021.** The analysis averages 4,937 qualifying records at 4,934 distinct coordinates, then pools locations separated by less than 3 km, yielding 4,869 sites. The coordinate table preserves the site ordering and is checked against the station records. The spherical spline from `assist::sphere` serves as both pilot and comparator. Great-circle balls use 400 Fibonacci nodes. Squared chord lengths give the same ordering of ball radii. GaussianKRLS uses the chordal distance between unit vectors. Local copies of the KRLS routines preserve this distance without altering the installed package. The default Nyström fit uses 500 landmarks and seed 1234. Temperature contrasts at Pian Rosa use the other 19 locations within 150 km.

Use `CASES`, `US_METHODS` and `WORLD_METHODS` at the top of `applications/AKR_real_data.R` to choose applications and plotted comparators. The default `MODE = "fit"` rebuilds results. Use `"redraw"` for figures from completed fits or `"auto"` to fit when the required files are missing. Custom method subsets go in separate figure directories.

An optional C routine speeds up the application kernel matrices. The scripts also work in pure R. To build the accelerator with the R compilation tools, run

```sh
cd applications/R
R CMD SHLIB ball_gram.c
cd ../..
```

## Reproducibility

The replication used R 4.5.0 on Linux, OpenBLAS with one thread, KRLS 1.7-1, assist 3.1.9, gss 2.2-9, mgcv 1.9-3, lokern 1.1-12, ggplot2 3.5.1 and patchwork 1.3.0. For strict comparisons use these versions in a separate R library. Archived sources are available from the [CRAN archive](https://cran.r-project.org/src/contrib/Archive/). Compiling archived packages can require C and Fortran build tools. 

Package versions and numerical libraries can affect the selected smoothing parameters. The checks compare the local tables with the individual replicate errors, the illustrated fits with the corresponding simulation records, and the application summaries with their local outputs.

The unmodified KRLS source archive in `vendor/` is distributed under GPL version 2 or later. See the package DESCRIPTION for authorship and license information and the [CRAN package page](https://cran.r-project.org/package=KRLS) for upstream details.
