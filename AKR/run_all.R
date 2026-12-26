# Run from the project root after setup.R.
source("illustrations.R", local = TRUE)
source("simulation/simulation.R", local = TRUE)
runs <- run_akrr_experiments()
source("simulation/simulation_plots.R", local = TRUE)
source("applications/AKR_real_data.R", local = TRUE)
source("verify.R", local = TRUE)
