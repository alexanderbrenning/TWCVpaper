# -------------------------------------------------------------------------
# Simulation study: generate synthetic datasets
#
# Purpose:
#   Create and save simulated datasets for the structured simulation study
#   across combinations of sampling design, trend scenario, correlation
#   range, and replicate index.
#
# Inputs:
#   - No external data files are required.
#   - Simulation settings are defined explicitly in `scenario_grid`.
#
# Outputs:
#   - Simulated dataset files written to `sim_simulations/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Existing simulation files are skipped.
#   - Random seeds are fixed for reproducibility.
#   - Parallel workers load the package code directly from the local source
#     tree, so no manual source() calls are needed.
# -------------------------------------------------------------------------

devtools::load_all()

library(parallel)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

sim_dir <- "sim_simulations"
dir.create(sim_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Study settings
# -------------------------------------------------------------------------

# Simulation design factors
sampling_designs <- c("random", "clustered", "biased")
trend_scenarios  <- c("weak", "strong")
eps_ranges       <- c(0.05, 0.10)
replicates       <- 1:50

# Fixed simulation settings
n_sample <- 200
grid_n_side <- 100
heteroskedastic_eps <- TRUE
eps_var_ratio <- 4
simulation_method <- "chol"
parallel_deterministic <- FALSE

# Parallel settings
n_workers <- 10
worker_iseed <- 20260311

# -------------------------------------------------------------------------
# Scenario grid
# -------------------------------------------------------------------------

scenario_grid <- expand.grid(
  sampling_design = sampling_designs,
  trend_scenario = trend_scenarios,
  eps_range = eps_ranges,
  replicate = replicates,
  stringsAsFactors = FALSE
)

# Randomize processing order so long-running scenarios are not systematically
# left to the end if the script is interrupted.
set.seed(worker_iseed)
scenario_grid <- scenario_grid[sample(seq_len(nrow(scenario_grid))), , drop = FALSE]

# -------------------------------------------------------------------------
# Worker function
# -------------------------------------------------------------------------

run_one_simulation <- function(i,
                               scenario_grid,
                               sim_dir = "simulations",
                               n = 200,
                               grid_n_side = 100,
                               heteroskedastic_eps = TRUE,
                               eps_var_ratio = 4,
                               simulation_method = "chol",
                               parallel_deterministic = FALSE) {
  tryCatch({
    sc <- scenario_grid[i, , drop = FALSE]

    # Reproducible scenario-specific seed
    seed_i <- 100000L + i

    filename <- make_simulation_name(
      sampling_design = sc$sampling_design,
      trend_scenario = sc$trend_scenario,
      eps_range = sc$eps_range,
      replicate = sc$replicate
    )

    filepath <- file.path(sim_dir, filename)

    if (file.exists(filepath)) {
      message("Skipping existing simulation: ", filename)
      return(data.frame(
        i = i,
        file = filename,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }

    sim_obj <- simulate_dataset(
      n = n,
      grid_n_side = grid_n_side,
      sampling_design = sc$sampling_design,
      trend_scenario = sc$trend_scenario,
      eps_range = sc$eps_range,
      replicate = sc$replicate,
      heteroskedastic_eps = heteroskedastic_eps,
      eps_var_ratio = eps_var_ratio,
      seed = seed_i,
      simulation_method = simulation_method,
      parallel_deterministic = parallel_deterministic,
      verbose = 0
    )

    save_simulation(
      sim_obj = sim_obj,
      dir = sim_dir,
      filename = filename
    )

    data.frame(
      i = i,
      file = filename,
      status = "saved",
      error = NA_character_,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      i = i,
      file = NA_character_,
      status = "error",
      error = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  })
}

# -------------------------------------------------------------------------
# Parallel execution
# -------------------------------------------------------------------------

cl <- parallel::makeCluster(n_workers, type = "PSOCK")

results <- tryCatch({
  
  # Reproducible independent RNG streams across workers
  parallel::clusterSetRNGStream(cl, iseed = worker_iseed)
  
  # Load package code on workers from the repository root
  parallel::clusterEvalQ(cl, {
    devtools::load_all(".")
    NULL
  })
  
  # Export worker function and scenario grid
  parallel::clusterExport(
    cl,
    varlist = c("scenario_grid", "run_one_simulation"),
    envir = environment()
  )
  
  # Run simulations
  parallel::parLapplyLB(
    cl,
    X = seq_len(nrow(scenario_grid)),
    fun = run_one_simulation,
    scenario_grid = scenario_grid,
    sim_dir = sim_dir,
    n = n_sample,
    grid_n_side = grid_n_side,
    heteroskedastic_eps = heteroskedastic_eps,
    eps_var_ratio = eps_var_ratio,
    simulation_method = simulation_method,
    parallel_deterministic = parallel_deterministic
  )
  
}, finally = {
  parallel::stopCluster(cl)
})


# -------------------------------------------------------------------------
# Status overview
# -------------------------------------------------------------------------

results_df <- do.call(rbind, results)

status_tab <- table(results_df$status)
print(status_tab)

print(results_df)
