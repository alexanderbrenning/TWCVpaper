# -------------------------------------------------------------------------
# Simulation study: analyze simulated datasets
#
# Purpose:
#   Read simulated datasets from `sim_simulations/`, run the full
#   deployment-oriented validation workflow for each dataset and model, and
#   save the resulting analysis objects to `sim_analysis/`.
#
# Inputs:
#   - Simulated dataset files in `sim_simulations/`
#
# Outputs:
#   - Analysis result files written to `sim_analysis/`
#   - Run summary written to `sim_analysis/analysis_run_summary.rds`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Existing analysis files are skipped by `run_one_analysis_file()`.
#   - Random seeds are fixed for reproducibility.
# -------------------------------------------------------------------------

devtools::load_all()

library(parallel)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

simulation_dir <- "sim_simulations"
analysis_dir <- "sim_analysis"

dir.create(analysis_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Study settings
# -------------------------------------------------------------------------

cv_seed_offset <- 500000L
n_workers <- 10
worker_iseed <- 20260312L

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

files <- sort(list.files(simulation_dir, pattern = "\\.rds$", full.names = TRUE))

if (length(files) == 0) {
  stop("No simulation files found in '", simulation_dir, "'.", call. = FALSE)
}

set.seed(worker_iseed)
files <- sample(files)

# -------------------------------------------------------------------------
# Option 1: Sequential execution
# -------------------------------------------------------------------------

# for (f in files) {
#   cat("Processing file ", f, "...\n", sep = "")
#   res <- run_one_analysis_file(f = f, analysis_dir = analysis_dir,
#                         cv_seed_offset = cv_seed_offset,
#                         verbose = 1)
# }

# -------------------------------------------------------------------------
# Parallel execution
# -------------------------------------------------------------------------

cl <- parallel::makeCluster(n_workers, type = "PSOCK")

results <- tryCatch({
  
  # Reproducible independent RNG streams across workers
  parallel::clusterSetRNGStream(cl, iseed = worker_iseed)
  
  # Initialize workers and load package code
  parallel::clusterEvalQ(cl, {
    
    # Avoid excessive nested parallelization
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
      RhpcBLASctl::blas_set_num_threads(1)
      RhpcBLASctl::omp_set_num_threads(1)
    }
    
    devtools::load_all(".")
    
    NULL
  })
  
  # Run analyses with dynamic load balancing
  parallel::parLapplyLB(
    cl,
    X = files,
    fun = run_one_analysis_file,
    analysis_dir = analysis_dir,
    cv_seed_offset = cv_seed_offset,
    verbose = 0
  )
  
}, finally = {
  parallel::stopCluster(cl)
})

# -------------------------------------------------------------------------
# Status overview
# -------------------------------------------------------------------------

results_df <- do.call(
  rbind,
  lapply(results, as.data.frame, stringsAsFactors = FALSE)
)

print(results_df)

# Status summaries
if ("rf_status" %in% names(results_df)) {
  print(table(results_df$rf_status, useNA = "ifany"))
}

if ("ked_status" %in% names(results_df)) {
  print(table(results_df$ked_status, useNA = "ifany"))
}

# Error reporting
if ("error" %in% names(results_df)) {
  error_rows <- results_df[!is.na(results_df$error) & nzchar(results_df$error), , drop = FALSE]
  if (nrow(error_rows) > 0) {
    message("Some files produced errors:")
    print(error_rows)
  }
}

# -------------------------------------------------------------------------
# Save run summary
# -------------------------------------------------------------------------

summary_file <- file.path(analysis_dir, "analysis_run_summary.rds")

saveRDS(
  results_df,
  summary_file
)

message("Saved run summary to: ", summary_file)
