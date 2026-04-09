
#' Construct simulation filename
#'
#' Generates a standardized filename for a simulated dataset based on
#' sampling design, trend scenario, spatial correlation parameter
#' (`eps_range`), and replicate index.
#'
#' @param sampling_design Character; sampling design identifier.
#' @param trend_scenario Character; trend scenario identifier.
#' @param eps_range Numeric; spatial correlation range parameter (encoded as `rho`).
#' @param replicate Integer replicate index.
#' @param prefix Character prefix for the filename.
#'
#' @return Character string (filename ending in `.rds`).
make_simulation_name <- function(sampling_design,
                                 trend_scenario,
                                 eps_range,
                                 replicate,
                                 prefix = "sim") {

  rho_label <- gsub("\\.", "p", sprintf("%0.2f", eps_range))

  sprintf(
    "%s_sd-%s_trend-%s_rho-%s_rep-%04d.rds",
    prefix,
    sampling_design,
    trend_scenario,
    rho_label,
    replicate
  )
}


#' Simulate spatial dataset for TWCV experiments
#'
#' Generates a simulated dataset consisting of sampled observations and
#' a deployment grid, including spatially correlated covariates and noise.
#'
#' @param n Number of sampled observations.
#' @param grid_n_side Grid resolution (number of cells per side).
#' @param sampling_design Sampling design.
#' @param trend_scenario Trend scenario controlling regression coefficients.
#' @param beta Optional named coefficient vector.
#' @param x2_sigma2 Variance of spatial covariate.
#' @param x2_range Range parameter of spatial covariate.
#' @param eps_sigma2 Variance of noise field.
#' @param eps_range Range parameter of noise field.
#' @param heteroskedastic_eps Logical; heteroskedastic noise.
#' @param eps_var_ratio Variance ratio for heteroskedastic noise.
#' @param alpha Bias parameter for sampling design.
#' @param n_clusters Number of clusters (if clustered sampling).
#' @param cluster_sd Cluster spread.
#' @param simulation_method Simulation backend.
#' @param jitter Numerical jitter for covariance stability.
#' @param parallel_deterministic Logical; deterministic parallel simulation.
#' @param n_cores Number of cores.
#' @param seed Optional RNG seed.
#' @param replicate Replicate index.
#' @param verbose Verbosity level.
#'
#' @return Object of class `"twcv_simulated_dataset"` with elements:
#'   \describe{
#'     \item{meta}{List of simulation parameters}
#'     \item{data}{List with elements `sample` and `grid`}
#'   }
simulate_dataset <- function(
    n = 200,
    grid_n_side = 100,
    sampling_design = c("random", "clustered", "biased"),
    trend_scenario = c("weak", "strong"),
    beta = NULL,
    x2_sigma2 = 1,
    x2_range = 0.2,
    eps_sigma2 = 1,
    eps_range = 0.1,
    heteroskedastic_eps = FALSE,
    eps_var_ratio = 4,
    alpha = 2,
    n_clusters = 10,
    cluster_sd = 0.04,
    simulation_method = c("chol", "mvrnorm"),
    jitter = 1e-10,
    parallel_deterministic = FALSE,
    n_cores = 2,
    seed = NULL,
    replicate = NA_integer_,
    verbose = 0) {

  sampling_design <- match.arg(sampling_design)
  trend_scenario <- match.arg(trend_scenario)
  simulation_method <- match.arg(simulation_method)

  if (is.null(beta)) {
    beta <- switch(
      trend_scenario,
      weak   = c(beta0 = 0, beta1 = 1, beta2 = 0.5),
      strong = c(beta0 = 0, beta1 = 3, beta2 = 1)
    )
  }

  log_message(verbose, 1, "simulate_dataset(): sampling locations")
  sample_coords <- sample_locations(
    n = n,
    design = sampling_design,
    alpha = alpha,
    n_clusters = n_clusters,
    cluster_sd = cluster_sd
  )

  log_message(verbose, 1, "simulate_dataset(): creating deployment grid")
  grid_coords <- make_grid(n_side = grid_n_side)

  log_message(verbose, 1, "simulate_dataset(): simulating fields")
  fields <- simulate_fields(
    sample_coords = sample_coords,
    grid_coords = grid_coords,
    beta = beta,
    x2_sigma2 = x2_sigma2,
    x2_range = x2_range,
    eps_sigma2 = eps_sigma2,
    eps_range = eps_range,
    heteroskedastic_eps = heteroskedastic_eps,
    eps_var_ratio = eps_var_ratio,
    simulation_method = simulation_method,
    jitter = jitter,
    parallel_deterministic = parallel_deterministic,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose
  )

  assert_required_columns(fields$sample, c("x", "y"))
  assert_required_columns(fields$grid, c("x", "y"))

  structure(
    list(
      meta = list(
        replicate = replicate,
        sampling_design = sampling_design,
        trend_scenario = trend_scenario,
        beta = beta,
        n = n,
        grid_n_side = grid_n_side,
        x2_sigma2 = x2_sigma2,
        x2_range = x2_range,
        eps_sigma2 = eps_sigma2,
        eps_range = eps_range,
        heteroskedastic_eps = heteroskedastic_eps,
        eps_var_ratio = eps_var_ratio,
        alpha = alpha,
        n_clusters = n_clusters,
        cluster_sd = cluster_sd,
        simulation_method = simulation_method,
        jitter = jitter,
        parallel_deterministic = parallel_deterministic,
        n_cores = n_cores,
        seed = seed
      ),
      data = list(
        sample = fields$sample,
        grid = fields$grid
      )
    ),
    class = "twcv_simulated_dataset"
  )
}



#' Save simulated dataset
#'
#' Saves a simulated dataset object to disk as an RDS file.
#'
#' @param sim_obj Object of class `"twcv_simulated_dataset"`.
#' @param dir Output directory.
#' @param filename Optional filename. If `NULL`, generated automatically.
#' @param compress Logical; passed to `saveRDS()`.
#'
#' @return Invisibly returns file path.
save_simulation <- function(sim_obj,
                            dir = "simulations",
                            filename = NULL,
                            compress = TRUE) {

  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }

  if (is.null(filename)) {
    m <- sim_obj$meta
    filename <- make_simulation_name(
      sampling_design = m$sampling_design,
      trend_scenario = m$trend_scenario,
      eps_range = m$eps_range,
      replicate = m$replicate
    )
  }

  path <- file.path(dir, filename)
  saveRDS(sim_obj, file = path, compress = compress)
  invisible(normalizePath(path))
}



#' Load simulated dataset
#'
#' Reads a simulated dataset from an RDS file.
#'
#' @param file Path to `.rds` file.
#'
#' @return Object of class `"twcv_simulated_dataset"`.
load_simulation <- function(file) {
  readRDS(file)
}

