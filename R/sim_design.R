#' Clip numeric values to the unit interval
#'
#' Restricts numeric values to the interval \eqn{[0, 1]}.
#'
#' @param x Numeric vector.
#'
#' @return Numeric vector with values truncated to \eqn{[0, 1]}.
#' @export
clip01 <- function(x) pmin(1, pmax(0, x))


#' Create a regular unit-square grid
#'
#' Generates a regular grid of points over the unit square.
#'
#' @param n_side Number of grid points per side.
#'
#' @return Data frame with columns \code{x}, \code{y}, and \code{id}.
#' @export
make_grid <- function(n_side = 100) {
  g <- expand.grid(
    x = seq(0, 1, length.out = n_side),
    y = seq(0, 1, length.out = n_side)
  )
  g$id <- seq_len(nrow(g))
  g
}


#' Exponential covariance function
#'
#' Computes an exponential covariance matrix between two sets of coordinates.
#'
#' @param coords1 Matrix or data frame of coordinates with at least two columns.
#' @param coords2 Optional second coordinate set. If omitted, an auto-covariance
#'   matrix is returned for \code{coords1}.
#' @param sigma2 Variance parameter.
#' @param range Range parameter; must be positive.
#'
#' @return Numeric covariance matrix.
#' @export
exp_covariance <- function(coords1, coords2 = NULL, sigma2 = 1, range = 0.1) {
  stopifnot(is.finite(sigma2), sigma2 >= 0)
  stopifnot(is.finite(range), range > 0)

  coords1 <- as.matrix(coords1[, 1:2, drop = FALSE])

  if (is.null(coords2)) {
    dmat <- as.matrix(stats::dist(coords1))
  } else {
    coords2 <- as.matrix(coords2[, 1:2, drop = FALSE])
    dmat <- sqrt(
      outer(coords1[, 1], coords2[, 1], "-")^2 +
        outer(coords1[, 2], coords2[, 2], "-")^2
    )
  }

  sigma2 * exp(-dmat / range)
}


# #' Draw one multivariate normal sample via Cholesky factorization
# #'
# #' Currently unused. Kept temporarily for possible later removal.
# #'
# #' @param Sigma Covariance matrix.
# #' @param mu Optional mean vector.
# #' @param jitter Diagonal jitter added for numerical stability.
# #'
# #' @return Numeric vector containing one multivariate normal realization.
# #' @keywords internal
# rmvn_chol_1 <- function(Sigma, mu = NULL, jitter = 1e-10) {
#   n <- nrow(Sigma)
#
#   if (is.null(mu)) {
#     mu <- rep(0, n)
#   }
#
#   R <- tryCatch(
#     chol(Sigma + diag(jitter, n)),
#     error = function(e) chol(Sigma + diag(jitter * 100, n))
#   )
#
#   drop(mu + t(R) %*% stats::rnorm(n))
# }


#' Prepare covariance representation for a Gaussian field
#'
#' Builds the covariance object required to simulate a Gaussian field, either
#' as a Cholesky factor or a covariance matrix depending on the simulation
#' method.
#'
#' @param xy Matrix or data frame of coordinates.
#' @param sigma2 Variance parameter.
#' @param range Range parameter.
#' @param method Simulation method, either \code{"chol"} or \code{"mvrnorm"}.
#' @param jitter Diagonal jitter added for numerical stability.
#' @param verbose Verbosity level.
#' @param label Character label used in log output.
#'
#' @return List with elements \code{Sigma} and \code{R}; exactly one is
#'   non-\code{NULL} depending on \code{method}.
#' @export
prepare_gaussian_field <- function(xy,
                                   sigma2,
                                   range,
                                   method = c("chol", "mvrnorm"),
                                   jitter = 1e-10,
                                   verbose = 0,
                                   label = "field") {
  method <- match.arg(method)

  log_message(verbose, 2, "prepare_gaussian_field(", label, "): building covariance matrix")
  Sigma <- exp_covariance(
    coords1 = xy,
    sigma2 = sigma2,
    range = range
  )

  if (method == "chol") {
    log_message(verbose, 2, "prepare_gaussian_field(", label, "): computing Cholesky factor")
    R <- chol(Sigma + diag(jitter, nrow(Sigma)))
    return(list(Sigma = NULL, R = R))
  }

  list(Sigma = Sigma, R = NULL)
}


#' Construct a linear variance profile
#'
#' Defines a linear variance function over \eqn{x_1 \in [0,1]} with a specified
#' mean variance and end-point ratio.
#'
#' @param x1 Numeric vector on the unit interval.
#' @param mean_sigma2 Mean variance level.
#' @param var_ratio Ratio between end-point variances.
#' @param decreasing Logical; if \code{TRUE}, variance decreases with \code{x1}.
#'
#' @return Numeric vector of variances.
#' @export
make_linear_variance_profile <- function(x1,
                                         mean_sigma2 = 1,
                                         var_ratio = 4,
                                         decreasing = TRUE) {
  stopifnot(all(is.finite(x1)))
  stopifnot(mean_sigma2 > 0)
  stopifnot(var_ratio >= 1)

  x1 <- clip01(x1)

  if (decreasing) {
    v0 <- 2 * mean_sigma2 * var_ratio / (var_ratio + 1)
    v1 <- 2 * mean_sigma2 / (var_ratio + 1)
  } else {
    v0 <- 2 * mean_sigma2 / (var_ratio + 1)
    v1 <- 2 * mean_sigma2 * var_ratio / (var_ratio + 1)
  }

  v0 + (v1 - v0) * x1
}


#' Sample observation locations under different designs
#'
#' Generates sampled locations in the unit square under random, clustered,
#' or biased sampling.
#'
#' @param n Number of locations.
#' @param design Sampling design.
#' @param alpha Bias parameter for biased sampling.
#' @param n_clusters Number of cluster centers for clustered sampling.
#' @param cluster_sd Standard deviation of clustered sampling around centers.
#' @param candidate_pool Currently unused.
#' @param seed Optional random seed.
#'
#' @return Data frame with columns \code{x}, \code{y}, and \code{id}; clustered
#'   designs also include \code{cluster}.
#' @export
sample_locations <- function(n = 200,
                             design = c("random", "clustered", "biased"),
                             alpha = 2,
                             n_clusters = 20,
                             cluster_sd = 0.03,
                             candidate_pool = 10000,
                             seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(n > 0)

  design <- match.arg(design)

  if (design == "random") {
    coords <- data.frame(
      x = stats::runif(n),
      y = stats::runif(n)
    )
  }

  if (design == "clustered") {
    centers <- data.frame(
      x = stats::runif(n_clusters),
      y = stats::runif(n_clusters)
    )
    cluster_id <- sample(seq_len(n_clusters), size = n, replace = TRUE)

    coords <- data.frame(
      x = stats::rnorm(n, mean = centers$x[cluster_id], sd = cluster_sd),
      y = stats::rnorm(n, mean = centers$y[cluster_id], sd = cluster_sd)
    )
    coords$x <- clip01(coords$x)
    coords$y <- clip01(coords$y)
    coords$cluster <- cluster_id
  }

  if (design == "biased") {
    if (alpha == 0) {
      x <- stats::runif(n)
    } else {
      u <- stats::runif(n)
      x <- log(1 + u * (exp(alpha) - 1)) / alpha
    }

    coords <- data.frame(
      x = x,
      y = stats::runif(n)
    )
  }

  coords$id <- seq_len(nrow(coords))
  coords
}


#' Simulate predictors and response fields on sampled and grid locations
#'
#' Simulates a spatial dataset jointly on sampled observation locations and a
#' deployment grid. Spatial predictors \code{x2} and \code{x3} share the same
#' covariance structure but are simulated independently. Residuals can be
#' homoskedastic or heteroskedastic.
#'
#' @param sample_coords Data frame of sampled coordinates with columns
#'   \code{x}, \code{y}, and \code{id}.
#' @param grid_coords Data frame of grid coordinates with columns
#'   \code{x}, \code{y}, and \code{id}.
#' @param beta Named coefficient vector with elements \code{beta0},
#'   \code{beta1}, and \code{beta2}.
#' @param x2_sigma2 Variance of the spatial predictor field.
#' @param x2_range Range of the spatial predictor field.
#' @param eps_sigma2 Variance of the residual field.
#' @param eps_range Range of the residual field.
#' @param heteroskedastic_eps Logical; if \code{TRUE}, residual variance varies
#'   linearly with \code{x1}.
#' @param eps_var_ratio End-point variance ratio for heteroskedastic residuals.
#' @param simulation_method Simulation backend, \code{"chol"} or
#'   \code{"mvrnorm"}.
#' @param jitter Diagonal jitter added for numerical stability.
#' @param parallel_deterministic Logical; prepare covariance objects in parallel.
#' @param n_cores Number of cores used for parallel preparation.
#' @param seed Optional random seed.
#' @param verbose Verbosity level.
#'
#' @return List with elements \code{sample} and \code{grid}, each a data frame
#'   containing simulated predictors, residuals, and response.
#' @export
simulate_fields <- function(sample_coords,
                            grid_coords,
                            beta = c(beta0 = 0, beta1 = 1, beta2 = 0.5),
                            x2_sigma2 = 1,
                            x2_range = 0.2,
                            eps_sigma2 = 1,
                            eps_range = 0.1,
                            heteroskedastic_eps = FALSE,
                            eps_var_ratio = 4,
                            simulation_method = c("chol", "mvrnorm"),
                            jitter = 1e-10,
                            parallel_deterministic = FALSE,
                            n_cores = 3,
                            seed = NULL,
                            verbose = 0) {
  simulation_method <- match.arg(simulation_method)

  assert_required_columns(sample_coords, c("x", "y", "id"))
  assert_required_columns(grid_coords, c("x", "y", "id"))
  stopifnot(all(c("beta0", "beta1", "beta2") %in% names(beta)))

  if (!is.null(seed)) {
    set.seed(seed)
    log_message(verbose, 2, "simulate_fields(): seed set to ", seed)
  }

  log_message(verbose, 1, "simulate_fields(): assembling locations")

  sample_df <- data.frame(
    set = "sample",
    id = sample_coords$id,
    x = sample_coords$x,
    y = sample_coords$y
  )

  grid_df <- data.frame(
    set = "grid",
    id = grid_coords$id,
    x = grid_coords$x,
    y = grid_coords$y
  )

  all_coords <- rbind(sample_df, grid_df)
  xy <- as.matrix(all_coords[, c("x", "y"), drop = FALSE])
  n_all <- nrow(xy)

  log_message(verbose, 2, "simulate_fields(): total number of locations = ", n_all)

  x1 <- xy[, 1]
  x4 <- xy[, 2]

  prepare_field <- function(field) {
    if (field %in% c("x2", "x3")) {
      prepare_gaussian_field(
        xy = xy,
        sigma2 = x2_sigma2,
        range = x2_range,
        method = simulation_method,
        jitter = jitter,
        verbose = 0,
        label = field
      )
    } else {
      prepare_gaussian_field(
        xy = xy,
        sigma2 = if (heteroskedastic_eps) 1 else eps_sigma2,
        range = eps_range,
        method = simulation_method,
        jitter = jitter,
        verbose = 0,
        label = if (heteroskedastic_eps) "eps_unit" else "eps"
      )
    }
  }

  fields_to_prepare <- c("x2", "x3", "eps")

  if (parallel_deterministic) {
    log_message(verbose, 1, "simulate_fields(): preparing covariance objects in parallel")

    if (.Platform$OS.type == "windows") {
      cl <- parallel::makeCluster(n_cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)

      parallel::clusterExport(
        cl,
        varlist = c("xy", "simulation_method", "jitter",
                    "x2_sigma2", "x2_range",
                    "eps_sigma2", "eps_range",
                    "heteroskedastic_eps",
                    "prepare_gaussian_field", "prepare_field", "exp_covariance"),
        envir = environment()
      )

      prep_list <- parallel::parLapply(cl, fields_to_prepare, prepare_field)
    } else {
      prep_list <- parallel::mclapply(fields_to_prepare, prepare_field, mc.cores = n_cores)
    }
  } else {
    log_message(verbose, 1, "simulate_fields(): preparing covariance objects sequentially")
    prep_list <- lapply(fields_to_prepare, prepare_field)
  }

  prep_x2  <- prep_list[[1]]
  prep_x3  <- prep_list[[2]]
  prep_eps <- prep_list[[3]]

  log_message(verbose, 1, "simulate_fields(): generating Gaussian draws sequentially")

  if (simulation_method == "chol") {
    z_x2  <- stats::rnorm(n_all)
    z_x3  <- stats::rnorm(n_all)
    z_eps <- stats::rnorm(n_all)

    x2 <- drop(t(prep_x2$R) %*% z_x2)
    x3 <- drop(t(prep_x3$R) %*% z_x3)
    eps_base <- drop(t(prep_eps$R) %*% z_eps)
  } else {
    x2 <- as.numeric(
      MASS::mvrnorm(
        n = 1,
        mu = rep(0, n_all),
        Sigma = prep_x2$Sigma + diag(max(jitter, 1e-12), n_all)
      )
    )

    x3 <- as.numeric(
      MASS::mvrnorm(
        n = 1,
        mu = rep(0, n_all),
        Sigma = prep_x3$Sigma + diag(max(jitter, 1e-12), n_all)
      )
    )

    eps_base <- as.numeric(
      MASS::mvrnorm(
        n = 1,
        mu = rep(0, n_all),
        Sigma = prep_eps$Sigma + diag(max(jitter, 1e-12), n_all)
      )
    )
  }

  if (heteroskedastic_eps) {
    log_message(verbose, 1, "simulate_fields(): applying heteroskedastic residual scaling")
    eps_var <- make_linear_variance_profile(
      x1 = x1,
      mean_sigma2 = eps_sigma2,
      var_ratio = eps_var_ratio,
      decreasing = TRUE
    )
    eps_sd <- sqrt(eps_var)
    eps <- eps_sd * eps_base
  } else {
    eps_var <- rep(eps_sigma2, n_all)
    eps <- eps_base
  }

  log_message(verbose, 2, "simulate_fields(): computing response")
  z <- beta["beta0"] + beta["beta1"] * x1 + beta["beta2"] * x2 + eps

  out <- data.frame(
    set = all_coords$set,
    id = all_coords$id,
    x = all_coords$x,
    y = all_coords$y,
    x1 = x1,
    x2 = x2,
    x3 = x3,
    x4 = x4,
    eps = eps,
    eps_var = eps_var,
    z = z
  )

  log_message(verbose, 1, "simulate_fields(): splitting output")

  idx_sample <- out$set == "sample"

  list(
    sample = out[idx_sample, , drop = FALSE],
    grid   = out[!idx_sample, , drop = FALSE]
  )
}
