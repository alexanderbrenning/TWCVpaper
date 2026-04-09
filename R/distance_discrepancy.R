#' One-dimensional Wasserstein distance
#'
#' Computes an empirical approximation of the first Wasserstein distance
#' between two numeric samples using quantile matching.
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#'
#' @return Numeric scalar representing the Wasserstein distance.
#' @export
wasserstein_1d <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)

  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  x <- sort(x)
  y <- sort(y)

  if (length(x) == 0 || length(y) == 0) {
    stop("x and y must both be non-empty.", call. = FALSE)
  }

  p <- seq(0, 1, length.out = max(length(x), length(y)))

  xq <- stats::quantile(x, probs = p, type = 8, names = FALSE, na.rm = TRUE)
  yq <- stats::quantile(y, probs = p, type = 8, names = FALSE, na.rm = TRUE)

  mean(abs(xq - yq))
}


#' Compute prediction-distance discrepancies across estimators
#'
#' Compares the distribution of realized prediction distances from different
#' validation schemes to the distribution of target-domain distances.
#'
#' @param res Result object produced by a validation workflow containing
#'   \code{tasks$grid_tasks$d}.
#'
#' @return Named list of discrepancy summaries.
#' @export
compute_distance_discrepancies <- function(res) {
  if (is.null(res$tasks) || is.null(res$tasks$grid_tasks)) {
    stop("res must contain tasks$grid_tasks.", call. = FALSE)
  }

  d_grid <- res$tasks$grid_tasks$d

  schemes <- list(
    loocv = c("loocv", "losses"),
    cv_random = c("cv_random", "losses"),
    cv_spatial = c("cv_spatial", "losses"),
    buffered_loo = c("buffered_loo", "results", "losses"),
    cv_knndm_geo = c("cv_knndm_geo", "losses"),
    cv_knndm_feature = c("cv_knndm_feature", "losses"),
    cv_knndm_feature_extended = c("cv_knndm_feature_extended", "losses")
  )

  out <- list()

  for (nm in names(schemes)) {
    path <- schemes[[nm]]

    obj <- res
    for (p in path) {
      if (is.null(obj[[p]])) {
        obj <- NULL
        break
      }
      obj <- obj[[p]]
    }

    if (!is.null(obj) && !is.null(obj$d)) {
      out[[nm]] <- summarize_distance_discrepancy(
        d_estimator = obj$d,
        d_grid = d_grid
      )
    }
  }

  out
}


#' Summarize distance-distribution discrepancies
#'
#' Computes summary statistics comparing two distributions of prediction
#' distances, including means, medians, and Wasserstein distance.
#'
#' @param d_estimator Numeric vector of distances from an estimator.
#' @param d_grid Numeric vector of target-domain distances.
#'
#' @return Data frame with summary statistics.
#' @export
summarize_distance_discrepancy <- function(d_estimator, d_grid) {
  d_estimator <- as.numeric(d_estimator)
  d_grid <- as.numeric(d_grid)

  d_estimator <- d_estimator[is.finite(d_estimator)]
  d_grid <- d_grid[is.finite(d_grid)]

  if (length(d_estimator) == 0 || length(d_grid) == 0) {
    stop("Both d_estimator and d_grid must contain at least one finite value.", call. = FALSE)
  }

  mean_est  <- mean(d_estimator)
  mean_grid <- mean(d_grid)
  med_est   <- stats::median(d_estimator)
  med_grid  <- stats::median(d_grid)

  w1 <- wasserstein_1d(d_estimator, d_grid)

  data.frame(
    n_est = length(d_estimator),
    n_grid = length(d_grid),
    mean_est = mean_est,
    mean_grid = mean_grid,
    mean_ratio_grid_over_est = if (is.finite(mean_est) && mean_est > 0) mean_grid / mean_est else NA_real_,
    median_est = med_est,
    median_grid = med_grid,
    median_ratio_grid_over_est = if (is.finite(med_est) && med_est > 0) med_grid / med_est else NA_real_,
    w1 = w1,
    w1_over_mean_grid = if (is.finite(mean_grid) && mean_grid > 0) w1 / mean_grid else NA_real_,
    min_est = min(d_estimator),
    max_est = max(d_estimator),
    min_grid = min(d_grid),
    max_grid = max(d_grid),
    frac_grid_above_max_est = mean(d_grid > max(d_estimator)),
    stringsAsFactors = FALSE
  )
}


#' Bind distance-discrepancy summaries
#'
#' Combines a list of discrepancy summaries into a single data frame.
#'
#' @param dist_list Named list of discrepancy summaries.
#'
#' @return Data frame with an \code{estimator} column.
#' @export
bind_distance_discrepancies <- function(dist_list) {
  if (length(dist_list) == 0) {
    return(NULL)
  }

  out <- do.call(
    rbind,
    lapply(names(dist_list), function(nm) {
      cbind(estimator = nm, dist_list[[nm]], stringsAsFactors = FALSE)
    })
  )

  rownames(out) <- NULL
  out
}


#' Plot distance-discrepancy metrics
#'
#' Visualizes selected discrepancy metrics across validation schemes.
#'
#' @param res Result object containing \code{distance_discrepancy_table}.
#' @param metric Metric to visualize.
#'
#' @return A ggplot object.
#' @export
plot_distance_discrepancy <- function(res,
                                      metric = c("mean_ratio_grid_over_est",
                                                 "w1_over_mean_grid",
                                                 "frac_grid_above_max_est")) {
  metric <- match.arg(metric)

  if (is.null(res$distance_discrepancy_table)) {
    stop("res does not contain distance_discrepancy_table.", call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.", call. = FALSE)
  }

  df <- res$distance_discrepancy_table[, c("estimator", metric)]
  names(df)[2] <- "value"

  df$estimator <- factor(df$estimator, levels = df$estimator)

  ggplot2::ggplot(df, ggplot2::aes(x = estimator, y = value)) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::coord_flip() +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      x = NULL,
      y = metric,
      title = "Prediction-distance discrepancy by estimator"
    )
}
