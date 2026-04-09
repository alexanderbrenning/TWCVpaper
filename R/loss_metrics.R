
#' Compute pointwise prediction errors
#'
#' Computes residuals and derived error metrics for observed and predicted values.
#'
#' @param obs Numeric vector of observations.
#' @param pred Numeric vector of predictions.
#'
#' @return Data frame with columns:
#'   \describe{
#'     \item{obs}{Observed values}
#'     \item{pred}{Predicted values}
#'     \item{error}{Residuals (obs - pred)}
#'     \item{se}{Squared errors}
#'     \item{ae}{Absolute errors}
#'   }
compute_pointwise_errors <- function(obs, pred) {
  stopifnot(length(obs) == length(pred))

  err <- obs - pred

  data.frame(
    obs = obs,
    pred = pred,
    error = err,
    se = err^2,
    ae = abs(err)
  )
}



#' Summarize prediction performance
#'
#' Computes standard performance metrics from observed and predicted values.
#'
#' @param obs Numeric vector of observations.
#' @param pred Numeric vector of predictions.
#'
#' @return Named numeric vector with elements:
#'   `n`, `bias`, `mse`, `rmse`, `mae`.
summarize_prediction_performance <- function(obs, pred) {
  pe <- compute_pointwise_errors(obs, pred)

  c(
    n    = nrow(pe),
    bias = weighted_mean_safe(pe$error),
    mse  = weighted_mean_safe(pe$se),
    rmse = sqrt(weighted_mean_safe(pe$se)),
    mae  = weighted_mean_safe(pe$ae)
  )
}


# ------------------------------------------------------------
# Weighted performance summaries
# ------------------------------------------------------------


#' Compute weighted mean with safeguards
#'
#' Computes a weighted mean while handling missing values and
#' degenerate weight vectors.
#'
#' @param x Numeric vector.
#' @param w Optional numeric weights.
#'
#' @return Numeric scalar.
weighted_mean_safe <- function(x, w = NULL) {
  if (is.null(w)) {
    return(mean(x, na.rm = TRUE))
  }

  ok <- is.finite(x) & is.finite(w)
  if (!any(ok)) return(NA_real_)

  x <- x[ok]
  w <- w[ok]

  w_sum <- sum(w)
  if (!is.finite(w_sum) || w_sum <= 0) {
    return(NA_real_)
  }

  sum(w * x) / w_sum
}



#' Summarize weighted validation losses
#'
#' Computes performance metrics from a loss data frame, optionally using weights.
#'
#' @param loss_df Data frame containing columns `error`, `se`, and `ae`.
#' @param weights Optional numeric vector of weights.
#'
#' @return Named numeric vector with elements:
#'   `bias`, `mse`, `rmse`, `mae`.
summarize_losses <- function(loss_df, weights = NULL) {

  if (is.null(weights)) {
    weights <- rep(1, nrow(loss_df))
  }

  stopifnot(length(weights) == nrow(loss_df))

  # normalize weights for numerical stability (optional but useful)
  w_sum <- sum(weights)
  if (is.finite(w_sum) && w_sum > 0) {
    weights <- weights / w_sum
  }

  c(
    bias = weighted_mean_safe(loss_df$error, weights),
    mse  = weighted_mean_safe(loss_df$se, weights),
    rmse = sqrt(weighted_mean_safe(loss_df$se, weights)),
    mae  = weighted_mean_safe(loss_df$ae, weights)
  )
}


