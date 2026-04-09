# ============================================================
# Weight diagnostics: extraction helpers
# ============================================================


#' Gini coefficient of a weight vector
#'
#' Computes the Gini coefficient as a measure of inequality for a vector
#' of non-negative weights.
#'
#' @param w Numeric vector of weights.
#'
#' @return Numeric scalar giving the Gini coefficient, or \code{NA} if
#'   undefined.
#' @export
gini_coefficient <- function(w) {
  w <- as.numeric(w)
  w <- w[is.finite(w) & w >= 0]
  if (length(w) == 0) return(NA_real_)
  if (sum(w) == 0) return(NA_real_)

  w <- sort(w)
  n <- length(w)
  idx <- seq_len(n)

  (2 * sum(idx * w) / (n * sum(w))) - (n + 1) / n
}

#' Summarize weight distribution
#'
#' Computes summary statistics for a vector of weights, including effective
#' sample size (ESS), quantiles, and inequality measures.
#'
#' @param w Numeric vector of weights.
#'
#' @return Data frame with summary statistics.
#' @seealso \code{\link{effective_sample_size}},
#'   \code{\link{gini_coefficient}},
#'   \code{\link{q95_weight}}
#' @export
summarize_weight_vector <- function(w) {
  w <- as.numeric(w)
  w <- w[is.finite(w)]

  if (length(w) == 0) {
    return(data.frame(
      n_cases = 0,
      effective_sample_size = NA_real_,
      ess_fraction = NA_real_,
      max_weight = NA_real_,
      q95_weight = NA_real_,
      q99_weight = NA_real_,
      gini = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  ess <- effective_sample_size(w)

  data.frame(
    n_cases = length(w),
    effective_sample_size = ess,
    ess_fraction = ess / length(w),
    max_weight = max(w),
    q95_weight = q95_weight(w),
    q99_weight = as.numeric(stats::quantile(w, 0.99, na.rm = TRUE)),
    gini = gini_coefficient(w),
    stringsAsFactors = FALSE
  )
}


#' Summarize weight diagnostics by group
#'
#' Aggregates weight-diagnostic summaries across groups defined by one or
#' more variables, computing means and variability of key diagnostics such
#' as effective sample size and weight dispersion.
#'
#' @param x Data frame containing weight diagnostics (e.g., output from
#'   \code{\link{summarize_weight_vector}}).
#' @param group_vars Character vector of column names used to define groups.
#'
#' @return Data frame with group-level summary statistics.
#' @seealso \code{\link{summarize_weight_vector}}
#' @export
summarize_weight_diagnostics <- function(x,
                                         group_vars = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator")) {
  split_idx <- interaction(x[, group_vars], drop = TRUE, lex.order = TRUE)
  pieces <- split(x, split_idx)

  out <- lapply(pieces, function(d) {
    first <- d[1, group_vars, drop = FALSE]

    data.frame(
      first,
      n = nrow(d),
      mean_ess = mean(d$effective_sample_size, na.rm = TRUE),
      mean_ess_fraction = mean(d$ess_fraction, na.rm = TRUE),
      mean_max_weight = mean(d$max_weight, na.rm = TRUE),
      mean_q95_weight = mean(d$q95_weight, na.rm = TRUE),
      mean_gini = mean(d$gini, na.rm = TRUE),
      sd_ess_fraction = stats::sd(d$ess_fraction, na.rm = TRUE),
      sd_max_weight = stats::sd(d$max_weight, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
}



#' Effective sample size of a weight vector
#'
#' Computes the effective sample size (ESS) associated with a vector of
#' non-negative weights, defined as the inverse of the sum of squared
#' normalized weights.
#'
#' @param w Numeric vector of weights.
#'
#' @return Numeric scalar giving the effective sample size, or \code{NA}
#'   if undefined.
#' @export
effective_sample_size <- function(w) {
  w <- as.numeric(w)
  w <- w[is.finite(w) & w >= 0]
  if (length(w) == 0) return(NA_real_)
  s <- sum(w)
  if (s <= 0) return(NA_real_)
  w <- w / s
  1 / sum(w^2)
}


#' 95th percentile of weight distribution
#'
#' Computes the 95th percentile of a vector of non-negative weights.
#'
#' @param w Numeric vector of weights.
#'
#' @return Numeric scalar giving the 95th percentile, or \code{NA} if
#'   undefined.
#' @export
q95_weight <- function(w) {
  w <- as.numeric(w)
  w <- w[is.finite(w) & w >= 0]
  if (length(w) == 0) return(NA_real_)
  as.numeric(stats::quantile(w, probs = 0.95, na.rm = TRUE))
}
