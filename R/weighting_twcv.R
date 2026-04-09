#' Tabulate empirical category proportions
#'
#' Computes empirical proportions for an integer-coded categorical variable.
#'
#' @param x Vector of category labels coercible to integer.
#' @param levels Optional vector of category levels. If `NULL`, the sorted
#'   unique values of `x` are used.
#'
#' @return Numeric vector of category proportions summing to one.
tabulate_proportions <- function(x, levels = NULL) {
  x <- as.integer(x)
  if (is.null(levels)) levels <- sort(unique(x))
  out <- table(factor(x, levels = levels))
  as.numeric(out) / sum(out)
}


#' Compute target margins for calibration weighting
#'
#' Extracts empirical target-domain margins for discretized balancing variables.
#'
#' @param grid_tasks_bal Data frame of discretized deployment-task descriptors.
#' @param balancing_vars Character vector of balancing-variable names. For each
#'   variable `v`, the function expects a column named `paste0(v, "_cat")`.
#'
#' @return Named list of empirical target margins.
compute_target_margins_generic <- function(grid_tasks_bal, balancing_vars) {
  out <- vector("list", length(balancing_vars))
  names(out) <- balancing_vars

  for (v in balancing_vars) {
    vn <- paste0(v, "_cat")
    if (!(vn %in% names(grid_tasks_bal))) {
      stop("Missing column in grid_tasks_bal: ", vn, call. = FALSE)
    }
    out[[v]] <- tabulate_proportions(grid_tasks_bal[[vn]])
  }

  out
}


#' Compute calibration weights by iterative proportional fitting
#'
#' Reweights validation tasks so that weighted empirical margins match target
#' margins for a set of discretized balancing variables.
#'
#' @param balance_df Data frame of discretized balancing variables.
#' @param target_margins Named list of target proportions for each balancing
#'   variable.
#' @param base_weights Optional numeric vector of starting weights.
#' @param max_iter Maximum number of raking iterations.
#' @param tol Convergence tolerance based on relative weight change.
#' @param verbose Verbosity level.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{weights}{Final calibration weights.}
#'     \item{converged}{Logical indicating whether convergence was reached.}
#'     \item{iterations}{Number of iterations performed.}
#'   }
rake_weights <- function(balance_df,
                         target_margins,
                         base_weights = NULL,
                         max_iter = 500,
                         tol = 1e-6,
                         verbose = 0) {

  n <- nrow(balance_df)
  if (is.null(base_weights)) {
    w <- rep(1, n)
  } else {
    w <- as.numeric(base_weights)
  }

  margin_names <- names(target_margins)

  for (iter in seq_len(max_iter)) {
    w_old <- w

    for (m in margin_names) {
      x <- as.integer(balance_df[[m]])
      levs <- seq_along(target_margins[[m]])
      target_prop <- target_margins[[m]]

      current_totals <- tapply(w, factor(x, levels = levs), sum)
      current_totals[is.na(current_totals)] <- 0

      target_totals <- sum(w) * target_prop

      adj <- rep(1, length(levs))
      ok <- current_totals > 0

      adj[ok] <- target_totals[ok] / current_totals[ok]
      adj[!ok] <- NA_real_

      valid <- !is.na(adj[x])
      w[valid] <- w[valid] * adj[x[valid]]
    }

    rel_change <- max(abs(w - w_old) / pmax(abs(w_old), 1e-12))

    if (verbose >= 2) {
      log_message(verbose, 2, "  raking iter ", iter,
                  ", max relative change = ", format(rel_change, digits = 3))
    }

    if (rel_change < tol) break
  }

  converged <- iter < max_iter || rel_change < tol

  list(
    weights = w,
    converged = converged,
    iterations = iter
  )
}


#' Normalize weights to unit mean
#'
#' @param w Numeric weight vector.
#'
#' @return Numeric vector with mean equal to one.
normalize_weights <- function(w) {
  w / mean(w)
}


#' Shrink weights towards uniform weights
#'
#' Applies convex shrinkage to reduce weight dispersion.
#'
#' @param w Numeric weight vector.
#' @param lambda Shrinkage parameter in `[0, 1]`. `0` leaves weights unchanged
#'   after normalization; `1` yields uniform weights.
#'
#' @return Numeric vector of shrunk weights with mean equal to one.
shrink_weights <- function(w, lambda = 0) {
  stopifnot(lambda >= 0, lambda <= 1)
  w <- normalize_weights(w)
  (1 - lambda) * w + lambda
}


#' Compute distance-weighted CV weights
#'
#' Constructs calibration weights that match the distribution of prediction
#' distance `d` between validation tasks and deployment tasks.
#'
#' @param sample_tasks Validation-task data frame containing a continuous `d`
#'   column.
#' @param grid_tasks Deployment-task data frame containing a continuous `d`
#'   column.
#' @param balance_by Quantile spacing used for discretizing `d`.
#' @param shrink_lambda Shrinkage parameter applied after calibration.
#' @param verbose Verbosity level.
#'
#' @return A list containing calibration weights and metadata.
compute_dwcv_weights <- function(sample_tasks,
                                 grid_tasks,
                                 balance_by = 0.2,
                                 shrink_lambda = 0,
                                 verbose = 0) {

  bal <- prepare_balanced_tasks_cv(
    loss_df = sample_tasks,
    grid_tasks = grid_tasks,
    balancing_vars = "d",
    by = balance_by
  )

  balance_df <- data.frame(d = bal$sample_tasks_bal$d_cat)

  target_margins <- compute_target_margins_generic(
    grid_tasks_bal = bal$grid_tasks_bal,
    balancing_vars = "d"
  )

  out <- rake_weights(
    balance_df = balance_df,
    target_margins = target_margins,
    verbose = verbose
  )

  out$weights_raw <- normalize_weights(out$weights)
  out$weights <- shrink_weights(out$weights_raw, lambda = shrink_lambda)
  out$shrink_lambda <- shrink_lambda
  out$balancing_vars <- "d"

  out
}


#' Compute target-weighted CV weights
#'
#' Constructs calibration weights that match the empirical margins of selected
#' task descriptors between validation tasks and deployment tasks.
#'
#' @param sample_tasks_bal Validation-task data frame with discretized balancing
#'   variables.
#' @param grid_tasks_bal Deployment-task data frame with discretized balancing
#'   variables.
#' @param balancing_vars Character vector of balancing-variable names.
#' @param shrink_lambda Shrinkage parameter applied after calibration.
#' @param verbose Verbosity level.
#'
#' @return A list containing calibration weights and metadata.
compute_twcv_weights <- function(sample_tasks_bal,
                                 grid_tasks_bal,
                                 balancing_vars,
                                 shrink_lambda = 0,
                                 verbose = 0) {
  balance_df <- as.data.frame(
    lapply(balancing_vars, function(v) sample_tasks_bal[[paste0(v, "_cat")]])
  )
  names(balance_df) <- balancing_vars

  target_margins <- compute_target_margins_generic(
    grid_tasks_bal = grid_tasks_bal,
    balancing_vars = balancing_vars
  )

  out <- rake_weights(
    balance_df = balance_df,
    target_margins = target_margins,
    verbose = verbose
  )

  out$weights_raw <- normalize_weights(out$weights)
  out$weights <- shrink_weights(out$weights_raw, lambda = shrink_lambda)
  out$shrink_lambda <- shrink_lambda
  out$balancing_vars <- balancing_vars

  out
}


#' Create a TWCV specification
#'
#' Defines one TWCV weighting configuration, including balancing variables,
#' discretization level, and shrinkage strength.
#'
#' @param predictor_vars Character vector of predictor variables.
#' @param include_distance Logical; include prediction distance `d`.
#' @param balance_by Quantile spacing used for discretization.
#' @param shrink_lambda Shrinkage parameter for calibration weights.
#' @param name Name of the specification.
#'
#' @return Named list with one TWCV specification.
make_twcv_specs <- function(predictor_vars,
                            include_distance = TRUE,
                            balance_by = 0.2,
                            shrink_lambda = 0.2,
                            name = "twcv_extended") {
  balancing_vars <- predictor_vars
  if (include_distance) {
    balancing_vars <- c(balancing_vars, "d")
  }

  specs <- list()
  specs[[name]] <- list(
    balancing_vars = balancing_vars,
    balance_by = balance_by,
    shrink_lambda = shrink_lambda
  )
  specs
}


#' Create a standard TWCV specification set
#'
#' @param predictor_vars Character vector of focal predictor variables.
#' @param env_vars Character vector of environmental variables for an extended
#'   specification.
#' @param include_distance Logical; include prediction distance `d`.
#' @param balance_by Quantile spacing used for discretization.
#' @param shrink_lambda Shrinkage parameter for calibration weights.
#'
#' @return Named list of TWCV specifications.
make_default_twcv_spec_set <- function(predictor_vars,
                                       env_vars = predictor_vars,
                                       include_distance = TRUE,
                                       balance_by = 0.2,
                                       shrink_lambda = 0.2) {
  list(
    standard = make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = include_distance,
      balance_by = balance_by,
      shrink_lambda = shrink_lambda,
      name = "twcv"
    ),
    extended = make_twcv_specs(
      predictor_vars = env_vars,
      include_distance = include_distance,
      balance_by = balance_by,
      shrink_lambda = shrink_lambda,
      name = "twcv_extended"
    )
  )
}


#' Create a full TWCV specification set
#'
#' Builds a set of coarse and fine TWCV specifications for standard and extended
#' balancing-variable sets.
#'
#' @param predictor_vars Character vector of focal predictor variables.
#' @param env_vars Character vector of environmental variables for extended
#'   specifications.
#' @param include_distance Logical; include prediction distance `d`.
#' @param balance_by Quantile spacing used for coarse discretization.
#' @param shrink_lambda Shrinkage parameter for calibration weights.
#' @param fine_balance_by Quantile spacing used for fine discretization.
#'
#' @return Named list of TWCV specifications.
make_twcv_spec_set_full <- function(predictor_vars,
                                    env_vars = predictor_vars,
                                    include_distance = TRUE,
                                    balance_by = 0.2,
                                    shrink_lambda = 0.2,
                                    fine_balance_by = 0.1) {
  c(
    make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = include_distance,
      balance_by = balance_by,
      shrink_lambda = shrink_lambda,
      name = "twcv"
    ),
    make_twcv_specs(
      predictor_vars = env_vars,
      include_distance = include_distance,
      balance_by = balance_by,
      shrink_lambda = shrink_lambda,
      name = "twcv_extended"
    ),
    make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = include_distance,
      balance_by = fine_balance_by,
      shrink_lambda = shrink_lambda,
      name = "twcv_fine"
    ),
    make_twcv_specs(
      predictor_vars = env_vars,
      include_distance = include_distance,
      balance_by = fine_balance_by,
      shrink_lambda = shrink_lambda,
      name = "twcv_extended_fine"
    )
  )
}


#' Estimate deployment-oriented predictive performance from CV tasks
#'
#' Computes validation losses for a given cross-validation design, augments them
#' with realized task descriptors, and summarizes predictive performance under
#' several estimators targeting different task distributions. In addition to the
#' unweighted estimator, the function computes distance-weighted CV (DWCV),
#' target-weighted CV (TWCV), and optionally importance-weighted CV (IWCV).
#'
#' Model fitting and prediction are supplied explicitly through `fit_fun` and
#' `predict_fun`, allowing the shared estimator engine to be reused across case
#' studies without redefining global adapter functions.
#'
#' @param sample_dat Data frame of sampled observations used for validation.
#'   Must contain an ID column and the response variable.
#' @param grid_dat Data frame representing deployment or prediction locations.
#' @param folds Integer vector of fold assignments for `sample_dat`.
#' @param model Character string identifying the prediction model.
#' @param response Optional response variable name. If `NULL`, the function
#'   tries `z` and then `outcome`.
#' @param fit_fun Model-fitting function passed to [compute_cv_losses()]. It
#'   must accept at least `train_dat`, `model`, and `response`.
#' @param predict_fun Prediction function passed to [compute_cv_losses()]. It
#'   must accept a fitted model object and `newdata`.
#' @param verbose Verbosity level.
#' @param twcv_specs Optional named list of TWCV specifications. Each
#'   specification must contain `balancing_vars`, `balance_by`, and
#'   `shrink_lambda`. If `NULL`, a default extended TWCV specification is used.
#' @param predictor_vars Optional character vector of predictor variables used
#'   by the predictive model. If `NULL`, common non-coordinate, non-response
#'   variables are inferred from `sample_dat` and `grid_dat`.
#' @param env_vars Optional character vector of environmental variables used as
#'   task descriptors. Defaults to `predictor_vars`.
#' @param iwcv_vars Optional character vector of variables for IWCV density-ratio
#'   estimation. If `NULL`, `env_vars` are used. Prediction distance `d` is
#'   appended internally when IWCV is enabled.
#' @param run_iwcv Logical; if `TRUE`, also compute IWCV.
#' @param iwcv_shrink_lambda Shrinkage parameter for IWCV weights.
#' @param ... Additional arguments passed to `fit_fun` during validation.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{losses}{Validation-loss data frame augmented with task descriptors.}
#'     \item{estimators}{Named list of performance summaries for the unweighted,
#'       DWCV, TWCV, and optionally IWCV estimators.}
#'     \item{weights}{Named list of weight objects for DWCV, TWCV, and
#'       optionally IWCV.}
#'     \item{twcv_specs}{The TWCV specification set actually used.}
#'   }
#'
#' @seealso [compute_buffered_estimators()], [compute_dwcv_weights()],
#'   [compute_twcv_weights()], [compute_iwcv_weights()]
compute_cv_estimators <- function(sample_dat,
                                  grid_dat,
                                  folds,
                                  model = c("rf", "lm", "ked_het_x1", "ked", "ked_het_pop"),
                                  response = NULL,
                                  fit_fun = fit_model,
                                  predict_fun = predict_model,
                                  verbose = 0,
                                  twcv_specs = NULL,
                                  predictor_vars = NULL,
                                  env_vars = NULL,
                                  iwcv_vars = NULL,
                                  run_iwcv = FALSE,
                                  iwcv_shrink_lambda = 0,
                                  ...) {

  model <- match.arg(model)

  response <- response %||%
    if ("z" %in% names(sample_dat)) "z" else
      if ("outcome" %in% names(sample_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  predictor_vars <- predictor_vars %||%
    intersect(
      setdiff(names(sample_dat), c("id", "set", "x", "y", "z", "outcome")),
      setdiff(names(grid_dat),   c("id", "set", "x", "y", "z", "outcome"))
    )

  env_vars <- env_vars %||% predictor_vars

  if (is.null(twcv_specs)) {
    twcv_specs <- make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = TRUE,
      balance_by = 0.2,
      shrink_lambda = 0.2,
      name = "twcv_extended"
    )
  }

  log_message(verbose, 1, "Computing CV predictions...")
  cv_losses <- compute_cv_losses(
    sample_dat = sample_dat,
    folds = folds,
    model = model,
    response = response,
    fit_fun = fit_fun,
    predict_fun = predict_fun,
    predictors = predictor_vars,
    verbose = verbose,
    ...
  )

  log_message(verbose, 1, "Computing realized task descriptors...")
  aug <- augment_cv_task_descriptors(
    cv_losses = cv_losses,
    sample_dat = sample_dat,
    grid_dat = grid_dat,
    task_vars = env_vars
  )

  cv_losses <- aug$losses
  grid_tasks <- aug$grid_tasks

  est_list <- list(
    unweighted = summarize_losses(cv_losses)
  )

  log_message(verbose, 1, "Computing DWCV weights...")
  dw <- compute_dwcv_weights(
    sample_tasks = cv_losses,
    grid_tasks = grid_tasks,
    balance_by = 0.2,
    shrink_lambda = 0,
    verbose = max(0, verbose - 1)
  )
  est_list$dwcv <- summarize_losses(cv_losses, dw$weights)

  weight_objects <- list()

  for (nm in names(twcv_specs)) {
    spec <- twcv_specs[[nm]]

    if (is.null(spec$balancing_vars) ||
        is.null(spec$balance_by) ||
        is.null(spec$shrink_lambda)) {
      stop("Malformed twcv spec for '", nm, "'.", call. = FALSE)
    }

    bal <- prepare_balanced_tasks_cv(
      loss_df = cv_losses,
      grid_tasks = grid_tasks,
      balancing_vars = spec$balancing_vars,
      by = spec$balance_by
    )

    tw <- compute_twcv_weights(
      sample_tasks_bal = bal$sample_tasks_bal,
      grid_tasks_bal = bal$grid_tasks_bal,
      balancing_vars = spec$balancing_vars,
      shrink_lambda = spec$shrink_lambda,
      verbose = max(0, verbose - 1)
    )

    est_list[[nm]] <- summarize_losses(cv_losses, tw$weights)
    weight_objects[[nm]] <- tw
  }

  if (run_iwcv) {
    iwcv_vars_use <- iwcv_vars %||% env_vars
    iwcv_vars_use <- unique(c(iwcv_vars_use, "d"))

    iw <- compute_iwcv_weights(
      sample_tasks = cv_losses,
      grid_tasks = grid_tasks,
      iwcv_vars = iwcv_vars_use,
      shrink_lambda = iwcv_shrink_lambda,
      verbose = max(0, verbose - 1)
    )

    est_list$iwcv <- summarize_losses(cv_losses, iw$weights)
    weight_objects$iwcv <- iw
  }

  list(
    losses = cv_losses,
    estimators = est_list,
    weights = c(list(dwcv = dw), weight_objects),
    twcv_specs = twcv_specs
  )
}


#' Estimate deployment-oriented predictive performance from buffered tasks
#'
#' Analogous to [compute_cv_estimators()], but based on externally generated
#' buffered validation tasks, typically from buffered leave-one-out resampling.
#' Validation losses are computed for the selected buffered tasks, augmented
#' with realized task descriptors, and summarized using unweighted, DWCV, TWCV,
#' and optionally IWCV estimators.
#'
#' Model fitting and prediction are supplied explicitly through `fit_fun` and
#' `predict_fun`, allowing the shared buffered-task estimator engine to be
#' reused across case studies without redefining global adapter functions.
#'
#' @param sample_dat Data frame of sampled observations used for validation.
#' @param grid_dat Data frame representing deployment or prediction locations.
#' @param task_obj Buffered task object, typically created by
#'   [generate_buffered_loo_tasks()].
#' @param model Character string identifying the prediction model.
#' @param response Optional response variable name. If `NULL`, the function
#'   tries `z` and then `outcome`.
#' @param fit_fun Model-fitting function passed to
#'   [compute_buffered_task_losses()]. It must accept at least `train_dat`,
#'   `model`, and `response`.
#' @param predict_fun Prediction function passed to
#'   [compute_buffered_task_losses()]. It must accept a fitted model object and
#'   `newdata`.
#' @param verbose Verbosity level.
#' @param twcv_specs Optional named list of TWCV specifications.
#' @param predictor_vars Optional character vector of predictor variables used
#'   by the predictive model.
#' @param env_vars Optional character vector of environmental variables used as
#'   task descriptors. Defaults to `predictor_vars`.
#' @param iwcv_vars Optional character vector of variables for IWCV density-ratio
#'   estimation. Prediction distance `d` is appended internally when IWCV is
#'   enabled.
#' @param run_iwcv Logical; if `TRUE`, also compute IWCV.
#' @param iwcv_shrink_lambda Shrinkage parameter for IWCV weights.
#' @param ... Additional arguments passed to `fit_fun`.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{losses}{Buffered validation-loss data frame augmented with task
#'       descriptors.}
#'     \item{sample_tasks_bal}{Currently `NULL`; retained for backward
#'       compatibility.}
#'     \item{grid_tasks_bal}{Currently `NULL`; retained for backward
#'       compatibility.}
#'     \item{estimators}{Named list of performance summaries.}
#'     \item{weights}{Named list of weight objects for DWCV, TWCV, and
#'       optionally IWCV.}
#'     \item{twcv_specs}{The TWCV specification set actually used.}
#'   }
#'
#' @seealso [compute_cv_estimators()], [generate_buffered_loo_tasks()]
compute_buffered_estimators <- function(sample_dat,
                                        grid_dat,
                                        task_obj,
                                        model = c("rf", "lm", "ked_het_x1", "ked", "ked_het_pop"),
                                        response = NULL,
                                        fit_fun = fit_model,
                                        predict_fun = predict_model,
                                        verbose = 0,
                                        twcv_specs = NULL,
                                        predictor_vars = NULL,
                                        env_vars = NULL,
                                        iwcv_vars = NULL,
                                        run_iwcv = FALSE,
                                        iwcv_shrink_lambda = 0,
                                        ...) {
  model <- match.arg(model)

  response <- response %||%
    if ("z" %in% names(sample_dat)) "z" else
      if ("outcome" %in% names(sample_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  predictor_vars <- predictor_vars %||%
    intersect(
      setdiff(names(sample_dat), c("id", "set", "x", "y", "z", "outcome")),
      setdiff(names(grid_dat),   c("id", "set", "x", "y", "z", "outcome"))
    )

  env_vars <- env_vars %||% predictor_vars

  if (is.null(twcv_specs)) {
    twcv_specs <- make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = TRUE,
      balance_by = 0.2,
      shrink_lambda = 0.2,
      name = "twcv_extended"
    )
  }

  raw_losses <- compute_buffered_task_losses(
    sample_dat = sample_dat,
    task_obj = task_obj,
    model = model,
    response = response,
    fit_fun = fit_fun,
    predict_fun = predict_fun,
    predictors = predictor_vars,
    verbose = verbose,
    ...
  )

  if (nrow(raw_losses) == 0) {
    return(list(
      losses = data.frame(),
      sample_tasks_bal = NULL,
      grid_tasks_bal = NULL,
      estimators = NULL,
      weights = NULL
    ))
  }

  aug <- augment_buffered_task_descriptors(
    task_losses = raw_losses,
    sample_dat = sample_dat,
    grid_dat = grid_dat,
    task_vars = env_vars
  )

  loss_df <- aug$losses
  grid_tasks <- aug$grid_tasks

  est_list <- list(
    unweighted = summarize_losses(loss_df)
  )

  dw <- compute_dwcv_weights(
    sample_tasks = loss_df,
    grid_tasks = grid_tasks,
    balance_by = 0.2,
    shrink_lambda = 0,
    verbose = max(0, verbose - 1)
  )
  est_list$dwcv <- summarize_losses(loss_df, dw$weights)

  weight_objects <- list()

  for (nm in names(twcv_specs)) {
    spec <- twcv_specs[[nm]]

    if (is.null(spec$balancing_vars) ||
        is.null(spec$balance_by) ||
        is.null(spec$shrink_lambda)) {
      stop("Malformed twcv spec for '", nm, "'.", call. = FALSE)
    }

    bal <- prepare_balanced_tasks_cv(
      loss_df = loss_df,
      grid_tasks = grid_tasks,
      balancing_vars = spec$balancing_vars,
      by = spec$balance_by
    )

    tw <- compute_twcv_weights(
      sample_tasks_bal = bal$sample_tasks_bal,
      grid_tasks_bal = bal$grid_tasks_bal,
      balancing_vars = spec$balancing_vars,
      shrink_lambda = spec$shrink_lambda,
      verbose = max(0, verbose - 1)
    )

    est_list[[nm]] <- summarize_losses(loss_df, tw$weights)
    weight_objects[[nm]] <- tw
  }

  if (run_iwcv) {
    iwcv_vars_use <- iwcv_vars %||% env_vars
    iwcv_vars_use <- unique(c(iwcv_vars_use, "d"))

    iw <- compute_iwcv_weights(
      sample_tasks = loss_df,
      grid_tasks = grid_tasks,
      iwcv_vars = iwcv_vars_use,
      shrink_lambda = iwcv_shrink_lambda,
      verbose = max(0, verbose - 1)
    )

    est_list$iwcv <- summarize_losses(loss_df, iw$weights)
    weight_objects$iwcv <- iw
  }

  list(
    losses = loss_df,
    sample_tasks_bal = NULL,
    grid_tasks_bal = NULL,
    estimators = est_list,
    weights = c(list(dwcv = dw), weight_objects),
    twcv_specs = twcv_specs
  )
}


#' Fit a density-ratio model for IWCV
#'
#' Fits a probabilistic classification model that discriminates deployment tasks
#' from validation tasks. The fitted odds are used as density-ratio weights.
#'
#' @param sample_tasks Validation-task data frame.
#' @param grid_tasks Deployment-task data frame.
#' @param iwcv_vars Character vector of task-descriptor variables used for the
#'   density-ratio model.
#' @param max_prob Upper clipping bound for predicted probabilities.
#' @param min_prob Lower clipping bound for predicted probabilities.
#' @param direction Direction for stepwise model selection.
#' @param trace Trace level passed to \code{stats::step()}.
#'
#' @return A list containing the fitted model and metadata.
fit_iwcv_density_ratio_model <- function(sample_tasks,
                                         grid_tasks,
                                         iwcv_vars,
                                         max_prob = 0.999,
                                         min_prob = 0.001,
                                         direction = "forward",
                                         trace = 0) {
  iwcv_vars <- intersect(iwcv_vars, intersect(names(sample_tasks), names(grid_tasks)))
  if (length(iwcv_vars) == 0) {
    stop("No common IWCV variables available.", call. = FALSE)
  }
  # stopifnot(any(iwcv_vars == "d")) # a bit hardcore...

  dat_sample <- sample_tasks[, iwcv_vars, drop = FALSE]
  dat_grid   <- grid_tasks[, iwcv_vars, drop = FALSE]

  dat_sample$.domain <- 0L
  dat_grid$.domain   <- 1L

  dat_sample$glm_weights <- nrow(dat_grid) / nrow(dat_sample)
  dat_grid$glm_weights <- 1

  dat_all <- rbind(dat_sample, dat_grid)

  # complete cases only
  keep <- stats::complete.cases(dat_all)
  dat_all <- dat_all[keep, , drop = FALSE]

  if (nrow(dat_all) == 0) {
    stop("No complete cases available for IWCV model fitting.", call. = FALSE)
  }

  null_formula <- stats::as.formula(".domain ~ 1")
  full_formula <- stats::as.formula(
    paste(".domain ~", paste(iwcv_vars, collapse = " + "))
  )

  fit_null <- stats::glm(
    formula = null_formula,
    data = dat_all,
    family = stats::binomial(),
    weights = dat_all$glm_weights
  )

  fit_iwcv <- stats::step(
    object = fit_null,
    scope = list(lower = null_formula, upper = full_formula),
    direction = direction,
    k = log(nrow(dat_all)),
    trace = trace
  )

  list(
    fit = fit_iwcv,
    iwcv_vars = iwcv_vars,
    selected_vars = attr(stats::terms(fit_iwcv), "term.labels"),
    min_prob = min_prob,
    max_prob = max_prob
  )
}


#' Predict density ratios from an IWCV model
#'
#' @param fit_obj Fitted IWCV density-ratio model object.
#' @param newdata New data for which density ratios should be predicted.
#'
#' @return Numeric vector of density ratios up to a normalizing constant.
predict_iwcv_density_ratio <- function(fit_obj, newdata) {
  p <- stats::predict(
    fit_obj$fit,
    newdata = newdata,
    type = "response"
  )

  p <- pmax(fit_obj$min_prob, pmin(fit_obj$max_prob, as.numeric(p)))

  p / (1 - p)
}


#' Compute importance weights for IWCV
#'
#' Fits a density-ratio model and converts predicted odds to normalized and
#' optionally shrunk importance weights.
#'
#' @param sample_tasks Validation-task data frame.
#' @param grid_tasks Deployment-task data frame.
#' @param iwcv_vars Character vector of task-descriptor variables used for the
#'   density-ratio model.
#' @param shrink_lambda Shrinkage parameter applied after normalization.
#' @param verbose Verbosity level.
#'
#' @return A list containing IWCV weights, selected variables, and the fitted
#'   density-ratio model.
compute_iwcv_weights <- function(sample_tasks,
                                 grid_tasks,
                                 iwcv_vars,
                                 shrink_lambda = 0,
                                 verbose = 0) {
  iwcv_vars <- intersect(iwcv_vars, intersect(names(sample_tasks), names(grid_tasks)))
  if (length(iwcv_vars) == 0) {
    stop("No common IWCV variables available.", call. = FALSE)
  }

  fit_obj <- fit_iwcv_density_ratio_model(
    sample_tasks = sample_tasks,
    grid_tasks = grid_tasks,
    iwcv_vars = iwcv_vars,
    direction = "forward",
    trace = max(0, verbose - 2)
  )

  w_raw <- predict_iwcv_density_ratio(
    fit_obj = fit_obj,
    newdata = sample_tasks[, iwcv_vars, drop = FALSE]
  )

  w_raw <- normalize_weights(w_raw)
  w <- shrink_weights(w_raw, lambda = shrink_lambda)

  list(
    weights = w,
    weights_raw = w_raw,
    shrink_lambda = shrink_lambda,
    iwcv_vars = iwcv_vars,
    selected_vars = fit_obj$selected_vars,
    fit = fit_obj$fit
  )
}

