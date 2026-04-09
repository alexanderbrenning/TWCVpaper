#' Generate leave-one-out cross-validation folds
#'
#' Returns a fold vector corresponding to leave-one-out CV.
#'
#' @param n Number of observations.
#'
#' @return Integer vector of length `n`, where each observation is its own fold.
make_loocv_folds <- function(n) {
  seq_len(n)
}


#' Generate random k-fold cross-validation folds
#'
#' Assigns observations randomly to `k` folds.
#'
#' @param n Number of observations.
#' @param k Number of folds.
#'
#' @return Integer vector of fold assignments.
make_random_folds <- function(n, k = 10) {
  sample(rep(seq_len(k), length.out = n))
}


#' Generate spatial k-means cross-validation folds
#'
#' Partitions observations into spatial clusters using k-means on coordinates.
#'
#' @param sample_dat Data frame with columns `x` and `y`.
#' @param k Number of clusters/folds.
#'
#' @return Integer vector of fold assignments.
make_spatial_folds <- function(sample_dat, k = 10) {
  check_xy_columns(sample_dat)

  coords <- as.matrix(sample_dat[, c("x", "y")])
  km <- stats::kmeans(coords, centers = k, nstart = 20)

  km$cluster
}


#' Generate kNNDM folds using CAST
#'
#' Wrapper around \code{CAST::knndm} supporting geographical and feature-space
#' partitioning.
#'
#' @param sample_dat Training data.
#' @param grid_dat Prediction grid data.
#' @param predictor_vars Predictor variables for feature-space partitioning.
#' @param space Either `"geographical"` or `"feature"`.
#' @param k Number of folds.
#' @param maxp Maximum proportion of points per fold.
#' @param clustering Clustering method.
#' @param linkf Linkage function.
#' @param samplesize Subsampling size.
#' @param sampling Sampling strategy.
#' @param useMD Logical; use Mahalanobis distance.
#' @param seed Optional random seed.
#'
#' @return Integer vector of fold assignments with attributes containing the
#'   underlying kNNDM object.
make_knndm_folds <- function(sample_dat,
                             grid_dat,
                             predictor_vars,
                             space = c("geographical", "feature"),
                             k = 10,
                             maxp = 0.5,
                             clustering = "hierarchical",
                             linkf = "ward.D2",
                             samplesize = 1000,
                             sampling = "regular",
                             useMD = FALSE,
                             seed = NULL) {

  space <- match.arg(space)

  if (!requireNamespace("CAST", quietly = TRUE)) {
    stop("Package 'CAST' is required for kNNDM folds.", call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  if (space == "geographical") {
    tpoints <- sf::st_as_sf(sample_dat, coords = c("x", "y"), crs = NA)
    predpoints <- sf::st_as_sf(grid_dat, coords = c("x", "y"), crs = NA)

    obj <- CAST::knndm(
      tpoints = tpoints,
      predpoints = predpoints,
      space = "geographical",
      k = k,
      maxp = maxp,
      clustering = clustering,
      linkf = linkf,
      samplesize = samplesize,
      sampling = sampling,
      useMD = useMD
    )
  } else {
    keep <- intersect(predictor_vars, intersect(names(sample_dat), names(grid_dat)))
    if (length(keep) == 0) {
      stop("No common predictor variables available.", call. = FALSE)
    }

    obj <- CAST::knndm(
      tpoints = sample_dat[, keep, drop = FALSE],
      predpoints = grid_dat[, keep, drop = FALSE],
      space = "feature",
      k = k,
      maxp = maxp,
      clustering = clustering,
      linkf = linkf,
      samplesize = samplesize,
      sampling = sampling,
      useMD = useMD
    )
  }

  if (!is.null(obj$cluster)) {
    folds <- as.integer(obj$cluster)
  } else if (!is.null(obj$folds)) {
    folds <- as.integer(obj$folds)
  } else if (!is.null(obj$indx_test)) {
    folds <- integer(nrow(sample_dat))
    for (i in seq_along(obj$indx_test)) {
      folds[obj$indx_test[[i]]] <- i
    }
  } else {
    stop("Unsupported CAST::knndm output.", call. = FALSE)
  }

  attr(folds, "knndm_object") <- obj
  attr(folds, "space") <- space
  folds
}


#' Construct geographical kNNDM folds
#'
#' Convenience wrapper around \code{\link{make_knndm_folds}} that generates
#' k-nearest-neighbor distance matching (kNNDM) folds in geographical space.
#'
#' @param ... Arguments passed to \code{\link{make_knndm_folds}}. These typically
#'   include \code{sample_dat}, \code{grid_dat}, \code{predictor_vars},
#'   \code{k}, and optional control parameters.
#'
#' @return A list of fold assignments as returned by
#'   \code{\link{make_knndm_folds}}.
#'
#' @export
make_knndm_geo_folds <- function(...) {
  make_knndm_folds(..., space = "geographical")
}


#' Construct feature-space kNNDM folds
#'
#' Convenience wrapper around \code{\link{make_knndm_folds}} that generates
#' k-nearest-neighbor distance matching (kNNDM) folds in predictor (feature)
#' space.
#'
#' @param ... Arguments passed to \code{\link{make_knndm_folds}}. These typically
#'   include \code{sample_dat}, \code{grid_dat}, \code{predictor_vars},
#'   \code{k}, and optional control parameters.
#'
#' @return A list of fold assignments as returned by
#'   \code{\link{make_knndm_folds}}.
#'
#' @export
make_knndm_feature_folds <- function(...) {
  make_knndm_folds(..., space = "feature")
}




#' Generate buffered leave-one-out tasks
#'
#' Constructs buffered LOO validation tasks by excluding observations within
#' a radius around each test point.
#'
#' @param sample_dat Data with coordinates and IDs.
#' @param buffer_radii Optional vector of radii.
#' @param target_d Optional target distance distribution.
#' @param n_candidates Number of candidate radii per point.
#' @param n_tasks Optional number of tasks to retain.
#' @param radius_correction Scaling factor for derived radii.
#' @param max_holdout_frac Maximum fraction of excluded data.
#' @param min_train_n Minimum training size.
#' @param max_dist Maximum allowed prediction distance.
#' @param include_zero Logical; include zero radius.
#' @param verbose Verbosity level.
#' @param seed Optional random seed.
#'
#' @return Object of class `"twcv_buffered_tasks"`.
generate_buffered_loo_tasks <- function(sample_dat,
                                        buffer_radii = NULL,
                                        target_d = NULL,
                                        n_candidates = 30,
                                        n_tasks = NULL,
                                        radius_correction = 0.6,
                                        max_holdout_frac = 0.2,
                                        min_train_n = floor(nrow(sample_dat) / 2),
                                        max_dist = NULL,
                                        include_zero = TRUE,
                                        verbose = 0,
                                        seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  log_message(verbose, 1, "Generating buffered LOO tasks...")

  if (is.null(sample_dat$id)) {
    stop("sample_dat must contain an 'id' column.")
  }

  n <- nrow(sample_dat)
  coords <- as.matrix(sample_dat[, c("x", "y")])
  dmat <- pairwise_distance_matrix(coords)

  # ----------------------------------------------------------
  # Derive candidate radii
  # ----------------------------------------------------------
  if (is.null(buffer_radii)) {
    if (is.null(target_d)) {
      stop("Either 'buffer_radii' or 'target_d' must be provided.")
    }

    target_d <- as.numeric(target_d)
    target_d <- target_d[is.finite(target_d) & target_d > 0]

    if (length(target_d) == 0) {
      stop("'target_d' must contain at least one finite positive value.")
    }

    buffer_radii <- sort(unique(radius_correction * target_d))

    log_message(
      verbose, 1,
      "Derived ", length(buffer_radii),
      " buffer radii from target distance distribution"
    )
  } else {
    buffer_radii <- sort(unique(as.numeric(buffer_radii)))
    buffer_radii <- buffer_radii[is.finite(buffer_radii) & buffer_radii >= 0]
  }

  if (length(buffer_radii) == 0) {
    stop("No valid buffer radii available.")
  }

  n_candidates <- min(n_candidates, length(buffer_radii))

  # ----------------------------------------------------------
  # Generate candidate tasks
  # ----------------------------------------------------------
  task_list <- vector("list", length = n * n_candidates)
  k <- 1L

  for (i in seq_len(n)) {
    if (verbose >= 2 && (i %% 25 == 0 || i == n)) {
      log_message(verbose, 2, "  focal point ", i, "/", n)
    }

    sel_buffer_radii <- if (include_zero) {
      n_nonzero <- min(n_candidates - 1L, sum(buffer_radii > 0))
      c(0, if (n_nonzero > 0) sample(buffer_radii[buffer_radii > 0], size = n_nonzero, replace = FALSE) else numeric(0))
    } else {
      sample(buffer_radii, size = n_candidates, replace = FALSE)
    }

    sel_buffer_radii <- unique(sel_buffer_radii)

    for (r in sel_buffer_radii) {
      excluded_idx <- which(dmat[i, ] <= r)
      excluded_idx <- sort(unique(c(i, excluded_idx)))

      train_idx <- setdiff(seq_len(n), excluded_idx)
      test_idx <- i

      n_removed <- length(excluded_idx)
      removed_frac <- n_removed / n
      n_train <- length(train_idx)

      feasible <- TRUE
      reason <- NA_character_

      if (removed_frac > max_holdout_frac) {
        feasible <- FALSE
        reason <- "max_holdout_frac"
      }

      if (n_train < min_train_n) {
        feasible <- FALSE
        reason <- if (is.na(reason)) "min_train_n" else paste(reason, "min_train_n", sep = ";")
      }

      d_realized <- if (n_train > 0) min(dmat[i, train_idx]) else NA_real_

      if (!is.null(max_dist) && is.finite(d_realized) && d_realized > max_dist) {
        feasible <- FALSE
        reason <- if (is.na(reason)) "max_dist" else paste(reason, "max_dist", sep = ";")
      }

      task_list[[k]] <- list(
        task_id = k,
        scheme = "buffered_loo",
        test_id = sample_dat$id[test_idx],
        test_row = test_idx,
        train_rows = train_idx,
        excluded_rows = excluded_idx,
        buffer_radius = r,
        d_realized = d_realized,
        n_train = n_train,
        n_removed = n_removed,
        removed_frac = removed_frac,
        feasible = feasible,
        infeasible_reason = reason
      )

      k <- k + 1L
    }
  }

  task_list <- task_list[seq_len(k - 1L)]

  log_message(verbose, 1, "Collecting task information")

  task_info <- do.call(
    rbind,
    lapply(task_list, function(x) {
      data.frame(
        task_id = x$task_id,
        scheme = x$scheme,
        test_id = x$test_id,
        test_row = x$test_row,
        buffer_radius = x$buffer_radius,
        d_realized = x$d_realized,
        n_train = x$n_train,
        n_removed = x$n_removed,
        removed_frac = x$removed_frac,
        feasible = x$feasible,
        infeasible_reason = if (is.na(x$infeasible_reason)) "" else x$infeasible_reason,
        stringsAsFactors = FALSE
      )
    })
  )

  rownames(task_info) <- NULL

  # ----------------------------------------------------------
  # Restrict to feasible candidates
  # ----------------------------------------------------------
  feasible_idx <- which(task_info$feasible & is.finite(task_info$d_realized))

  if (length(feasible_idx) == 0) {
    warning("No feasible buffered tasks were generated.")
    return(structure(
      list(
        candidate_task_info = task_info,
        candidate_task_list = task_list,
        task_info = NULL,
        task_list = NULL,
        buffer_radii = buffer_radii,
        constraints = list(
          max_holdout_frac = max_holdout_frac,
          min_train_n = min_train_n,
          max_dist = max_dist
        )
      ),
      class = "twcv_buffered_tasks"
    ))
  }

  log_message(
    verbose, 1,
    "Generated ", nrow(task_info), " candidate tasks; ",
    length(feasible_idx), " feasible"
  )

  # ----------------------------------------------------------
  # Optional subsampling to match target distance distribution
  # ----------------------------------------------------------
  selected_idx <- feasible_idx

  if (!is.null(n_tasks)) {
    n_tasks <- min(as.integer(n_tasks), length(feasible_idx))

    if (is.null(target_d)) {
      selected_idx <- sample(feasible_idx, size = n_tasks)
      log_message(
        verbose, 1,
        "Selected ", n_tasks,
        " feasible tasks by simple random sampling"
      )
    } else {
      target_d <- as.numeric(target_d)
      target_d <- target_d[is.finite(target_d) & target_d > 0]

      if (length(target_d) == 0) {
        stop("'target_d' must contain at least one finite positive value.")
      }

      target_draw <- if (length(target_d) >= n_tasks) {
        sample(target_d, size = n_tasks)
      } else {
        sample(target_d, size = n_tasks, replace = TRUE)
      }

      cand_d <- task_info$d_realized[feasible_idx]
      available <- seq_along(feasible_idx)
      chosen_local <- integer(0)

      for (td in target_draw) {
        if (length(available) == 0) break

        j <- available[which.min(abs(cand_d[available] - td))]
        chosen_local <- c(chosen_local, j)
        available <- setdiff(available, j)
      }

      selected_idx <- feasible_idx[chosen_local]

      log_message(
        verbose, 1,
        "Selected ", length(selected_idx),
        " feasible tasks by approximate distance-distribution matching"
      )
    }
  }

  selected_task_info <- task_info[selected_idx, , drop = FALSE]
  selected_task_list <- task_list[selected_idx]
  rownames(selected_task_info) <- NULL

  structure(
    list(
      candidate_task_info = task_info,
      candidate_task_list = task_list,
      task_info = selected_task_info,
      task_list = selected_task_list,
      buffer_radii = buffer_radii,
      constraints = list(
        max_holdout_frac = max_holdout_frac,
        min_train_n = min_train_n,
        max_dist = max_dist
      )
    ),
    class = "twcv_buffered_tasks"
  )
}


#' Compute CV prediction distances
#'
#' Computes nearest-neighbor distances between test points and their respective
#' training sets for each fold.
#'
#' @param sample_dat Data with coordinates.
#' @param folds Fold assignments.
#'
#' @return Numeric vector of distances.
compute_cv_prediction_distances <- function(sample_dat, folds) {
  n <- nrow(sample_dat)
  d <- rep(NA_real_, n)

  check_xy_columns(sample_dat)
  coords <- as.matrix(sample_dat[, c("x", "y")])

  for (f in unique(folds)) {
    test_idx  <- which(folds == f)
    train_idx <- which(folds != f)

    if (length(train_idx) == 0) {
      d[test_idx] <- NA_real_
      next
    }

    dmat <- pairwise_distance_matrix(
      coords1 = coords[test_idx, , drop = FALSE],
      coords2 = coords[train_idx, , drop = FALSE]
    )

    d[test_idx] <- apply(dmat, 1, min)
  }

  d
}


#' Compute cross-validation predictions
#'
#' Fits models on training folds and predicts on held-out data.
#'
#' Model fitting and prediction are supplied explicitly through `fit_fun` and
#' `predict_fun`. This avoids reliance on globally defined adapter functions and
#' allows the same CV engine to be reused across different case studies.
#'
#' @param sample_dat Data frame containing the sampled observations.
#' @param folds Integer vector of fold assignments.
#' @param model Model identifier passed to `fit_fun`.
#' @param response Optional response variable name. If `NULL`, the function tries `z` and then `outcome`.
#' @param fit_fun Model-fitting function. It must accept the training data as its first argument, and must also accept `model`, and `response`.
#' @param predict_fun Prediction function. It must accept a fitted model object and `newdata`.
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to `fit_fun`.
#'
#' @return Numeric vector of cross-validation predictions.
compute_cv_predictions <- function(sample_dat,
                                   folds,
                                   model,
                                   response = NULL,
                                   fit_fun = fit_model,
                                   predict_fun = predict_model,
                                   verbose = 0,
                                   ...) {

  response <- response %||%
    if ("z" %in% names(sample_dat)) "z" else
      if ("outcome" %in% names(sample_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  n <- nrow(sample_dat)
  pred <- rep(NA_real_, n)

  unique_folds <- sort(unique(folds))
  n_folds <- length(unique_folds)

  for (ii in seq_along(unique_folds)) {
    f <- unique_folds[ii]

    if (verbose >= 2) {
      if ((ii %% 25 == 0) || (ii == n_folds)) {
        log_message(verbose, 2, "  CV fold ", ii, "/", n_folds)
      }
    }

    test_idx  <- which(folds == f)
    train_idx <- which(folds != f)

    train_dat <- sample_dat[train_idx, , drop = FALSE]
    test_dat  <- sample_dat[test_idx,  , drop = FALSE]

    fit <- fit_fun(
      train_dat,
      model = model,
      response = response,
      ...
    )
    pred[test_idx] <- predict_fun(fit, test_dat)
  }

  pred
}


#' Compute cross-validation losses
#'
#' Computes prediction errors for cross-validation predictions.
#'
#' Model fitting and prediction are supplied explicitly through `fit_fun` and
#' `predict_fun`, allowing study-specific model adapters to be passed into the
#' shared CV engine.
#'
#' @param sample_dat Data frame with response and an `id` column.
#' @param folds Integer vector of fold assignments.
#' @param model Model identifier passed to `fit_fun`.
#' @param response Optional response variable name. If `NULL`, the function
#'   tries `z` and then `outcome`.
#' @param fit_fun Model-fitting function passed to
#'   [compute_cv_predictions()].
#' @param predict_fun Prediction function passed to
#'   [compute_cv_predictions()].
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to `fit_fun`.
#'
#' @return Data frame with IDs, fold assignments, predictions, and pointwise
#'   error metrics.
compute_cv_losses <- function(sample_dat,
                              folds,
                              model,
                              response = NULL,
                              fit_fun = fit_model,
                              predict_fun = predict_model,
                              verbose = 0,
                              ...) {

  if (is.null(sample_dat$id)) {
    stop("sample_dat must contain an 'id' column.", call. = FALSE)
  }

  response <- response %||%
    if ("z" %in% names(sample_dat)) "z" else
      if ("outcome" %in% names(sample_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  pred <- compute_cv_predictions(
    sample_dat = sample_dat,
    folds = folds,
    model = model,
    response = response,
    fit_fun = fit_fun,
    predict_fun = predict_fun,
    verbose = verbose,
    ...
  )

  pe <- compute_pointwise_errors(
    obs = sample_dat[[response]],
    pred = pred
  )

  data.frame(
    id = sample_dat$id,
    fold = folds,
    obs = pe$obs,
    pred = pe$pred,
    error = pe$error,
    se = pe$se,
    ae = pe$ae
  )
}


#' Compute buffered task losses
#'
#' Evaluates prediction errors for buffered validation tasks.
#'
#' Model fitting and prediction are supplied explicitly through `fit_fun` and
#' `predict_fun`, allowing the shared buffered-task engine to be reused across
#' different studies without redefining global adapter functions.
#'
#' @param sample_dat Data frame containing sampled observations.
#' @param task_obj Buffered task object.
#' @param model Model identifier passed to `fit_fun`.
#' @param response Optional response variable name. If `NULL`, the function tries `z` and then `outcome`.
#' @param fit_fun Model-fitting function. It must accept the training data as its first argument, and must also accept `model`, and `response`.
#' @param predict_fun Prediction function. It must accept a fitted model object and `newdata`.
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to `fit_fun`.
#'
#' @return Data frame of task-level prediction errors.
compute_buffered_task_losses <- function(sample_dat,
                                         task_obj,
                                         model,
                                         response = NULL,
                                         fit_fun = fit_model,
                                         predict_fun = predict_model,
                                         verbose = 0,
                                         ...) {
  check_xy_columns(sample_dat)

  response <- response %||%
    if ("z" %in% names(sample_dat)) "z" else
      if ("outcome" %in% names(sample_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  ti <- task_obj$task_info
  tl <- task_obj$task_list

  if (is.null(ti) || nrow(ti) == 0 || !("feasible" %in% names(ti))) {
    warning("Buffered task object contains no feasibility information.")
    return(data.frame())
  }

  if (!is.logical(ti$feasible)) {
    ti$feasible <- as.logical(ti$feasible)
  }

  keep <- which(!is.na(ti$feasible) & ti$feasible)

  if (length(keep) == 0) {
    warning("No feasible buffered tasks available for loss computation.")
    return(data.frame())
  }

  log_message(verbose, 1, "Computing losses for buffered tasks...")
  log_message(verbose, 2, "  feasible tasks = ", length(keep))

  out_list <- vector("list", length(keep))

  for (jj in seq_along(keep)) {
    j <- keep[jj]
    task <- tl[[j]]

    if (verbose >= 2 && (jj %% 25 == 0 || jj == length(keep))) {
      log_message(verbose, 2, "  task ", jj, "/", length(keep))
    }

    train_dat <- sample_dat[task$train_rows, , drop = FALSE]
    test_dat  <- sample_dat[task$test_row, , drop = FALSE]

    fit <- fit_fun(
      train_dat,
      model = model,
      response = response,
      ...
    )
    pred <- predict_fun(fit, test_dat)

    pe <- compute_pointwise_errors(obs = test_dat[[response]], pred = pred)

    out_list[[jj]] <- data.frame(
      task_id = task$task_id,
      scheme = task$scheme,
      test_id = task$test_id,
      test_row = task$test_row,
      buffer_radius = task$buffer_radius,
      d_realized = task$d_realized,
      n_train = task$n_train,
      n_removed = task$n_removed,
      removed_frac = task$removed_frac,
      obs = pe$obs,
      pred = pe$pred,
      error = pe$error,
      se = pe$se,
      ae = pe$ae
    )
  }

  do.call(rbind, out_list)
}
