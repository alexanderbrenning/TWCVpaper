
#' Add coordinate columns to an sf object
#'
#' Extracts point coordinates from an \code{sf} object and stores them in
#' columns \code{x} and \code{y}.
#'
#' @param x \code{sf} object.
#'
#' @return \code{x} with added \code{x} and \code{y} columns.
add_xy_columns <- function(x) {
  xy <- sf::st_coordinates(x)
  x$x <- xy[, 1]
  x$y <- xy[, 2]
  x
}



#' Restrict virtual-species grid to a polygon
#'
#' Subsets an \code{sf} point grid to locations lying within a polygonal
#' study area.
#'
#' @param wgrid \code{sf} object of candidate sampling or population points.
#' @param spoly Polygonal \code{sf} or \code{sfc} object defining the study area.
#'
#' @return Subset of \code{wgrid} inside \code{spoly}.
restrict_to_polygon <- function(wgrid, spoly) {
  wgrid[spoly, , op = sf::st_within]
}

# ------------------------------------------------------------
# 3. Sampling designs
# ------------------------------------------------------------


#' Sample virtual-species points uniformly at random
#'
#' Draws a simple random sample without replacement from an \code{sf} point set.
#'
#' @param wgrid \code{sf} object of candidate points.
#' @param n Number of points to sample.
#'
#' @return \code{sf} object containing the sampled points.
sample_random_vs <- function(wgrid, n) {
  if (n > nrow(wgrid)) {
    stop("Requested n exceeds number of available grid points.", call. = FALSE)
  }
  idx <- sample.int(nrow(wgrid), size = n, replace = FALSE)
  wgrid[idx, , drop = FALSE]
}


#' Simulate clustered sample locations inside a polygon
#'
#' Simulates clustered sample locations by first drawing parent locations
#' uniformly at random and then drawing offspring within buffers around the
#' parents.
#'
#' @param sarea Polygonal \code{sf}/\code{sfc} object where samples are drawn.
#' @param nsamples Total number of sampled points.
#' @param nparents Number of parent points.
#' @param radius Buffer radius used to generate offspring around parent points.
#'
#' @return \code{sf} object of simulated clustered locations.
#'
#' @note Adapted from Mila et al.'s NNDMpaper repository.
clustered_sample <- function(sarea, nsamples, nparents, radius){

  # Number of offspring per parent
  nchildren <- round((nsamples - nparents)/nparents, 0)

  # Simulate parents
  parents <- sf::st_sf(geometry = sf::st_sample(sarea, nparents, type = "random"))
  res <- parents

  # Simulate offspring
  for(i in 1:nrow(parents)){

    # Generate buffer and cut parts outside of the area of study
    buf <- sf::st_buffer(parents[i,], dist = radius)
    buf <- sf::st_intersection(buf, sarea)

    # Simulate children
    children <- sf::st_sf(geometry = sf::st_sample(buf, nchildren, type = "random"))
    res <- rbind(res, children)
  }

  return(res)
}



#' Sample clustered virtual-species points
#'
#' Generates clustered sample locations in continuous space and assigns them to
#' the nearest distinct points of a candidate \code{sf} grid.
#'
#' @param wgrid \code{sf} object of candidate points.
#' @param spoly Polygonal \code{sf}/\code{sfc} object defining the study area.
#' @param n Number of points to sample.
#' @param n_centers Number of cluster centers.
#' @param cluster_param Cluster radius in the coordinate reference units.
#'
#' @return \code{sf} object containing the sampled points.
sample_clustered_vs <- function(wgrid, spoly, n,
                                n_centers = 10,
                                cluster_param = 80000) {
  # 1) Generate clustered points in continuous space
  pts_cont <- clustered_sample(spoly, nsamples = n, nparents = n_centers, radius = cluster_param)
  # pts_cont <- sf::st_as_sf(geometry = pts_cont)

  # If duplicates occur, resolve greedily
  used <- rep(FALSE, nrow(wgrid))
  idx <- integer(n)

  coords_grid <- sf::st_coordinates(wgrid)
  coords_pts  <- sf::st_coordinates(pts_cont)

  for (i in seq_len(n)) {
    d2 <- (coords_grid[,1] - coords_pts[i,1])^2 +
      (coords_grid[,2] - coords_pts[i,2])^2
    ord <- order(d2)
    j <- ord[which(!used[ord])[1]]
    idx[i] <- j
    used[j] <- TRUE
  }

  wgrid[idx, , drop = FALSE]
}


#' Sample environmentally biased virtual-species points
#'
#' Draws a probability sample from a candidate point set, with inclusion
#' probabilities increasing exponentially along a selected environmental
#' gradient.
#'
#' @param wgrid \code{sf} object of candidate points.
#' @param n Number of points to sample.
#' @param bias_strength Strength of the exponential sampling bias.
#' @param direction Optional predictor variable name defining the bias gradient. If \code{NULL}, one variable is selected at random from a predefined set.
#'
#' @return \code{sf} object containing the sampled points, with an attribute \code{bias_variable} indicating the gradient used.
sample_biased_vs <- function(wgrid, n,
                             bias_strength = 8,
                             direction = NULL) {

  if (is.null(direction))
    direction <- sample(c("bio1", "bio3", "bio4", "bio8", "bio18"), size = 1)
  vals <- as.data.frame(wgrid)[,direction]
  proj01 <- rescale01(rank(vals))

  w <- exp(bias_strength * proj01)
  w <- w / sum(w)

  idx <- sample.int(nrow(wgrid), size = n, prob = w)

  out <- wgrid[idx, ]
  out$bias_variable <- direction
  out
}


#' Sample virtual-species points under a specified design
#'
#' Draws a sample from the virtual-species population using one of the supported
#' sampling designs.
#'
#' @param wgrid \code{sf} object of candidate points.
#' @param spoly Polygonal \code{sf}/\code{sfc} object defining the study area.
#' @param n Number of points to sample.
#' @param design Sampling design. One of \code{"random"}, \code{"clustered"}, or \code{"biased"}.
#' @param ... Additional arguments passed to the design-specific sampling function.
#'
#' @return \code{sf} object of sampled points with a \code{design} column.
sample_virtual_species_points <- function(wgrid,
                                          spoly,
                                          n,
                                          design = c("random", "clustered", "biased"),
                                          ...) {
  design <- match.arg(design)

  wsub <- restrict_to_polygon(wgrid, spoly)

  if (design == "random") {
    samp <- sample_random_vs(wsub, n)
  } else if (design == "clustered") {
    samp <- sample_clustered_vs(wsub, spoly, n = n, ...)
  } else if (design == "biased") {
    samp <- sample_biased_vs(wsub, n, ...)
  }

  samp$design <- design
  samp
}



#' Build a virtual-species population object
#'
#' Prepares an \code{sf} point population for virtual-species experiments by
#' checking required variables, optionally removing incomplete cases, and adding
#' coordinates and identifiers.
#'
#' @param wgrid \code{sf} object containing response and predictor variables.
#' @param response Name of the response variable.
#' @param predictors Character vector of predictor variable names.
#' @param drop_na Logical; remove observations with missing response or predictor values.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{population}{Prepared \code{sf} population object}
#'     \item{response}{Response variable name}
#'     \item{predictors}{Predictor names}
#'     \item{formula}{Model formula}
#'   }
#' @export
build_virtual_species_population <- function(wgrid,
                                             response = "outcome",
                                             predictors = setdiff(paste0("bio", 1:19), "bio7"),
                                             drop_na = TRUE) {
  stopifnot(inherits(wgrid, "sf"))

  req <- c(response, predictors)
  dat <- wgrid

  miss <- setdiff(req, names(dat))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "), call. = FALSE)
  }

  if (drop_na) {
    dat <- dat |>
      dplyr::filter(dplyr::if_all(dplyr::all_of(req), ~ !is.na(.x)))
  }

  dat <- add_xy_columns(dat)

  if (!("id" %in% names(dat))) {
    dat$id <- seq_len(nrow(dat))
  }

  list(
    population = dat,
    response = response,
    predictors = predictors,
    formula = stats::as.formula(
      paste(response, "~", paste(predictors, collapse = " + "))
    )
  )
}


#' Extract a compact analysis summary
#'
#' Reduces a full virtual-species analysis result to a compact representation
#' containing estimator summaries, task-level losses and descriptors, selected
#' weight diagnostics, and deployment results. Fitted models, full predictions,
#' and the unused buffered candidate pool are not retained.
#'
#' @param res Result object returned by \code{\link{analyze_vs}}.
#'
#' @return Compact list representation of the analysis result.
#' @export
extract_analysis_summary <- function(res) {
  keep_weight_fields <- c(
    "converged", "iterations", "shrink_lambda",
    "balancing_vars", "weights", "weights_raw"
  )

  copy_cv_block <- function(x) {
    if (is.null(x)) return(NULL)

    unit_id <- NULL
    if (!is.null(x$losses)) {
      if ("id" %in% names(x$losses)) {
        unit_id <- x$losses$id
      } else if ("test_id" %in% names(x$losses)) {
        unit_id <- x$losses$test_id
      }
    }

    stopifnot(is.null(x$weights) || !is.null(names(x$weights)))
    weights_out <- stats::setNames(
      lapply(x$weights, function(w) {
        if (is.null(w)) return(NULL)

        out <- w[intersect(keep_weight_fields, names(w))]
        out$unit_id <- unit_id
        out
      }),
      names(x$weights)
    )

    list(
      estimators = x$estimators,
      twcv_specs = x$twcv_specs %||% NULL,
      weights = weights_out,
      # Keep the original row order: the stored weights index these rows.
      losses = x$losses,
      folds = x$folds,
      # Only selected tasks and constraints are needed for the audit.
      task_object = if (!is.null(x$task_object)) {
        x$task_object[c("task_info", "constraints")]
      } else {
        NULL
      }
    )
  }

  out <- list(
    meta = res$meta,
    tasks = res$tasks[c("sample_tasks", "grid_tasks")],
    deployment = res$deployment[c("performance", "model_based", "deployment_risk")]
  )

  if (!is.null(res$loocv)) {
    out$loocv <- list(
      estimators = res$loocv$estimators,
      losses = res$loocv$losses,
      folds = res$loocv$losses$fold
    )
  }

  out$cv_random <- copy_cv_block(res$cv_random)
  out$cv_spatial <- copy_cv_block(res$cv_spatial)
  out$cv_knndm_geo <- copy_cv_block(res$cv_knndm_geo)
  out$cv_knndm_feature <- copy_cv_block(res$cv_knndm_feature)

  if (!is.null(res$buffered_loo)) {
    out$buffered_loo <- copy_cv_block(res$buffered_loo)
  }

  if (!is.null(res$distance_discrepancy_table)) {
    out$distance_discrepancy_table <- res$distance_discrepancy_table
  }

  out
}



#' Run one virtual-species iteration
#'
#' Generates one virtual-species dataset per sampling design, evaluates the
#' requested models using deployment-oriented validation, and optionally merges
#' newly computed components into an existing saved iteration object.
#'
#' @param iter_id Iteration identifier.
#' @param wgrid \code{sf} object containing the target population.
#' @param spoly Polygon object delimiting the sampling domain.
#' @param n Number of sampled locations per design.
#' @param designs Character vector of sampling designs.
#' @param models Character vector of model identifiers.
#' @param response Response-variable name.
#' @param predictors Character vector of predictor-variable names.
#' @param twcv_specs Optional TWCV specification list.
#' @param run_deployment,run_loocv,run_random_cv,run_spatial_cv,run_buffered_loo,run_knndm_geo,run_knndm_feature Logical flags controlling which validation components are computed.
#' @param cv_k Number of folds for k-fold CV.
#' @param knndm_k Number of folds for kNNDM.
#' @param random_cv_seed,spatial_cv_seed,knndm_seed Optional random seeds.
#' @param n_buffered_tasks Number of buffered tasks.
#' @param max_holdout_frac Maximum fraction removed in buffered tasks.
#' @param verbose Verbosity level.
#' @param save_full Logical; if \code{TRUE}, save the full analysis object, otherwise save a compact summary.
#' @param existing_iteration Optional previously saved iteration object.
#' @param ... Additional arguments passed to \code{\link{analyze_vs}}.
#'
#' @return List containing iteration settings and model-specific results.
#' @export
run_virtual_species_iteration <- function(iter_id,
                                          wgrid,
                                          spoly,
                                          n = 100,
                                          designs = c("random", "clustered", "biased"),
                                          models = c("rf", "lm"),
                                          response = "outcome",
                                          predictors = setdiff(paste0("bio", 1:19), "bio7"),
                                          twcv_specs = NULL,
                                          run_deployment = TRUE,
                                          run_loocv = TRUE,
                                          run_random_cv = TRUE,
                                          run_spatial_cv = TRUE,
                                          run_buffered_loo = TRUE,
                                          run_knndm_geo = FALSE,
                                          run_knndm_feature = FALSE,
                                          cv_k = 10,
                                          knndm_k = 10,
                                          random_cv_seed = NULL,
                                          spatial_cv_seed = NULL,
                                          knndm_seed = NULL,
                                          n_buffered_tasks = 1000,
                                          max_holdout_frac = 0.1,
                                          verbose = 0,
                                          save_full = FALSE,
                                          existing_iteration = NULL,
                                          ...) {

  if (is.null(twcv_specs)) {
    twcv_specs <- make_twcv_specs(
      predictor_vars = predictors,
      include_distance = TRUE,
      balance_by = 0.2,
      shrink_lambda = 0.2,
      name = "twcv_extended"
    )
  }

  # A fresh population and sample are generated below. Partial updates of an
  # existing iteration would combine distinct realizations. Require a complete
  # fresh iteration instead, or skip a completed saved iteration in the driver.
  if (!is.null(existing_iteration)) {
    stop("Cannot safely update a saved virtual-species iteration: the original sampling realization is not restored. Use a fresh results directory or overwrite the entire iteration.", call. = FALSE)
  }

  sim_iter <- make_virtual_species_simulation_iteration(
    wgrid = wgrid,
    spoly = spoly,
    n = n,
    designs = designs,
    response = response,
    predictors = predictors
  )

  out <- if (is.null(existing_iteration)) {
    list(
      iter_id = iter_id,
      settings = list(
        n = n,
        designs = designs,
        models = models,
        response = response,
        predictors = predictors,
        run_knndm_geo = run_knndm_geo,
        run_knndm_feature = run_knndm_feature,
        cv_k = cv_k,
        knndm_k = knndm_k
      ),
      results = list()
    )
  } else {
    existing_iteration
  }

  if (is.null(out$results)) out$results <- list()
  if (!save_full) {
    out$diagnostics <- list(grid_tasks_by_design = list())
  }

  for (d in designs) {
    if (is.null(out$results[[d]])) out$results[[d]] <- list()

    for (m in models) {
      if (verbose >= 1) {
        message(sprintf("Iteration %s | design=%s | model=%s", iter_id, d, m))
      }

      existing_res <- out$results[[d]][[m]] %||% list()

      # determine which blocks are actually missing in the SAVED COMPACT OBJECT
      need_deployment    <- run_deployment    && (is.null(existing_res$deployment))
      need_loocv         <- run_loocv         && (is.null(existing_res$loocv))
      need_random        <- run_random_cv     && (is.null(existing_res$cv_random))
      need_spatial       <- run_spatial_cv    && (is.null(existing_res$cv_spatial))
      need_buffered      <- run_buffered_loo  && (is.null(existing_res$buffered_loo) ||
                                                    is.null(existing_res$buffered_loo$estimators))
      need_knndm_geo     <- run_knndm_geo     && (is.null(existing_res$cv_knndm_geo))
      need_knndm_feature <- run_knndm_feature && (is.null(existing_res$cv_knndm_feature))

      if (!(need_deployment || need_loocv || need_random || need_spatial ||
            need_buffered || need_knndm_geo || need_knndm_feature)) {
        next
      }

      # run a fresh analysis ONLY for missing components
      res_full <- analyze_vs(
        sim_obj = sim_iter[[d]],
        model = m,
        run_deployment = need_deployment,
        run_loocv = need_loocv,
        run_random_cv = need_random,
        run_spatial_cv = need_spatial,
        run_buffered_loo = need_buffered,
        run_knndm_geo = need_knndm_geo,
        run_knndm_feature = need_knndm_feature,
        cv_k = cv_k,
        knndm_k = knndm_k,
        random_cv_seed = random_cv_seed,
        spatial_cv_seed = spatial_cv_seed,
        knndm_seed = knndm_seed,
        env_vars = predictors,
        predictor_vars = predictors,
        twcv_specs = twcv_specs,
        n_buffered_tasks = n_buffered_tasks,
        max_holdout_frac = max_holdout_frac,
        verbose = verbose,
        ...
      )

      res_new <- if (save_full) res_full else extract_analysis_summary(res_full)

      # The deployment grid is identical for all prediction models fitted to
      # the same sample. Save it once per design, retaining the exact values
      # and row order (no rounding or subsampling). Target-derived bin
      # boundaries can be reconstructed from this grid and the saved specs.
      if (!save_full) {
        grid_tasks <- res_new$tasks$grid_tasks
        if (is.null(grid_tasks)) {
          stop("Missing deployment task descriptors in virtual-species result.", call. = FALSE)
        }
        previous_grid <- out$diagnostics$grid_tasks_by_design[[d]]
        if (!is.null(previous_grid) && !identical(previous_grid, grid_tasks)) {
          stop("Deployment descriptors differ between models of design ", d,
               "; refusing to merge inconsistent results.", call. = FALSE)
        }
        out$diagnostics$grid_tasks_by_design[[d]] <- grid_tasks
        res_new$tasks$grid_tasks <- NULL
      }

      # merge only non-null new components into existing compact object
      existing_res$meta <- res_new$meta %||% existing_res$meta
      for (nm in c("tasks", "deployment", "loocv", "cv_random", "cv_spatial",
                   "buffered_loo", "cv_knndm_geo", "cv_knndm_feature",
                   "distance_discrepancy_table")) {
        if (!is.null(res_new[[nm]])) {
          existing_res[[nm]] <- res_new[[nm]]
        }
      }

      out$results[[d]][[m]] <- existing_res
    }
  }

  if (!save_full) {
    out$diagnostics$format_version <- 2L
  }
  out
}


#' Run multiple virtual-species iterations
#'
#' Executes a batch of virtual-species iterations, optionally updating existing
#' result files and saving each iteration to disk.
#'
#' @param n_iter Number of iterations to run.
#' @param wgrid \code{sf} object containing the target population.
#' @param spoly Polygon object delimiting the sampling domain.
#' @param out_dir Output directory.
#' @param file_prefix Filename prefix.
#' @param overwrite Logical; overwrite existing files.
#' @param save_full Logical; save full analysis objects instead of compact summaries.
#' @param update_existing Logical; update existing files if present.
#' @param random_order Logical; randomize iteration order.
#' @param seed Optional seed used when randomizing iteration order.
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to \code{\link{run_virtual_species_iteration}}.
#'
#' @return Invisibly returns the expected output file paths.
#' @export
run_virtual_species_simulations <- function(n_iter,
                                            wgrid,
                                            spoly,
                                            out_dir = "results",
                                            file_prefix = "vsim",
                                            overwrite = FALSE,
                                            save_full = FALSE,
                                            update_existing = TRUE,
                                            random_order = TRUE,
                                            seed = NULL,
                                            verbose = 1,
                                            ...) {

  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  all_ids <- seq_len(n_iter)
  saved_files <- file.path(out_dir, sprintf("%s_iter_%04d.rds", file_prefix, all_ids))

  run_ids <- all_ids
  if (random_order) {
    if (!is.null(seed)) set.seed(seed)
    run_ids <- sample(run_ids)
  }

  for (i in run_ids) {
    file_i <- file.path(out_dir, sprintf("%s_iter_%04d.rds", file_prefix, i))

    existing_obj <- NULL
    if (file.exists(file_i) && !overwrite) {
      if (!update_existing) {
        if (verbose >= 1) {
          message(sprintf("Skipping existing file: %s", basename(file_i)))
        }
        next
      }

      if (verbose >= 1) {
        message(sprintf("Updating existing file: %s", basename(file_i)))
      }
      existing_obj <- readRDS(file_i)
    }

    res_i <- run_virtual_species_iteration(
      iter_id = i,
      wgrid = wgrid,
      spoly = spoly,
      save_full = save_full,
      existing_iteration = existing_obj,
      verbose = max(0, verbose - 1),
      ...
    )

    # Write to a temporary file in the same directory before publishing the
    # result. An interrupted write should not appear to be a completed run.
    tmp_i <- tempfile(pattern = paste0(basename(file_i), "."), tmpdir = out_dir)
    tryCatch({
      saveRDS(res_i, tmp_i)
      # The study driver uses overwrite = FALSE. On platforms that cannot
      # replace an existing file by rename, explicit overwrite may fail safely.
      if (!file.rename(tmp_i, file_i)) {
        stop("Could not finalize result file: ", file_i, call. = FALSE)
      }
    }, finally = {
      if (file.exists(tmp_i)) unlink(tmp_i)
    })

    if (verbose >= 1) {
      message(sprintf("Saved iteration %d to %s", i, file_i))
    }
  }

  invisible(saved_files)
}



#' Collect saved virtual-species results
#'
#' Reads all matching result files from a directory.
#'
#' @param out_dir Directory containing result files.
#' @param pattern Filename pattern used to identify result files.
#'
#' @return List of loaded result objects.
#' @export
collect_virtual_species_results <- function(out_dir = "results",
                                            pattern = "\\.rds$") {
  files <- list.files(out_dir, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) {
    stop("No result files found.", call. = FALSE)
  }
  lapply(files, readRDS)
}



#' Flatten virtual-species results to a tabular summary
#'
#' Converts a list of saved virtual-species iteration results into a long-format
#' data frame of deployment truth and estimator-based performance estimates.
#'
#' @param res_list List of result objects as returned by \code{\link{collect_virtual_species_results}}.
#'
#' @return Data frame in long format.
#' @export
flatten_virtual_species_results <- function(res_list) {
  rows <- list()
  kk <- 0L

  for (obj in res_list) {
    iter_id <- obj$iter_id

    for (design in names(obj$results)) {
      for (model in names(obj$results[[design]])) {
        rr <- obj$results[[design]][[model]]

        dep_mse <- rr$deployment$deployment_risk
        dep_rmse <- sqrt(dep_mse)

        for (scheme in c("loocv", "cv_random", "cv_spatial")) {
          if (is.null(rr[[scheme]])) next
          ests <- rr[[scheme]]$estimators

          for (est_name in names(ests)) {
            kk <- kk + 1L
            rows[[kk]] <- data.frame(
              iter_id = iter_id,
              design = design,
              model = model,
              scheme = scheme,
              estimator = est_name,
              deployment_mse = dep_mse,
              deployment_rmse = dep_rmse,
              estimate_mse = unname(ests[[est_name]]["mse"]),
              estimate_rmse = sqrt(unname(ests[[est_name]]["mse"]))
            )
          }
        }

        if (!is.null(rr$buffered_loo) && !is.null(rr$buffered_loo$estimators)) {
          ests <- rr$buffered_loo$estimators
          for (est_name in names(ests)) {
            kk <- kk + 1L
            rows[[kk]] <- data.frame(
              iter_id = iter_id,
              design = design,
              model = model,
              scheme = "buffered_loo",
              estimator = est_name,
              deployment_mse = dep_mse,
              deployment_rmse = dep_rmse,
              estimate_mse = unname(ests[[est_name]]["mse"]),
              estimate_rmse = sqrt(unname(ests[[est_name]]["mse"]))
            )
          }
        }
      }
    }
  }

  do.call(rbind, rows)
}


# ------------------------------------------------
# Model layer
# ------------------------------------------------


#' Drop geometry if input is an \code{sf} object
#'
#' Returns \code{sf::st_drop_geometry(x)} for \code{sf} objects and otherwise
#' returns the input unchanged.
#'
#' @param x Object to be converted.
#'
#' @return Plain data frame or unchanged input.
#' @export
drop_geom_if_sf <- function(x) {
  if (inherits(x, "sf")) sf::st_drop_geometry(x) else x
}


#' Fit a random-forest model for virtual-species data
#'
#' Fits a random-forest model using \pkg{ranger} and stores metadata required
#' for prediction and deployment-risk evaluation.
#'
#' @param train_data Training data as \code{sf} object or \code{data.frame}.
#' @param formula Model formula.
#' @param num_threads Number of threads for \pkg{ranger}.
#' @param ntree Number of trees.
#' @param ... Additional arguments passed to \code{ranger::ranger()}.
#'
#' @return List representing the fitted model.
#' @export
fit_rf_vs <- function(train_data,
                      formula,
                      num_threads = 1,
                      ntree = 500,
                      ...) {
  dat <- drop_geom_if_sf(train_data)

  fit <- ranger::ranger(
    formula = formula,
    data = dat,
    num.threads = num_threads,
    num.trees = ntree,
    ...
  )

  list(
    type = "rf",
    fit = fit,
    predictors = all.vars(formula)[-1],
    response = all.vars(formula)[1],
    oob_mse = fit$prediction.error
  )
}


#' Predict from a virtual-species random-forest model
#'
#' Generates predictions and an approximate prediction-variance vector using
#' the stored out-of-bag MSE.
#'
#' @param fit_obj Fitted model object returned by \code{\link{fit_rf_vs}}.
#' @param new_data New data as \code{sf} object or \code{data.frame}.
#' @param return_type Either \code{"pred"} or \code{"full"}.
#'
#' @return Either a numeric vector of predictions or a list containing predictions and prediction variances.
#' @export
predict_rf_vs <- function(fit_obj,
                          new_data,
                          return_type = c("pred", "full")) {
  return_type <- match.arg(return_type)

  dat <- drop_geom_if_sf(new_data)

  pred <- stats::predict(
    fit_obj$fit,
    data = dat
  )$predictions

  pred <- as.numeric(pred)

  pred_var <- if (!is.null(fit_obj$oob_mse)) {
    rep(fit_obj$oob_mse, length(pred))
  } else {
    rep(NA_real_, length(pred))
  }

  pred_var[!is.finite(pred_var)] <- NA_real_
  pred_var <- pmax(pred_var, 0, na.rm = FALSE)

  out <- list(
    pred = pred,
    pred_var = pred_var
  )

  if (return_type == "pred") out$pred else out
}




#' Fit a linear model for virtual-species data
#'
#' Fits a linear model and applies stepwise BIC-based variable selection.
#' Optional clamping behavior is stored in the fitted object and used during
#' prediction.
#'
#' @param train_data Training data as \code{sf} object or \code{data.frame}.
#' @param formula Model formula.
#' @param direction Direction for stepwise model selection.
#' @param trace Trace level for \code{stats::step()}.
#' @param clamp Logical; whether predictions should be clamped to the interval
#'   \eqn{[0, 1]}.
#' @param ... Additional arguments passed to \code{stats::lm()}.
#'
#' @return List representing the fitted model.
#' @export
fit_lm_vs <- function(train_data,
                      formula,
                      direction = "both",
                      trace = 0,
                      clamp = FALSE,
                      ...) {
  dat <- drop_geom_if_sf(train_data)

  formula <- stats::as.formula(formula)
  environment(formula) <- environment()

  fit_full <- stats::lm(
    formula = formula,
    data = dat,
    ...
  )

  fit_sel <- stats::step(
    object = fit_full,
    direction = direction,
    k = log(nrow(dat)),
    trace = trace
  )

  list(
    type = "lm",
    fit = fit_sel,
    predictors = attr(stats::terms(fit_sel), "term.labels"),
    response = as.character(stats::formula(fit_sel))[2],
    sigma2 = summary(fit_sel)$sigma^2,
    clamp = clamp,
    selection = list(
      method = "BIC_step",
      full_formula = formula,
      selected_formula = stats::formula(fit_sel)
    )
  )
}



#' Predict from a virtual-species linear model
#'
#' Generates predictions and predictive variances from a fitted linear model.
#' If clamping was enabled at fit time, predictions are constrained to
#' \eqn{[0, 1]}.
#'
#' @param fit_obj Fitted model object returned by \code{\link{fit_lm_vs}}.
#' @param new_data New data as \code{sf} object or \code{data.frame}.
#' @param return_type Either \code{"pred"} or \code{"full"}.
#'
#' @return Either a numeric vector of predictions or a list containing predictions and prediction variances.
#' @export
predict_lm_vs <- function(fit_obj,
                          new_data,
                          return_type = c("pred", "full")) {
  return_type <- match.arg(return_type)

  fit <- fit_obj$fit
  dat <- drop_geom_if_sf(new_data)

  pr <- stats::predict(
    fit,
    newdata = dat,
    se.fit = TRUE
  )

  pred <- as.numeric(pr$fit)
  if (isTRUE(fit_obj$clamp)) {
    pred <- pmax(0, pmin(1, pred))
  }

  pred_var <- as.numeric(pr$se.fit)^2 + fit_obj$sigma2
  pred_var[!is.finite(pred_var)] <- NA_real_
  pred_var <- pmax(pred_var, 0, na.rm = FALSE)

  out <- list(
    pred = pred,
    pred_var = pred_var
  )

  if (return_type == "pred") out$pred else out
}



#' Extract balancing variables from a fitted model
#'
#' Returns predictor names stored in a fitted model object, with an optional
#' fallback if they are unavailable.
#'
#' @param fit_obj Fitted model object.
#' @param fallback Optional fallback value.
#'
#' @return Character vector of predictor names or \code{fallback}.
#' @export
extract_model_raking_vars <- function(fit_obj,
                                      fallback = NULL) {
  if (!is.null(fit_obj$predictors) && length(fit_obj$predictors) > 0) {
    return(fit_obj$predictors)
  }
  fallback
}


vs_model_registry <- list(
  rf = list(
    fit = fit_rf_vs,
    predict = predict_rf_vs,
    fit_args = list(
      ntree = 500,
      num_threads = 1
    )
  ),
  lm = list(
    fit = fit_lm_vs,
    predict = predict_lm_vs,
    fit_args = list(
      clamp = TRUE
    )
  )
)



# ------------------------------------------------
# Analysis layer
# ------------------------------------------------


#' Build a virtual-species case object
#'
#' Converts a virtual-species sample object into a case object containing both
#' \code{sf} and plain-data-frame representations of sample and population data.
#'
#' @param sample_obj Object returned by \code{\link{make_virtual_species_sample}}.
#'
#' @return Case object used by population-truth utilities.
make_virtual_species_case <- function(sample_obj) {
  s <- sample_obj$sample_data
  pop <- sample_obj$population_data

  list(
    sample_data = s,
    population_data = pop,
    sample_df = sf::st_drop_geometry(s),
    population_df = sf::st_drop_geometry(pop),
    response = sample_obj$response,
    predictors = sample_obj$predictors,
    formula = sample_obj$formula,
    sample_design = sample_obj$sample_design,
    n_sample_requested = sample_obj$n_sample_requested,
    n_sample_realized = sample_obj$n_sample_realized
  )
}



#' Build virtual-species cases for several sampling designs
#'
#' Generates a population object and draws one sample for each requested
#' sampling design, returning case objects suitable for truth-based evaluation.
#'
#' @param wgrid \code{sf} population grid.
#' @param spoly Polygonal study area.
#' @param n Number of sampled points per design.
#' @param designs Character vector of sampling designs.
#' @param predictors Predictor variable names.
#' @param response Response variable name.
#' @param biased_args Additional arguments for biased sampling.
#'
#' @return Named list of virtual-species case objects.
make_virtual_species_iteration <- function(wgrid,
                                           spoly,
                                           n = 100,
                                           designs = c("random", "clustered", "biased"),
                                           predictors = setdiff(paste0("bio", 1:19), "bio7"),
                                           response = "outcome",
                                           biased_args = list(
                                             bias_strength = 4
                                           )) {
  pop_obj <- build_virtual_species_population(
    wgrid = wgrid,
    response = response,
    predictors = predictors
  )

  out <- vector("list", length(designs))
  names(out) <- designs

  for (d in designs) {
    extra_args <- if (d == "biased") biased_args else list()

    sample_obj <- do.call(
      make_virtual_species_sample,
      c(
        list(
          population_obj = pop_obj,
          spoly = spoly,
          n = n,
          design = d
        ),
        extra_args
      )
    )

    out[[d]] <- make_virtual_species_case(sample_obj)
  }

  out
}


#' Create a virtual-species sample object
#'
#' Draws a sample from a prepared virtual-species population and returns a
#' compact object containing sampled data, population data, and metadata.
#'
#' @param population_obj Population object returned by \code{\link{build_virtual_species_population}}.
#' @param spoly Polygonal \code{sf}/\code{sfc} object defining the study area.
#' @param n Number of points to sample.
#' @param design Sampling design.
#' @param ... Additional arguments passed to the sampling-design function.
#'
#' @return A list containing sample data, population data, model formula, and design metadata.
make_virtual_species_sample <- function(population_obj,
                                        spoly,
                                        n = 100,
                                        design = c("random", "clustered", "biased"),
                                        ...) {
  design <- match.arg(design)

  samp <- sample_virtual_species_points(
    wgrid = population_obj$population,
    spoly = spoly,
    n = n,
    design = design,
    ...
  )

  samp <- add_xy_columns(samp)

  list(
    sample_data = samp,
    population_data = population_obj$population,
    response = population_obj$response,
    predictors = population_obj$predictors,
    formula = population_obj$formula,
    sample_design = design,
    n_sample_requested = n,
    n_sample_realized = nrow(samp)
  )
}


# -----------------------------------------------
# Truth/evaluation
# -----------------------------------------------


#' Compute population-level truth for a virtual-species case
#'
#' Fits a specified model on the sampled data and evaluates it against the full
#' target population.
#'
#' @param case_obj Virtual-species case object.
#' @param model_key Model identifier.
#' @param registry Model registry.
#' @param metric Performance metric to summarize.
#'
#' @return List containing fitted model, predictions, and population-level truth metric.
#' @export
compute_population_truth <- function(case_obj,
                                     model_key = c("rf", "lm"),
                                     registry = vs_model_registry,
                                     metric = c("rmse", "mae")) {
  model_key <- match.arg(model_key)
  metric <- match.arg(metric)

  model_spec <- registry[[model_key]]

  fit_call <- c(
    list(
      train_data = case_obj$sample_data,
      formula = case_obj$formula
    ),
    model_spec$fit_args
  )
  model <- do.call(model_spec$fit, fit_call)

  y_true <- case_obj$population_df[[case_obj$response]]
  y_pred <- model_spec$predict(
    model,
    case_obj$population_data,
    return_type = "pred"
  )

  err <- y_pred - y_true

  value <- switch(
    metric,
    rmse = sqrt(mean(err^2)),
    mae  = mean(abs(err))
  )

  list(
    model = model,
    y_true = y_true,
    y_pred = y_pred,
    metric = metric,
    truth = value
  )
}


#' Create quintile factor levels
#'
#' Converts a numeric vector into ordered quintile categories.
#'
#' @param x Numeric vector.
#' @param prefix Prefix used for factor-level labels.
#'
#' @return Ordered factor.
#' @export
make_quintile_factor <- function(x, prefix) {
  qs <- stats::quantile(x, probs = seq(0, 1, by = 0.2), na.rm = TRUE, type = 7)
  qs <- unique(qs)

  if (length(qs) < 2) {
    return(factor(rep(paste0(prefix, "_Q1"), length(x))))
  }

  out <- cut(x, breaks = qs, include.lowest = TRUE, ordered_result = TRUE)
  levels(out) <- paste0(prefix, "_Q", seq_along(levels(out)))
  out
}


#' Add quintile-based TWCV descriptors
#'
#' Adds quintile-factor descriptors for selected variables.
#'
#' @param df Data frame.
#' @param vars Character vector of variable names.
#'
#' @return Modified data frame.
#' @export
add_twcv_quintile_descriptors <- function(df,
                                          vars = c("x", "y", "outcome")) {
  for (v in vars) {
    df[[paste0(v, "_q")]] <- make_quintile_factor(df[[v]], prefix = v)
  }
  df
}


#' Prepare a virtual-species case for TWCV truth evaluation
#'
#' Adds quintile-based descriptors to sampled and population data and refreshes
#' the corresponding plain-data-frame representations.
#'
#' @param case_obj Virtual-species case object.
#' @param descriptor_vars Variables to be transformed into quintile descriptors.
#'
#' @return Modified case object.
#' @export
prepare_case_for_twcv <- function(case_obj,
                                  descriptor_vars = c("x", "y", "outcome")) {
  case_obj$sample_data <- add_twcv_quintile_descriptors(case_obj$sample_data, descriptor_vars)
  case_obj$population_data <- add_twcv_quintile_descriptors(case_obj$population_data, descriptor_vars)

  case_obj$sample_df <- sf::st_drop_geometry(case_obj$sample_data)
  case_obj$population_df <- sf::st_drop_geometry(case_obj$population_data)

  case_obj
}


#' Run repeated population-truth evaluations for virtual-species cases
#'
#' Generates repeated sampled cases across sampling designs and computes
#' population-level truth for each requested model.
#'
#' @param wgrid \code{sf} object containing the target population.
#' @param spoly Polygon object delimiting the sampling domain.
#' @param n_reps Number of repetitions.
#' @param n_sample Number of sampled locations per repetition.
#' @param designs Character vector of sampling designs.
#' @param models Character vector of model identifiers.
#'
#' @return List of repeated truth-evaluation results.
#' @export
run_virtual_species_truths <- function(wgrid,
                                       spoly,
                                       n_reps = 100,
                                       n_sample = 100,
                                       designs = c("random", "clustered", "biased"),
                                       models = c("rf", "lm")) {
  out <- vector("list", n_reps)

  for (i in seq_len(n_reps)) {
    iter_i <- make_virtual_species_iteration(
      wgrid = wgrid,
      spoly = spoly,
      n = n_sample,
      designs = designs
    )

    res_i <- list()

    for (d in designs) {
      case_obj <- prepare_case_for_twcv(iter_i[[d]])

      res_i[[d]] <- lapply(models, function(m) {
        compute_population_truth(case_obj, model_key = m)
      })
      names(res_i[[d]]) <- models
    }

    out[[i]] <- res_i
  }

  out
}



#' Build a simulation-style virtual-species object
#'
#' Converts sampled and population \code{sf} objects into a \code{sim_obj}-like
#' structure compatible with the deployment-oriented validation workflow.
#'
#' @param sample_sf Sampled \code{sf} points.
#' @param grid_sf Population or deployment \code{sf} points.
#' @param sample_design Sampling design label.
#' @param response Response variable name.
#' @param predictors Predictor variable names.
#'
#' @return List with elements \code{data} and \code{meta}.
make_vs_sim_obj <- function(sample_sf,
                            grid_sf,
                            sample_design,
                            response = "outcome",
                            predictors = setdiff(paste0("bio", 1:19), "bio7")) {
  stopifnot(inherits(sample_sf, "sf"), inherits(grid_sf, "sf"))

  sample_sf <- add_xy_columns(sample_sf)
  grid_sf <- add_xy_columns(grid_sf)

  sample_df <- sf::st_drop_geometry(sample_sf)
  grid_df   <- sf::st_drop_geometry(grid_sf)

  if (!("id" %in% names(grid_df))) {
    grid_df$id <- seq_len(nrow(grid_df))
  }
  if (!("id" %in% names(sample_df))) {
    sample_df$id <- seq_len(nrow(sample_df))
  }

  list(
    data = list(
      sample = sample_df,
      grid   = grid_df
    ),
    meta = list(
      domain = "virtual_species",
      sample_design = sample_design,
      response = response,
      predictors = predictors,
      formula = stats::as.formula(
        paste(response, "~", paste(predictors, collapse = " + "))
      ),
      n_sample = nrow(sample_df)
    )
  )
}



#' Build simulation-style virtual-species cases for several sampling designs
#'
#' Generates one simulation-style object per sampling design for use with
#' deployment-oriented validation functions.
#'
#' @param wgrid \code{sf} population grid.
#' @param spoly Polygonal study area.
#' @param n Number of sampled points per design.
#' @param designs Character vector of sampling designs.
#' @param response Response variable name.
#' @param predictors Predictor variable names.
#' @param biased_args Additional arguments for biased sampling.
#'
#' @return Named list of virtual-species simulation objects.
#' @export
make_virtual_species_simulation_iteration <- function(wgrid,
                                                      spoly,
                                                      n = 100,
                                                      designs = c("random", "clustered", "biased"),
                                                      response = "outcome",
                                                      predictors = setdiff(paste0("bio", 1:19), "bio7"),
                                                      biased_args = list(
                                                        bias_strength = 4
                                                      )) {
  pop_obj <- build_virtual_species_population(
    wgrid = wgrid,
    response = response,
    predictors = predictors
  )

  out <- vector("list", length(designs))
  names(out) <- designs

  for (d in designs) {
    extra_args <- if (d == "biased") biased_args else list()

    sample_obj <- do.call(
      make_virtual_species_sample,
      c(
        list(
          population_obj = pop_obj,
          spoly = spoly,
          n = n,
          design = d
        ),
        extra_args
      )
    )

    out[[d]] <- make_vs_sim_obj(
      sample_sf = sample_obj$sample_data,
      grid_sf = sample_obj$population_data,
      sample_design = d,
      response = response,
      predictors = predictors
    )
  }

  out
}



#' Construct a virtual-species model formula
#'
#' Convenience helper for creating a response-predictor formula.
#'
#' @param response Response-variable name.
#' @param predictors Character vector of predictor-variable names.
#'
#' @return A formula object.
#' @export
make_vs_formula <- function(response = "outcome",
                            predictors = setdiff(paste0("bio", 1:19), "bio7")) {
  stats::as.formula(paste(response, "~", paste(predictors, collapse = " + ")))
}



#' Extract TWCV convergence diagnostics from virtual-species results
#'
#' Collects convergence diagnostics for the \code{twcv_extended} estimator
#' across iterations, designs, models, and validation schemes.
#'
#' @param res_list List of result objects.
#'
#' @return Data frame of convergence diagnostics.
#' @export
extract_twcv_convergence <- function(res_list) {
  rows <- list()
  kk <- 0L

  for (obj in res_list) {
    iter_id <- obj$iter_id

    for (design in names(obj$results)) {
      for (model in names(obj$results[[design]])) {
        rr <- obj$results[[design]][[model]]

        for (scheme in c("cv_random", "cv_spatial", "buffered_loo")) {
          if (is.null(rr[[scheme]]) || is.null(rr[[scheme]]$weights)) next
          if (!("twcv_extended" %in% names(rr[[scheme]]$weights))) next

          tw <- rr[[scheme]]$weights[["twcv_extended"]]
          if (is.null(tw)) next

          kk <- kk + 1L
          rows[[kk]] <- data.frame(
            iter_id = iter_id,
            design = design,
            model = model,
            scheme = scheme,
            converged = if (!is.null(tw$converged)) tw$converged else NA,
            iterations = if (!is.null(tw$iterations)) tw$iterations else NA,
            shrink_lambda = if (!is.null(tw$shrink_lambda)) tw$shrink_lambda else NA
          )
        }
      }
    }
  }

  do.call(rbind, rows)
}


#' Fit a virtual-species model
#'
#' Dispatches to one of the registered virtual-species model fitters.
#'
#' @param train_dat Training data, as sf object or data.frame.
#' @param model Model identifier (`"rf"` or `"lm"`).
#' @param response Response variable name. Ignored if `formula` is supplied.
#' @param predictors Predictor-variable names used to construct a formula when `formula` is not supplied.
#' @param formula Optional model formula.
#' @param registry Model registry.
#' @param ... Additional arguments passed to the model-specific fitter.
#'
#' @return Fitted model object.
#' @export
fit_model_vs <- function(train_dat,
                         model = c("rf", "lm"),
                         response = NULL,
                         predictors = NULL,
                         formula = NULL,
                         registry = vs_model_registry,
                         ...) {
  model <- match.arg(model)

  spec <- registry[[model]]
  if (is.null(spec) || is.null(spec$fit)) {
    stop("No registered fit function for model '", model, "'.", call. = FALSE)
  }

  if (is.null(formula)) {
    train_df <- drop_geom_if_sf(train_dat)

    response <- response %||%
      if ("outcome" %in% names(train_df)) "outcome" else
        if ("z" %in% names(train_df)) "z" else
          stop("Could not infer response column.", call. = FALSE)

    if (is.null(predictors)) {
      stop("predictors must be provided explicitly when formula is NULL.", call. = FALSE)
    }

    predictors <- intersect(predictors, names(train_df))
    if (length(predictors) == 0) {
      stop("No valid predictors found in training data.", call. = FALSE)
    }

    formula <- stats::as.formula(
      paste(response, "~", paste(predictors, collapse = " + "))
    )
  }

  fit_call <- c(
    list(
      train_data = train_dat,
      formula = formula
    ),
    spec$fit_args %||% list(),
    list(...)
  )

  do.call(spec$fit, fit_call)
}


#' Predict from a virtual-species model
#'
#' Dispatches to one of the registered virtual-species prediction methods.
#'
#' @param fit_obj Fitted model object.
#' @param newdata New data, a data.frame or sf object.
#' @param registry Model registry.
#' @param ... Additional arguments passed to the prediction method.
#'
#' @return Predictions or a prediction object, depending on the underlying model-specific prediction function.
predict_model_vs <- function(fit_obj,
                             newdata,
                             registry = vs_model_registry,
                             ...) {
  model_key <- fit_obj$type %||%
    stop("fit_obj$type is required for virtual-species prediction.", call. = FALSE)

  spec <- registry[[model_key]]
  if (is.null(spec) || is.null(spec$predict)) {
    stop("No registered predict function for model '", model_key, "'.", call. = FALSE)
  }

  spec$predict(fit_obj, newdata, ...)
}



#' Analyze a virtual-species case
#'
#' Runs deployment-oriented validation for a virtual-species case using
#' virtual-species-specific model adapters.
#'
#' @param sim_obj Virtual-species simulation object with `data$sample`, `data$grid`, and `meta`.
#' @param model Model identifier (`"rf"` or `"lm"`).
#' @param run_deployment Logical; evaluate full model on the target population.
#' @param run_loocv Logical; run leave-one-out CV.
#' @param run_random_cv Logical; run random k-fold CV.
#' @param run_spatial_cv Logical; run spatial k-fold CV.
#' @param run_buffered_loo Logical; run buffered LOO.
#' @param run_knndm_geo Logical; run geographical kNNDM.
#' @param run_knndm_feature Logical; run feature-space kNNDM.
#' @param cv_k Number of folds for k-fold CV.
#' @param knndm_k Number of folds for kNNDM.
#' @param random_cv_seed,spatial_cv_seed,knndm_seed Optional random seeds.
#' @param n_buffered_tasks Number of buffered tasks.
#' @param max_holdout_frac Maximum fraction removed in buffered tasks.
#' @param predictor_vars Predictor variables used for modeling.
#' @param env_vars Variables used as task descriptors.
#' @param twcv_specs TWCV specification list.
#' @param run_iwcv Logical; compute IWCV.
#' @param iwcv_vars Variables used for IWCV density-ratio estimation.
#' @param iwcv_shrink_lambda Shrinkage parameter for IWCV.
#' @param verbose Verbosity level.
#' @param existing_result Optional existing result object.
#' @param overwrite_existing Logical; overwrite existing components.
#' @param ... Additional arguments passed to model fitting.
#'
#' @return Object of class `"twcv_analysis_result"`.
analyze_vs <- function(sim_obj,
                       model = c("rf", "lm"),
                       run_deployment = TRUE,
                       run_loocv = TRUE,
                       run_random_cv = TRUE,
                       run_spatial_cv = TRUE,
                       run_buffered_loo = TRUE,
                       run_knndm_geo = FALSE,
                       run_knndm_feature = FALSE,
                       cv_k = 10,
                       knndm_k = 10,
                       random_cv_seed = NULL,
                       spatial_cv_seed = NULL,
                       knndm_seed = NULL,
                       n_buffered_tasks = 1000,
                       max_holdout_frac = 0.1,
                       predictor_vars = NULL,
                       env_vars = NULL,
                       twcv_specs = NULL,
                       run_iwcv = TRUE,
                       iwcv_vars = NULL,
                       iwcv_shrink_lambda = 0,
                       verbose = 0,
                       existing_result = NULL,
                       overwrite_existing = FALSE,
                       ...) {

  model <- match.arg(model)

  sample_dat <- sim_obj$data$sample
  grid_dat   <- sim_obj$data$grid

  response <- sim_obj$meta$response %||%
    if ("outcome" %in% names(sample_dat)) "outcome" else
      if ("z" %in% names(sample_dat)) "z" else
        stop("Could not infer response column.", call. = FALSE)

  predictor_vars <- predictor_vars %||%
    sim_obj$meta$predictors %||%
    stop("predictor_vars must be provided explicitly or stored in sim_obj$meta$predictors.", call. = FALSE)

  predictor_vars <- intersect(predictor_vars, names(sample_dat))
  if (length(predictor_vars) == 0) {
    stop("No valid predictor_vars found in sample_dat.", call. = FALSE)
  }

  env_vars <- env_vars %||% predictor_vars
  iwcv_vars <- iwcv_vars %||% env_vars

  if (is.null(twcv_specs)) {
    twcv_specs <- make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = TRUE,
      balance_by = 0.2,
      shrink_lambda = 0.2,
      name = "twcv_extended"
    )
  }

  out <- if (is.null(existing_result)) {
    list(
      meta = c(
        sim_obj$meta,
        list(
          model = model,
          response = response,
          predictor_vars = predictor_vars,
          env_vars = env_vars,
          iwcv_vars = iwcv_vars,
          twcv_specs = twcv_specs,
          cv_k = cv_k,
          knndm_k = knndm_k,
          run_deployment = run_deployment,
          run_loocv = run_loocv,
          run_random_cv = run_random_cv,
          run_spatial_cv = run_spatial_cv,
          run_buffered_loo = run_buffered_loo,
          run_knndm_geo = run_knndm_geo,
          run_knndm_feature = run_knndm_feature
        )
      )
    )
  } else {
    existing_result
  }

  need_run <- function(name) {
    overwrite_existing || is.null(out[[name]])
  }

  if (is.null(out$tasks) || overwrite_existing) {
    out$tasks <- compute_task_descriptors(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      env_vars = env_vars
    )
  }
  common_tasks <- out$tasks

  if (run_deployment && need_run("deployment")) {
    fit_obj <- fit_model_vs(
      train_dat = sample_dat,
      model = model,
      response = response,
      predictors = predictor_vars,
      ...
    )

    pred_obj <- predict_model_vs(
      fit_obj = fit_obj,
      newdata = grid_dat,
      return_type = "full"
    )

    perf <- summarize_prediction_performance(
      obs = grid_dat[[response]],
      pred = pred_obj$pred
    )

    model_based <- NULL
    if (!is.null(pred_obj$pred_var)) {
      model_based <- compute_model_based_risk_from_var(pred_obj$pred_var)
    }

    out$deployment <- list(
      predictions = pred_obj$pred,
      prediction_variance = pred_obj$pred_var,
      performance = perf,
      model_based = model_based,
      deployment_risk = unname(perf["mse"])
    )
  }

  if (run_loocv && need_run("loocv")) {
    folds_loocv <- make_loocv_folds(nrow(sample_dat))

    loocv_losses <- compute_cv_losses(
      sample_dat = sample_dat,
      folds = folds_loocv,
      model = model,
      response = response,
      fit_fun = fit_model_vs,
      predict_fun = predict_model_vs,
      predictors = predictor_vars,
      verbose = verbose,
      ...
    )

    loocv_aug <- augment_cv_task_descriptors(
      cv_losses = loocv_losses,
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      task_vars = env_vars
    )

    out$loocv <- list(
      losses = loocv_aug$losses,
      estimators = list(
        unweighted = summarize_losses(loocv_aug$losses)
      )
    )
  }

  if (run_random_cv && need_run("cv_random")) {
    if (!is.null(random_cv_seed)) set.seed(random_cv_seed)
    folds_random <- make_random_folds(nrow(sample_dat), k = cv_k)

    out$cv_random <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_random,
      model = model,
      response = response,
      fit_fun = fit_model_vs,
      predict_fun = predict_model_vs,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      twcv_specs = twcv_specs,
      verbose = verbose,
      ...
    )
    out$cv_random$folds <- folds_random
  }

  if (run_spatial_cv && need_run("cv_spatial")) {
    if (!is.null(spatial_cv_seed)) set.seed(spatial_cv_seed)
    folds_spatial <- make_spatial_folds(sample_dat, k = cv_k)

    out$cv_spatial <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_spatial,
      model = model,
      response = response,
      fit_fun = fit_model_vs,
      predict_fun = predict_model_vs,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      twcv_specs = twcv_specs,
      verbose = verbose,
      ...
    )
    out$cv_spatial$folds <- folds_spatial
  }

  if (run_buffered_loo && need_run("buffered_loo")) {
    buffered_tasks <- generate_buffered_loo_tasks(
      sample_dat = sample_dat,
      target_d = common_tasks$grid_tasks$d,
      n_tasks = n_buffered_tasks,
      max_holdout_frac = max_holdout_frac,
      max_dist = 1.1 * max(common_tasks$grid_tasks$d, na.rm = TRUE),
      verbose = verbose
    )

    buffered_cv <- compute_buffered_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      task_obj = buffered_tasks,
      model = model,
      response = response,
      fit_fun = fit_model_vs,
      predict_fun = predict_model_vs,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      verbose = verbose,
      ...
    )

    out$buffered_loo <- list(
      task_object = buffered_tasks,
      losses = buffered_cv$losses,
      estimators = buffered_cv$estimators,
      weights = buffered_cv$weights,
      twcv_specs = buffered_cv$twcv_specs
    )
  }

  if (run_knndm_geo && need_run("cv_knndm_geo")) {
    folds_knndm_geo <- make_knndm_geo_folds(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      predictor_vars = predictor_vars,
      k = knndm_k,
      seed = knndm_seed
    )

    out$cv_knndm_geo <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_knndm_geo,
      model = model,
      response = response,
      fit_fun = fit_model_vs,
      predict_fun = predict_model_vs,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      twcv_specs = twcv_specs,
      verbose = verbose,
      ...
    )
    out$cv_knndm_geo$folds <- folds_knndm_geo
  }

  if (run_knndm_feature && need_run("cv_knndm_feature")) {
    folds_knndm_feature <- make_knndm_feature_folds(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      predictor_vars = predictor_vars,
      k = knndm_k,
      seed = knndm_seed
    )

    out$cv_knndm_feature <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_knndm_feature,
      model = model,
      response = response,
      fit_fun = fit_model_vs,
      predict_fun = predict_model_vs,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      twcv_specs = twcv_specs,
      verbose = verbose,
      ...
    )
    out$cv_knndm_feature$folds <- folds_knndm_feature
  }

  if (is.null(out$distance_discrepancy) || overwrite_existing) {
    out$distance_discrepancy <- compute_distance_discrepancies(out)
    out$distance_discrepancy_table <- bind_distance_discrepancies(out$distance_discrepancy)
  }

  class(out) <- "twcv_analysis_result"
  out
}


