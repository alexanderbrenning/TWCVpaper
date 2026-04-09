
#' Analyze a simulation replicate
#'
#' Runs a full validation workflow for a single simulation replicate, including:
#'
#' - Full-model deployment evaluation
#' - Multiple cross-validation schemes (LOOCV, random CV, spatial CV)
#' - Buffered leave-one-out validation
#' - Optional kNNDM-based validation schemes
#' - Estimation of deployment-oriented performance via DWCV, TWCV, and IWCV
#'
#' The function orchestrates task generation, model fitting, prediction, and
#' estimator computation. Results are returned as a structured object of class
#' `"twcv_analysis_result"`.
#'
#' @param sim_obj Simulation object containing at least:
#'   \describe{
#'     \item{data$sample}{Sampled observations}
#'     \item{data$grid}{Deployment grid}
#'     \item{meta}{Simulation metadata}
#'   }
#' @param model Model identifier (`"rf"` or `"ked"`).
#' @param run_deployment Logical; evaluate full model on grid.
#' @param run_loocv Logical; run leave-one-out CV.
#' @param run_random_cv Logical; run random k-fold CV.
#' @param run_spatial_cv Logical; run spatial k-fold CV.
#' @param run_buffered_loo Logical; run buffered LOO validation.
#' @param run_knndm_geo Logical; run geographical kNNDM.
#' @param run_knndm_feature Logical; run feature-space kNNDM.
#' @param run_knndm_feature_extended Logical; run extended feature-space kNNDM.
#' @param cv_k Number of folds for k-fold CV.
#' @param knndm_k Number of neighbors for kNNDM.
#' @param random_cv_seed,spatial_cv_seed,knndm_seed Optional RNG seeds.
#' @param n_buffered_tasks Number of buffered tasks to generate.
#' @param max_holdout_frac Maximum fraction removed in buffered tasks.
#' @param env_vars Task descriptor variables.
#' @param predictor_vars Predictor variables for model fitting.
#' @param predictor_vars_knndm_feature Predictor variables for feature kNNDM.
#' @param predictor_vars_knndm_feature_extended Predictor variables for extended kNNDM.
#' @param twcv_specs TWCV specification list.
#' @param twcv_specs_knndm_geo,twcv_specs_knndm_feature,twcv_specs_knndm_feature_extended
#'   TWCV specs for respective CV schemes.
#' @param run_iwcv Logical; compute IWCV.
#' @param iwcv_vars Variables used for density-ratio estimation.
#' @param iwcv_shrink_lambda Shrinkage parameter for IWCV.
#' @param verbose Verbosity level.
#' @param existing_result Optional existing result object to update.
#' @param overwrite_existing Logical; overwrite existing components.
#' @param ... Additional arguments passed to model fitting.
#'
#' @return An object of class `"twcv_analysis_result"` containing:
#'   \describe{
#'     \item{meta}{Metadata and configuration}
#'     \item{tasks}{Common task descriptors}
#'     \item{deployment}{Deployment performance (if requested)}
#'     \item{cv_*}{Results for each validation scheme}
#'     \item{distance_discrepancy}{Distribution mismatch diagnostics}
#'   }
analyze_sim <- function(sim_obj,
                        model = c("rf", "ked"),
                        run_deployment = TRUE,
                        run_loocv = TRUE,
                        run_random_cv = TRUE,
                        run_spatial_cv = TRUE,
                        run_buffered_loo = TRUE,
                        run_knndm_geo = FALSE,
                        run_knndm_feature = FALSE,
                        run_knndm_feature_extended = FALSE,
                        cv_k = 10,
                        knndm_k = 10,
                        random_cv_seed = NULL,
                        spatial_cv_seed = NULL,
                        knndm_seed = NULL,
                        n_buffered_tasks = 1000,
                        max_holdout_frac = 0.1,
                        env_vars = NULL,
                        predictor_vars = NULL,
                        predictor_vars_knndm_feature = NULL,
                        predictor_vars_knndm_feature_extended = NULL,
                        twcv_specs = NULL,
                        twcv_specs_knndm_geo = NULL,
                        twcv_specs_knndm_feature = NULL,
                        twcv_specs_knndm_feature_extended = NULL,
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
    if ("z" %in% names(sample_dat)) "z" else
      if ("outcome" %in% names(sample_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  predictor_vars <- predictor_vars %||%
    sim_obj$meta$predictors %||%
    intersect(
      setdiff(names(sample_dat), c("id", "set", "x", "y", "z", "outcome")),
      setdiff(names(grid_dat),   c("id", "set", "x", "y", "z", "outcome"))
    )

  # env_vars <- env_vars %||% predictor_vars %||% c("x1", "x2", "x3", "x4")
  # iwcv_vars <- iwcv_vars %||% env_vars %||% c("x1", "x2", "x3", "x4")

  predictor_vars_knndm_feature <- predictor_vars_knndm_feature %||% predictor_vars
  predictor_vars_knndm_feature_extended <- predictor_vars_knndm_feature_extended %||% env_vars

  if (is.null(twcv_specs)) {
    twcv_specs <- make_twcv_specs(
      predictor_vars = predictor_vars,
      include_distance = TRUE,
      balance_by = 0.2,
      shrink_lambda = 0.2,
      name = "twcv"
    )
  }

  if (is.null(twcv_specs_knndm_geo)) {
    twcv_specs_knndm_geo <- twcv_specs
  }

  if (is.null(twcv_specs_knndm_feature)) {
    twcv_specs_knndm_feature <- make_twcv_specs(
      predictor_vars = predictor_vars_knndm_feature,
      include_distance = TRUE,
      balance_by = 0.2,
      shrink_lambda = 0.2,
      name = "twcv"
    )
  }

  if (is.null(twcv_specs_knndm_feature_extended)) {
    twcv_specs_knndm_feature_extended <- make_twcv_specs(
      predictor_vars = predictor_vars_knndm_feature_extended,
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
          predictor_vars_knndm_feature = predictor_vars_knndm_feature,
          predictor_vars_knndm_feature_extended = predictor_vars_knndm_feature_extended,
          twcv_specs = twcv_specs,
          twcv_specs_knndm_geo = twcv_specs_knndm_geo,
          twcv_specs_knndm_feature = twcv_specs_knndm_feature,
          twcv_specs_knndm_feature_extended = twcv_specs_knndm_feature_extended,
          cv_k = cv_k,
          knndm_k = knndm_k,
          run_deployment = run_deployment,
          run_loocv = run_loocv,
          run_random_cv = run_random_cv,
          run_spatial_cv = run_spatial_cv,
          run_buffered_loo = run_buffered_loo,
          run_knndm_geo = run_knndm_geo,
          run_knndm_feature = run_knndm_feature,
          run_knndm_feature_extended = run_knndm_feature_extended
        )
      )
    )
  } else {
    existing_result
  }

  need_run <- function(name) {
    overwrite_existing || is.null(out[[name]])
  }

  # ----------------------------------------------------------
  # Common task descriptors
  # ----------------------------------------------------------
  if (is.null(out$tasks) || overwrite_existing) {
    log_message(verbose, 1, "Computing common task descriptors...")
    out$tasks <- compute_task_descriptors(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      env_vars = env_vars
    )
  }
  common_tasks <- out$tasks

  # ----------------------------------------------------------
  # Full-data model fit and deployment evaluation
  # ----------------------------------------------------------
  if (run_deployment && need_run("deployment")) {
    log_message(verbose, 1, "Fitting full model for deployment evaluation (", model, ")")

    fit_obj <- fit_model_sim(
      sample_dat,
      model = model,
      response = response,
      predictors = predictor_vars,
      ...
    )

    log_message(verbose, 1, "Computing deployment performance")
    deployment <- compute_deployment_risk(
      fit_obj = fit_obj,
      grid_dat = grid_dat,
      response = response
    )

    out$fit <- fit_obj
    out$deployment <- deployment
  }

  # ----------------------------------------------------------
  # LOOCV
  # ----------------------------------------------------------
  if (run_loocv && need_run("loocv")) {
    log_message(verbose, 1, "Running LOOCV")

    folds_loocv <- make_loocv_folds(nrow(sample_dat))

    loocv_losses <- compute_cv_losses(
      sample_dat = sample_dat,
      folds = folds_loocv,
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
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

  # ----------------------------------------------------------
  # Random k-fold CV
  # ----------------------------------------------------------
  if (run_random_cv && need_run("cv_random")) {
    log_message(verbose, 1, "Running random ", cv_k, "-fold CV")

    if (!is.null(random_cv_seed)) set.seed(random_cv_seed)
    folds_random <- make_random_folds(nrow(sample_dat), k = cv_k)

    cv_random <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_random,
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      twcv_specs = twcv_specs,
      verbose = verbose,
      ...
    )

    cv_random$folds <- folds_random
    out$cv_random <- cv_random
  }

  # ----------------------------------------------------------
  # Spatial k-fold CV
  # ----------------------------------------------------------
  if (run_spatial_cv && need_run("cv_spatial")) {
    log_message(verbose, 1, "Running spatial ", cv_k, "-fold CV")

    if (!is.null(spatial_cv_seed)) set.seed(spatial_cv_seed)
    folds_spatial <- make_spatial_folds(sample_dat, k = cv_k)

    cv_spatial <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_spatial,
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      verbose = verbose,
      ...
    )

    cv_spatial$folds <- folds_spatial
    out$cv_spatial <- cv_spatial
  }

  # ----------------------------------------------------------
  # Buffered LOO
  # ----------------------------------------------------------
  if (run_buffered_loo && need_run("buffered_loo")) {
    log_message(verbose, 1, "Running buffered LOO CV")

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
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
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
      results = buffered_cv
    )
  }

  # ----------------------------------------------------------
  # kNNDM in geographical space
  # ----------------------------------------------------------
  if (run_knndm_geo && need_run("cv_knndm_geo")) {
    log_message(verbose, 1, "Running geographical kNNDM")

    folds_knndm_geo <- make_knndm_geo_folds(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      predictor_vars = predictor_vars,
      k = knndm_k,
      seed = knndm_seed
    )

    cv_knndm_geo <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_knndm_geo,
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs_knndm_geo,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      verbose = verbose,
      ...
    )

    cv_knndm_geo$folds <- folds_knndm_geo
    out$cv_knndm_geo <- cv_knndm_geo
  }

  # ----------------------------------------------------------
  # kNNDM in feature space
  # ----------------------------------------------------------
  if (run_knndm_feature && need_run("cv_knndm_feature")) {
    log_message(verbose, 1, "Running feature-space kNNDM")

    folds_knndm_feature <- make_knndm_feature_folds(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      predictor_vars = predictor_vars_knndm_feature,
      k = knndm_k,
      seed = knndm_seed
    )

    cv_knndm_feature <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_knndm_feature,
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs_knndm_feature,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      verbose = verbose,
      ...
    )

    cv_knndm_feature$folds <- folds_knndm_feature
    out$cv_knndm_feature <- cv_knndm_feature
  }

  # ----------------------------------------------------------
  # kNNDM in extended feature space
  # ----------------------------------------------------------
  if (run_knndm_feature_extended && need_run("cv_knndm_feature_extended")) {
    log_message(verbose, 1, "Running extended feature-space kNNDM")

    folds_knndm_feature_extended <- make_knndm_feature_folds(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      predictor_vars = predictor_vars_knndm_feature_extended,
      k = knndm_k,
      seed = knndm_seed
    )

    cv_knndm_feature_extended <- compute_cv_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      folds = folds_knndm_feature_extended,
      fit_fun = fit_model_sim,
      predict_fun = predict_model_sim,
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs_knndm_feature_extended,
      iwcv_vars = iwcv_vars,
      run_iwcv = run_iwcv,
      iwcv_shrink_lambda = iwcv_shrink_lambda,
      verbose = verbose,
      ...
    )

    cv_knndm_feature_extended$folds <- folds_knndm_feature_extended
    out$cv_knndm_feature_extended <- cv_knndm_feature_extended
  }

  # ----------------------------------------------------------
  # Distance-distribution discrepancy summaries
  # ----------------------------------------------------------
  if (is.null(out$distance_discrepancy) || overwrite_existing) {
    log_message(verbose, 1, "Computing distance-distribution discrepancies")
    out$distance_discrepancy <- compute_distance_discrepancies(out)
    out$distance_discrepancy_table <- bind_distance_discrepancies(out$distance_discrepancy)
  }

  class(out) <- "twcv_analysis_result"
  out
}


#' Analyze a simulation replicate and persist results
#'
#' Wrapper around [analyze_sim()] that loads an existing result (if
#' present), updates it, and writes it back to disk.
#'
#' @param sim_obj Simulation object.
#' @param file Output file path (RDS).
#' @param overwrite_existing Logical; overwrite existing components.
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to [analyze_sim()].
#'
#' @return Invisibly returns the updated analysis result.
analyze_sim_file <- function(sim_obj,
                             file,
                             overwrite_existing = FALSE,
                             verbose = 0,
                             ...) {
  existing_result <- NULL

  if (file.exists(file)) {
    if (verbose >= 1) {
      message("Loading existing result: ", file)
    }
    existing_result <- readRDS(file)
  }

  res <- analyze_sim(
    sim_obj = sim_obj,
    existing_result = existing_result,
    overwrite_existing = overwrite_existing,
    verbose = verbose,
    ...
  )

  saveRDS(res, file)

  if (verbose >= 1) {
    message("Saved updated result: ", file)
  }

  invisible(res)
}



#' Analyze multiple models for a simulation replicate
#'
#' Runs [analyze_sim()] for multiple model types and returns a combined
#' result object.
#'
#' @param sim_obj Simulation object.
#' @param models Character vector of model identifiers.
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to [analyze_sim()].
#'
#' @return Object of class `"twcv_multi_model_result"` containing:
#'   \describe{
#'     \item{simulation_meta}{Simulation metadata}
#'     \item{results}{Named list of model-specific results}
#'   }
analyze_sim_models <- function(sim_obj,
                               models = c("rf", "ked"),
                               verbose = 0,
                               ...) {

  res <- stats::setNames(vector("list", length(models)), models)

  for (m in models) {
    log_message(verbose, 1, "========================================")
    log_message(verbose, 1, "Analyzing model: ", m)
    log_message(verbose, 1, "========================================")

    res[[m]] <- analyze_sim(
      sim_obj = sim_obj,
      model = m,
      verbose = verbose,
      ...
    )
  }

  structure(
    list(
      simulation_meta = sim_obj$meta,
      results = res
    ),
    class = "twcv_multi_model_result"
  )
}



#' Construct a standardized filename for analysis results
#'
#' Generates a file name encoding simulation metadata and model identity.
#'
#' @param sim_meta Simulation metadata list.
#' @param model Optional model identifier.
#' @param prefix Filename prefix.
#'
#' @return Character string (filename with `.rds` extension).
make_analysis_name <- function(sim_meta, model = NULL, prefix = "analysis") {
  rho_label <- gsub("\\.", "p", sprintf("%0.2f", sim_meta$eps_range))

  base <- sprintf(
    "%s_sd-%s_trend-%s_rho-%s_rep-%04d",
    prefix,
    sim_meta$sampling_design,
    sim_meta$trend_scenario,
    rho_label,
    sim_meta$replicate
  )

  if (!is.null(model)) {
    base <- paste0(base, "_model-", model)
  }

  paste0(base, ".rds")
}


#' Save an analysis result to disk
#'
#' Saves a result object to an RDS file, optionally generating a standardized
#' filename based on metadata.
#'
#' @param result_obj Result object of class `"twcv_analysis_result"` or
#'   `"twcv_multi_model_result"`.
#' @param dir Output directory.
#' @param filename Optional filename.
#' @param compress Logical; use compression.
#'
#' @return Invisibly returns the file path.
save_analysis_result <- function(result_obj,
                                 dir = "results",
                                 filename = NULL,
                                 compress = TRUE) {
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }

  if (is.null(filename)) {
    if (inherits(result_obj, "twcv_analysis_result")) {
      filename <- make_analysis_name(result_obj$meta, model = result_obj$meta$model)
    } else if (inherits(result_obj, "twcv_multi_model_result")) {
      filename <- make_analysis_name(result_obj$simulation_meta, model = "both")
    } else {
      stop("Unknown result object class.")
    }
  }

  path <- file.path(dir, filename)
  saveRDS(result_obj, file = path, compress = compress)
  invisible(path)
}


#' Summary method for multi-model TWCV analysis results
#'
#' Prints a concise summary of results across multiple models.
#'
#' @param object Object of class `"twcv_multi_model_result"`.
#' @param ... Unused.
summary.twcv_multi_model_result <- function(object, ...) {
  cat("TWCV multi-model analysis\n")
  cat("Sampling design:", object$simulation_meta$sampling_design, "\n")
  cat("Trend scenario:", object$simulation_meta$trend_scenario, "\n")
  cat("Residual range:", object$simulation_meta$eps_range, "\n\n")

  for (nm in names(object$results)) {
    cat("---", nm, "---\n")
    summary(object$results[[nm]])
    cat("\n")
  }
}



#' Summary of buffered validation tasks
#'
#' Provides a concise overview of buffered task feasibility and characteristics.
#'
#' @param object Buffered task object.
#' @param ... Unused.
summary.twcv_buffered_tasks <- function(object, ...) {
  ti <- object$task_info

  cat("Buffered validation tasks\n")
  cat("Total tasks:    ", nrow(ti), "\n")
  cat("Feasible tasks: ", sum(ti$feasible), "\n")
  cat("Feasibility rate:", round(mean(ti$feasible), 3), "\n")

  ti_ok <- ti[ti$feasible, , drop = FALSE]
  if (nrow(ti_ok) > 0) {
    cat("Realized distance range (feasible): ",
        paste(round(range(ti_ok$d_realized, na.rm = TRUE), 4), collapse = " - "),
        "\n")
    cat("Training size range (feasible):    ",
        paste(range(ti_ok$n_train), collapse = " - "),
        "\n")
  }
}


