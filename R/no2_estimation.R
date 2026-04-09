#' Fit model (NO2 case-study binding)
#'
#' Adapter that maps the generic modeling interface to the NO2-specific
#' implementation.
#'
#' @param train_dat Training data frame.
#' @param model Model identifier.
#' @param response Ignored (handled internally).
#' @param predictors Ignored (handled internally).
#' @param ... Additional arguments passed to the NO2 model fitting function.
#'
#' @return Fitted model object.
fit_model <- function(train_dat,
                      model,
                      response = NULL,
                      predictors = NULL,
                      ...) {
  fit_model_no2(
    train_dat = train_dat,
    model = model,
    ...
  )
}


#' Predict model (NO2 case-study binding)
#'
#' Adapter that maps the generic prediction interface to the NO2-specific
#' implementation.
#'
#' @param fit Fitted model object.
#' @param newdata New data frame.
#' @param ... Additional arguments (ignored).
#'
#' @return Numeric vector of predictions.
predict_model <- function(fit,
                          newdata,
                          ...) {
  predict_no2_model(
    fit_obj = fit,
    newdata = newdata,
    return_type = "pred"
  )
}


#' Create NO2 case specification
#'
#' Defines default variable sets and metadata for the NO2 case study.
#'
#' @return List containing response variable, predictor variables, and
#'   feature-space configurations.
make_no2_case_spec <- function() {
  predictor_vars <- c("elevation", "distcoast", "pop_dens_local", "TRI", "TPI")

  list(
    case_name = "no2_germany_2018",
    response = "z",
    predictor_vars = predictor_vars,
    env_vars = predictor_vars,
    predictor_vars_knndm_feature = predictor_vars,
    predictor_vars_knndm_feature_extended = c("x", "y", predictor_vars)
  )
}



#' Compute distance-distribution discrepancies (NO2 wrapper)
#'
#' Wrapper around the generic discrepancy computation to retain NO2-specific
#' function naming.
#'
#' @param result_obj Result object returned by
#'   \code{analyze_no2_case_study()}.
#'
#' @return Discrepancy object.
compute_distance_discrepancies_no2 <- function(result_obj) {
  compute_distance_discrepancies(result_obj)
}


#' Bind distance-distribution discrepancies (NO2 wrapper)
#'
#' Converts discrepancy outputs into a tabular representation.
#'
#' @param x Discrepancy object.
#'
#' @return Data frame.
bind_distance_discrepancies_no2 <- function(x) {
  bind_distance_discrepancies(x)
}



#' Analyze NO2 case study using deployment-oriented validation
#'
#' Executes a full evaluation pipeline for the NO2 case study, combining
#' multiple cross-validation strategies with deployment-oriented estimators
#' (DWCV, TWCV, IWCV). The function orchestrates model fitting, prediction,
#' task descriptor construction, and estimator computation.
#'
#' Supported validation schemes include:
#' \itemize{
#'   \item Leave-one-out CV (LOOCV)
#'   \item Random k-fold CV
#'   \item Spatial k-fold CV
#'   \item Buffered leave-one-out CV
#'   \item kNNDM (geographical and feature space)
#' }
#'
#' @param sample_dat Data frame of monitoring observations.
#' @param grid_dat Data frame representing deployment locations.
#' @param model Model identifier ("rf", "ked", "ked_het_pop").
#' @param response Response variable name.
#' @param predictor_vars Predictor variables used for modeling.
#' @param env_vars Variables used as task descriptors.
#' @param iwcv_vars Variables used for IWCV density-ratio estimation.
#' @param predictor_vars_knndm_feature Predictor variables for feature-space kNNDM.
#' @param predictor_vars_knndm_feature_extended Extended feature set including coordinates.
#' @param twcv_specs TWCV specification set.
#' @param twcv_specs_knndm_geo TWCV specs for geographical kNNDM.
#' @param twcv_specs_knndm_feature TWCV specs for feature-space kNNDM.
#' @param twcv_specs_knndm_feature_extended TWCV specs for extended feature-space kNNDM.
#' @param run_grid_prediction Logical; compute full-model grid predictions.
#' @param run_loocv Logical; run LOOCV.
#' @param run_random_cv Logical; run random k-fold CV.
#' @param run_spatial_cv Logical; run spatial k-fold CV.
#' @param run_buffered_loo Logical; run buffered LOO.
#' @param run_knndm_geo Logical; run geographical kNNDM.
#' @param run_knndm_feature Logical; run feature-space kNNDM.
#' @param run_knndm_feature_extended Logical; run extended feature-space kNNDM.
#' @param cv_k Number of folds for k-fold CV.
#' @param knndm_k Number of folds for kNNDM.
#' @param random_cv_seed Seed for random CV.
#' @param spatial_cv_seed Seed for spatial CV.
#' @param knndm_seed Seed for kNNDM.
#' @param n_buffered_tasks Number of buffered tasks.
#' @param max_holdout_frac Maximum fraction of excluded observations.
#' @param min_train_n Minimum training size.
#' @param max_dist_buffer_mult Scaling factor for maximum buffer radius.
#' @param quantile_by Quantile spacing for discretization.
#' @param verbose Verbosity level.
#' @param overwrite_existing Logical; overwrite existing results.
#' @param existing_result Optional previous result object to extend.
#' @param ... Additional arguments passed to model fitting.
#'
#' @return Object of class `"no2_case_study_result"` containing:
#'   \describe{
#'     \item{meta}{Metadata describing the analysis configuration.}
#'     \item{tasks}{Common task descriptors.}
#'     \item{fit}{Full-data fitted model.}
#'     \item{grid_prediction}{Predictions on deployment grid.}
#'     \item{model_based}{Model-based performance summaries.}
#'     \item{cv_*}{Results for different CV schemes.}
#'     \item{buffered_loo}{Buffered validation results.}
#'     \item{distance_discrepancy}{Distribution mismatch diagnostics.}
#'   }
#'
#' @seealso \code{\link{compute_cv_estimators}},
#'   \code{\link{compute_buffered_estimators}},
#'   \code{\link{make_twcv_spec_set_full}}
analyze_no2_case_study <- function(
    sample_dat,
    grid_dat,
    model,
    response = "z",
    predictor_vars = c("elevation", "distcoast", "pop_dens_local", "TRI", "TPI"),
    env_vars = predictor_vars,
    iwcv_vars = predictor_vars,
    predictor_vars_knndm_feature = predictor_vars,
    predictor_vars_knndm_feature_extended = c("x", "y", predictor_vars),
    twcv_specs = NULL,
    twcv_specs_knndm_geo = NULL,
    twcv_specs_knndm_feature = NULL,
    twcv_specs_knndm_feature_extended = NULL,
    run_grid_prediction = TRUE,
    run_loocv = TRUE,
    run_random_cv = TRUE,
    run_spatial_cv = TRUE,
    run_buffered_loo = TRUE,
    run_knndm_geo = TRUE,
    run_knndm_feature = TRUE,
    run_knndm_feature_extended = FALSE,
    cv_k = 10,
    knndm_k = 10,
    random_cv_seed = NULL,
    spatial_cv_seed = NULL,
    knndm_seed = 1,
    n_buffered_tasks = 5000,
    max_holdout_frac = 0.25,
    min_train_n = 10,
    max_dist_buffer_mult = 1.1,
    quantile_by = 0.2,
    verbose = 0,
    overwrite_existing = TRUE,
    existing_result = NULL,
    ...
) {
  model <- match.arg(model, c("rf", "ked", "ked_het_pop"))

  # Use the shared TWCV specification builder.
  if (is.null(twcv_specs)) {
    twcv_specs <- make_twcv_spec_set_full(
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      include_distance = TRUE,
      balance_by = quantile_by,
      shrink_lambda = 0.2,
      fine_balance_by = 0.1
    )
  }

  twcv_specs_knndm_geo <- twcv_specs_knndm_geo %||% twcv_specs
  twcv_specs_knndm_feature <- twcv_specs_knndm_feature %||% twcv_specs
  twcv_specs_knndm_feature_extended <- twcv_specs_knndm_feature_extended %||% twcv_specs

  out <- existing_result %||% list()

  out$meta <- utils::modifyList(
    out$meta %||% list(),
    list(
      case_study = "no2_germany_2018",
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      iwcv_vars = iwcv_vars,
      predictor_vars_knndm_feature = predictor_vars_knndm_feature,
      predictor_vars_knndm_feature_extended = predictor_vars_knndm_feature_extended,
      cv_k = cv_k,
      knndm_k = knndm_k,
      quantile_by = quantile_by,
      n_sample = nrow(sample_dat),
      n_grid = nrow(grid_dat)
    )
  )

  need_run <- function(component_name) {
    overwrite_existing || is.null(out[[component_name]])
  }

  # ----------------------------------------------------------
  # Common task descriptors
  # ----------------------------------------------------------
  if (is.null(out$tasks) || overwrite_existing) {
    log_message(verbose, 1, "Computing common task descriptors...")

    out$tasks <- compute_task_descriptors(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      env_vars = env_vars#,
      #iwcv_vars = iwcv_vars
    )
  }

  common_tasks <- out$tasks

  # ----------------------------------------------------------
  # Full-model grid prediction
  # No oracle deployment truth is available for the NO2 case.
  # We therefore keep only model-based summaries on the grid.
  # ----------------------------------------------------------
  if (run_grid_prediction && need_run("grid_prediction")) {
    log_message(verbose, 1, "Fitting full model: ", model)

    fit_obj <- fit_model_no2(
      train_dat = sample_dat,
      model = model,
      ...
    )

    log_message(verbose, 1, "Predicting to deployment grid")
    grid_pred <- compute_no2_grid_predictions(fit_obj, grid_dat)

    out$fit <- fit_obj
    out$grid_prediction <- grid_pred
    out$model_based <- grid_pred$model_based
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
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs,
      iwcv_vars = iwcv_vars,
      run_iwcv = !is.null(iwcv_vars),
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
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs,
      iwcv_vars = iwcv_vars,
      run_iwcv = !is.null(iwcv_vars),
      verbose = verbose,
      ...
    )

    cv_spatial$folds <- folds_spatial
    out$cv_spatial <- cv_spatial
  }

  # ----------------------------------------------------------
  # Buffered LOO
  # Reuse the refined shared generator from cv_generic.R
  # ----------------------------------------------------------
  if (run_buffered_loo && need_run("buffered_loo")) {
    log_message(verbose, 1, "Running buffered leave-one-out CV")

    buffered_tasks <- generate_buffered_loo_tasks(
      sample_dat = sample_dat,
      target_d = common_tasks$grid_tasks$d,
      n_tasks = n_buffered_tasks,
      max_holdout_frac = max_holdout_frac,
      min_train_n = min_train_n,
      max_dist = max_dist_buffer_mult * max(common_tasks$grid_tasks$d, na.rm = TRUE),
      verbose = verbose
    )

    buffered_cv <- compute_buffered_estimators(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      task_obj = buffered_tasks,
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs,
      iwcv_vars = iwcv_vars,
      run_iwcv = !is.null(iwcv_vars),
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
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs_knndm_geo,
      iwcv_vars = iwcv_vars,
      run_iwcv = !is.null(iwcv_vars),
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
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs_knndm_feature,
      iwcv_vars = iwcv_vars,
      run_iwcv = !is.null(iwcv_vars),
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
      model = model,
      response = response,
      predictor_vars = predictor_vars,
      env_vars = env_vars,
      twcv_specs = twcv_specs_knndm_feature_extended,
      iwcv_vars = iwcv_vars,
      run_iwcv = !is.null(iwcv_vars),
      verbose = verbose,
      ...
    )

    cv_knndm_feature_extended$folds <- folds_knndm_feature_extended
    out$cv_knndm_feature_extended <- cv_knndm_feature_extended
  }

  # ----------------------------------------------------------
  # Distance-distribution discrepancy summaries
  # ----------------------------------------------------------
  log_message(verbose, 1, "Computing distance-distribution discrepancies")
  out$distance_discrepancy <- compute_distance_discrepancies_no2(out)
  out$distance_discrepancy_table <- bind_distance_discrepancies_no2(out$distance_discrepancy)

  class(out) <- "no2_case_study_result"
  out
}


#' Analyze multiple NO2 models
#'
#' Runs \code{analyze_no2_case_study()} for multiple model types.
#'
#' @param sample_dat Data frame of observations.
#' @param grid_dat Data frame of deployment locations.
#' @param models Character vector of model identifiers.
#' @param verbose Verbosity level.
#' @param ... Additional arguments passed to
#'   \code{analyze_no2_case_study()}.
#'
#' @return Object of class `"no2_case_study_multi_model_result"` containing
#'   results for each model.
analyze_no2_models <- function(sample_dat,
                               grid_dat,
                               models = c("rf", "ked", "ked_het_pop"),
                               verbose = 0,
                               ...) {
  res <- stats::setNames(vector("list", length(models)), models)

  for (m in models) {
    log_message(verbose, 1, "========================================")
    log_message(verbose, 1, "Analyzing model: ", m)
    log_message(verbose, 1, "========================================")

    res[[m]] <- analyze_no2_case_study(
      sample_dat = sample_dat,
      grid_dat = grid_dat,
      model = m,
      verbose = verbose,
      ...
    )
  }

  structure(
    list(results = res),
    class = "no2_case_study_multi_model_result"
  )
}


#' Save NO2 analysis result
#'
#' Saves a result object to disk as an RDS file.
#'
#' @param result_obj Result object returned by
#'   \code{analyze_no2_case_study()}.
#' @param dir Output directory.
#' @param prefix Filename prefix.
#' @param compress Logical; use compression.
#'
#' @return Invisibly returns the file path.
save_no2_analysis_result <- function(result_obj,
                                     dir = "analysis",
                                     prefix = "no2",
                                     compress = TRUE) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)

  filename <- sprintf("%s_model-%s.rds", prefix, result_obj$meta$model)
  path <- file.path(dir, filename)
  saveRDS(result_obj, file = path, compress = compress)
  invisible(path)
}
