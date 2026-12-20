#' Validate a fitted variogram model
#'
#' Checks whether a variogram model object returned by
#' [gstat::fit.variogram()] satisfies basic validity conditions required for
#' kriging. The function verifies structure, required columns, and parameter
#' constraints (finite values, non-negative partial sills, positive ranges for
#' structural components).
#'
#' @param vgm_model Object returned by [gstat::fit.variogram()], typically a
#'   data frame describing the variogram model.
#'
#' @return Logical indicating whether the variogram model is valid.
is_valid_variogram_model <- function(vgm_model) {
  if (is.null(vgm_model)) return(FALSE)
  if (!is.data.frame(vgm_model)) return(FALSE)
  if (!nrow(vgm_model)) return(FALSE)

  req_cols <- c("model", "psill", "range")
  if (!all(req_cols %in% names(vgm_model))) return(FALSE)

  if (any(!is.finite(vgm_model$psill))) return(FALSE)
  if (any(!is.finite(vgm_model$range))) return(FALSE)

  if (any(vgm_model$psill < 0)) return(FALSE)

  main_idx <- which(!(vgm_model$model %in% c("Nug", "Err")))
  if (length(main_idx) == 0) return(FALSE)

  if (any(vgm_model$range[main_idx] <= 0)) return(FALSE)

  TRUE
}


#' Fit a simulation-study prediction model
#'
#' Fits a predictive model used in the simulation study. Supported model types:
#'
#' - `"rf"`: Random forest regression using \pkg{ranger}
#' - `"ked"`: Heteroscedastic regression kriging (KED) with a linear mean model
#'   and a variance model depending on `x1`
#'
#' The KED model proceeds in three steps:
#' 1. Fit a mean model using linear regression
#' 2. Model heteroscedastic variance via squared residuals
#' 3. Fit a variogram to standardized residuals for kriging
#'
#' @param sample_dat Data frame containing training data.
#' @param model Model identifier (`"rf"` or `"ked"`).
#' @param predictors Character vector of predictor variables.
#' @param response Name of the response variable.
#' @param rf_num_threads Number of threads for random forest fitting.
#' @param ... Additional arguments passed to model-specific fitting routines.
#'
#' @return A list representing the fitted model, with a `type` field identifying
#'   the model class and additional components required for prediction.
fit_model_sim <- function(sample_dat,
                          model = c("rf", "ked"),
                          predictors = NULL,
                          response = "z",
                          rf_num_threads = 1,
                          ...) {

  model <- match.arg(model)

  if (length(predictors) == 0) {
    stop("No predictor variables available for model fitting.", call. = FALSE)
  }

  if (!all(c("x", "y") %in% names(sample_dat))) {
    stop("sample_dat must contain columns 'x' and 'y'.", call. = FALSE)
  }

  # ---------------- RF ----------------
  if (model == "rf") {

    fml <- stats::as.formula(
      paste(response, "~", paste(predictors, collapse = " + "))
    )

    fit <- ranger::ranger(
      formula = fml,
      data = sample_dat,
      num.trees = 500,
      write.forest = TRUE,
      keep.inbag = FALSE,
      oob.error = TRUE,
      num.threads = rf_num_threads,
      ...
    )

    return(list(
      type = "rf",
      fit = fit,
      predictors = predictors,
      response = response,
      oob_mse = fit$prediction.error
    ))
  }

  # ---------------- KED ----------------
  if (model == "ked") {

    if (!(response %in% names(sample_dat))) {
      stop("Response column not found in sample_dat.", call. = FALSE)
    }

    if (!("x1" %in% names(sample_dat))) {
      stop("Model 'ked' requires column 'x1'.", call. = FALSE)
    }

    dat <- sample_dat

    # --- Mean model ---
    mean_predictors <- intersect(c("x1", "x2"), names(dat))
    if (length(mean_predictors) == 0) {
      stop("Could not construct mean model for ked.", call. = FALSE)
    }

    mean_model <- stats::lm(
      stats::as.formula(paste(response, "~", paste(mean_predictors, collapse = " + "))),
      data = dat
    )

    mu_hat <- stats::predict(mean_model, dat)
    e <- dat[[response]] - mu_hat

    # --- Variance model ---
    e2 <- e^2
    var_model <- stats::lm(e2 ~ x1, data = transform(dat, e2 = e2))

    sigma2_hat_raw <- stats::predict(var_model, dat)

    pos_e2 <- e2[e2 > 0]
    var_floor <- if (length(pos_e2)) {
      max(1e-8, 0.05 * stats::median(pos_e2, na.rm = TRUE))
    } else {
      1e-8
    }

    sigma2_hat <- pmax(sigma2_hat_raw, var_floor)
    sigma_hat <- sqrt(sigma2_hat)

    # --- Standardization ---
    e_star <- e / sigma_hat

    train_data <- transform(dat,
                            e = e,
                            e2 = e2,
                            sigma2_hat = sigma2_hat,
                            e_star = e_star
    )

    # Pool residuals at coincident coordinates only for the spatial model.
    krige_data <- stats::aggregate(e_star ~ x + y, data = train_data, FUN = mean)
    if (nrow(krige_data) == nrow(train_data)) {
      krige_data <- train_data[, c("x", "y", "e_star")]
    }
    train_sf <- sf::st_as_sf(krige_data, coords = c("x", "y"), crs = NA)

    # --- Variogram ---
    v_emp <- gstat::variogram(e_star ~ 1, data = train_sf, cressie = TRUE)

    max_dist <- max(v_emp$dist, na.rm = TRUE)
    sill_init <- stats::var(krige_data$e_star, na.rm = TRUE)
    if (!is.finite(sill_init) || sill_init <= 0) sill_init <- 1

    nugget_init <- 0.1 * sill_init
    psill_init <- 0.9 * sill_init
    range_init <- if (is.finite(max_dist) && max_dist > 0) 0.3 * max_dist else 1

    vgm_init_exp <- gstat::vgm(psill_init, "Exp", range_init, nugget_init)

    fit_variogram_safe <- function(v_emp, model_init) {
      out <- tryCatch(
        gstat::fit.variogram(v_emp, model_init),
        error = function(e) NULL
      )
      if (!is_valid_variogram_model(out) || sum(out$psill) <= 0) return(NULL)
      out
    }

    variogram_model <- fit_variogram_safe(v_emp, vgm_init_exp)

    if (is.null(variogram_model)) {
      vgm_init_sph <- gstat::vgm(psill_init, "Sph", range_init, nugget_init)
      variogram_model <- fit_variogram_safe(v_emp, vgm_init_sph)
    }

    if (is.null(variogram_model)) {
      variogram_model <- vgm_init_exp
    }

    return(list(
      type = "ked",
      response = response,
      predictors = mean_predictors,
      mean_model = mean_model,
      var_model = var_model,
      var_floor = var_floor,
      variogram_model = variogram_model,
      train_data = train_data,
      krige_data = krige_data,
      fallback_variogram = vgm_init_exp,
      duplicate_count = nrow(train_data) - nrow(krige_data),
      variogram_initial_fallback = identical(variogram_model, vgm_init_exp)
    ))
  }

  stop("Unknown model type.", call. = FALSE)
}


#' Predict from a simulation-study model
#'
#' Generates predictions (and optionally predictive variances) for new data
#' using a model fitted by [fit_model_sim()].
#'
#' @param fit_obj Model object returned by [fit_model_sim()].
#' @param newdata Data frame of prediction locations.
#' @param return_type Either `"pred"` (default) or `"full"` (returns variance).
#'
#' @return If `return_type = "pred"`, a numeric vector of predictions.
#'   Otherwise, a list with elements:
#'   \describe{
#'     \item{pred}{Predictions}
#'     \item{pred_var}{Predictive variance}
#'   }
predict_model_sim <- function(fit_obj, newdata, return_type = c("pred", "full")) {

  return_type <- match.arg(return_type)

  pred_vars <- fit_obj$predictors %||%
    intersect(names(newdata), c("x1", "x2"))

  if (length(pred_vars) == 0) {
    stop("No predictor variables available.", call. = FALSE)
  }

  # --- RF ---
  if (fit_obj$type == "rf") {

    pred <- stats::predict(
      fit_obj$fit,
      data = newdata[, pred_vars, drop = FALSE]
    )$predictions

    pred_var <- rep(fit_obj$oob_mse, nrow(newdata))

    out <- list(pred = as.numeric(pred), pred_var = pred_var)
    return(if (return_type == "pred") out$pred else out)
  }

  # --- KED ---
  if (fit_obj$type == "ked") {

    trend_pred <- stats::predict(fit_obj$mean_model, newdata)

    sigma2_new <- pmax(
      stats::predict(fit_obj$var_model, newdata),
      fit_obj$var_floor
    )
    sigma_new <- sqrt(sigma2_new)

    train_sf <- sf::st_as_sf(fit_obj$krige_data %||% fit_obj$train_data, coords = c("x", "y"), crs = NA)
    new_sf   <- sf::st_as_sf(newdata, coords = c("x", "y"), crs = NA)

    if (!is_valid_variogram_model(fit_obj$variogram_model)) {
      stop("Invalid variogram model.", call. = FALSE)
    }

    # Retry a whole prediction batch rather than mixing covariance models.
    attempt <- function(vgm) {
      tryCatch(gstat::krige(e_star ~ 1, train_sf, new_sf,
                            model = vgm, nmax = Inf, debug.level = 0),
               error = function(e) NULL)
    }
    valid <- function(kr) {
      !is.null(kr) && length(kr$var1.pred) == nrow(newdata) &&
        length(kr$var1.var) == nrow(newdata) &&
        all(is.finite(kr$var1.pred)) && all(is.finite(kr$var1.var)) &&
        all(kr$var1.var >= -1e-8)
    }
    kr <- attempt(fit_obj$variogram_model)
    fallback <- !valid(kr)
    if (fallback) {
      if (is.null(fit_obj$fallback_variogram)) stop("Missing fallback variogram.")
      kr <- attempt(fit_obj$fallback_variogram)
    }
    if (!valid(kr)) stop("RK predictions or variances invalid after fallback.")
    out <- list(
      pred = trend_pred + sigma_new * kr$var1.pred,
      pred_var = sigma2_new * pmax(kr$var1.var, 0),
      fallback_used = fallback
    )
    if (any(!is.finite(out$pred)) || any(!is.finite(out$pred_var)))
      stop("Non-finite transformed RK predictions or variances.")

    return(if (return_type == "pred") out$pred else out)
  }

  stop("Unknown model type.", call. = FALSE)
}


#' Compute deployment risk on a prediction grid
#'
#' Evaluates predictive performance of a fitted model on a deployment grid,
#' including pointwise errors, aggregate performance metrics, and optionally
#' model-based risk derived from predictive variances.
#'
#' @param fit_obj Model object returned by [fit_model_sim()].
#' @param grid_dat Data frame representing deployment locations.
#' @param response Optional response variable name.
#'
#' @return A list containing predictions, errors, and performance summaries.
compute_deployment_risk <- function(fit_obj, grid_dat, response = NULL) {

  response <- response %||%
    fit_obj$response %||%
    if ("z" %in% names(grid_dat)) "z" else
      if ("outcome" %in% names(grid_dat)) "outcome" else
        stop("Could not infer response column.", call. = FALSE)

  pred_obj <- predict_model_sim(fit_obj, grid_dat, return_type = "full")

  pe <- compute_pointwise_errors(
    obs = grid_dat[[response]],
    pred = pred_obj$pred
  )

  perf <- summarize_prediction_performance(
    obs = grid_dat[[response]],
    pred = pred_obj$pred
  )

  model_based <- NULL
  if (!is.null(pred_obj$pred_var)) {
    model_based <- compute_model_based_risk_from_var(pred_var = pred_obj$pred_var)
  }

  list(
    predictions = pred_obj$pred,
    prediction_variance = pred_obj$pred_var,
    pointwise = pe,
    performance = perf,
    model_based = model_based,
    deployment_risk = unname(perf["mse"]),
    fallback_used = pred_obj$fallback_used
  )
}
