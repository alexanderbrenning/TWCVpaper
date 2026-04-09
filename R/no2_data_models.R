#' Prepare NO2 case study data
#'
#' Loads monitoring data and predictor rasters, computes derived predictors,
#' and extracts covariates to monitoring locations.
#'
#' @param sample_file Path to the monitoring dataset (sf-compatible).
#' @param grid_file Path to the raster stack of predictors.
#' @param response_col Name of the response variable column.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{sample_sf}{sf object of monitoring locations with predictors.}
#'     \item{grid_sf}{sf object of prediction grid points.}
#'     \item{grid_raster}{SpatRaster with predictor layers.}
#'   }
prepare_no2_case_study <- function(
    sample_file = "no2_2018.gpkg",
    grid_file = "grids.tif",
    response_col = "annual_mean") {

  d <- sf::st_read(sample_file, quiet = TRUE)
  grids <- terra::rast(grid_file)

  # Topographic indices
  grids$TRI <- terra::focal(
    grids$elevation,
    w = 3,
    fun = function(x) mean(abs(x[5] - x[-5]), na.rm = TRUE)
  )

  grids$TPI <- terra::focal(
    grids$elevation,
    w = 3,
    fun = function(x) x[5] - mean(x[-5], na.rm = TRUE)
  )

  # Weighted 3x3 local population density
  w_pop <- matrix(c(
    1, 2, 1,
    2, 4, 2,
    1, 2, 1
  ), nrow = 3, byrow = TRUE) / 16

  grids$pop_dens_local <- terra::focal(
    grids$population,
    w = w_pop,
    fun = sum,
    na.policy = "omit",
    fillvalue = NA
  )

  # Limit extreme values
  grids$TRI[grids$TRI > 100] <- 100
  grids$TPI[grids$TPI > 100] <- 100
  grids$TPI[grids$TPI < -100] <- -100

  # Distance to coast
  grids$distcoast <- terra::distance(
    terra::classify(
      grids$corine,
      data.frame(ids = c(42, 43, 44), marine = c(1, 1, 1)),
      others = NA
    )
  )

  # Extract to monitoring sites
  d$TRI <- terra::extract(grids$TRI, d)$TRI
  d$TPI <- terra::extract(grids$TPI, d)$TPI
  d$pop_dens_local <- terra::extract(grids$pop_dens_local, d)$pop_dens_local
  d$distcoast <- terra::extract(grids$distcoast, d)$distcoast

  # Convert grid to point sf
  grids_sf <- sf::st_as_sf(terra::as.points(grids))

  # Keep only required columns
  sample_keep <- c(response_col, "elevation", "distcoast", "pop_dens_local", "TRI", "TPI")
  grid_keep   <- c("elevation", "distcoast", "pop_dens_local", "TRI", "TPI")

  d <- d[, c(sample_keep, attr(d, "sf_column")), drop = FALSE]
  grids_sf <- grids_sf[, c(grid_keep, attr(grids_sf, "sf_column")), drop = FALSE]

  names(d)[names(d) == response_col] <- "z"

  d <- stats::na.omit(d)
  grids_sf <- stats::na.omit(grids_sf)

  list(
    sample_sf = d,
    grid_sf = grids_sf,
    grid_raster = grids
  )
}


#' Convert sf objects to model-ready data frames
#'
#' Extracts coordinates and predictor variables from sf objects and returns
#' plain data frames suitable for modeling.
#'
#' @param sample_sf sf object with response and predictors.
#' @param grid_sf sf object with predictors.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{sample}{Data frame with coordinates and response.}
#'     \item{grid}{Data frame with coordinates and predictors.}
#'   }
prepare_no2_model_data <- function(sample_sf, grid_sf) {
  sample_coords <- sf::st_coordinates(sample_sf)
  grid_coords   <- sf::st_coordinates(grid_sf)

  sample_dat <- cbind(
    data.frame(id = seq_len(nrow(sample_sf))),
    sf::st_drop_geometry(sample_sf),
    x = sample_coords[, 1],
    y = sample_coords[, 2]
  )

  grid_dat <- cbind(
    data.frame(id = seq_len(nrow(grid_sf))),
    sf::st_drop_geometry(grid_sf),
    x = grid_coords[, 1],
    y = grid_coords[, 2]
  )

  list(
    sample = sample_dat,
    grid = grid_dat
  )
}



#' Compute empirical variogram for NO2 residuals
#'
#' Wrapper around \code{gstat::variogram()} with default settings for the NO2
#' case study.
#'
#' @param formula Variogram formula.
#' @param train_sf Training data as sf object.
#' @param width Bin width.
#' @param cutoff Maximum lag distance.
#' @param cressie Logical; use Cressie-Hawkins estimator.
#'
#' @return Empirical variogram object.
make_empirical_variogram_no2 <- function(formula,
                                         train_sf,
                                         width = 10000,
                                         cutoff = 200000,
                                         cressie = TRUE) {
  gstat::variogram(
    formula,
    data = train_sf,
    width = width,
    cutoff = cutoff,
    cressie = cressie
  )
}


#' Infer initial variogram range
#'
#' Determines a reasonable initial range parameter based on the empirical
#' variogram.
#'
#' @param v_emp Empirical variogram.
#' @param init_range Optional user-provided range.
#' @param fallback Fallback value if inference fails.
#'
#' @return Numeric range parameter.
infer_range_init_no2 <- function(v_emp,
                                 init_range = NULL,
                                 fallback = 40000) {
  if (!is.null(init_range) && is.finite(init_range) && init_range > 0) {
    return(init_range)
  }

  max_dist <- suppressWarnings(max(v_emp$dist, na.rm = TRUE))
  if (is.finite(max_dist) && max_dist > 0) {
    return(0.3 * max_dist)
  }

  fallback
}


#' Fit variogram with robust fallback strategy
#'
#' Attempts to fit multiple candidate variogram models and returns the first
#' valid result. Falls back to an initial model if fitting fails.
#'
#' @param v_emp Empirical variogram.
#' @param sill_init Initial sill.
#' @param range_init Initial range.
#' @param nugget_frac Fraction of sill assigned to nugget.
#' @param fit.method Fitting method passed to \code{gstat::fit.variogram()}.
#' @param verbose Verbosity level.
#'
#' @return A list containing fitted and initial variogram models and metadata.
fit_variogram_safe_no2 <- function(v_emp,
                                   sill_init,
                                   range_init,
                                   nugget_frac = 0.2,
                                   fit.method = 2,
                                   verbose = 0) {
  sill_init <- as.numeric(sill_init)[1]
  range_init <- as.numeric(range_init)[1]

  if (!is.finite(sill_init) || sill_init <= 0) sill_init <- 1
  if (!is.finite(range_init) || range_init <= 0) range_init <- 1

  nugget_init <- nugget_frac * sill_init
  psill_init  <- (1 - nugget_frac) * sill_init

  init_models <- list(
    exp1 = gstat::vgm(psill = psill_init, model = "Exp", range = range_init,       nugget = nugget_init),
    sph1 = gstat::vgm(psill = psill_init, model = "Sph", range = range_init,       nugget = nugget_init),
    # gau1 = gstat::vgm(psill = psill_init, model = "Gau", range = range_init,       nugget = nugget_init),
    exp2 = gstat::vgm(psill = psill_init, model = "Exp", range = 0.5 * range_init, nugget = nugget_init),
    sph2 = gstat::vgm(psill = psill_init, model = "Sph", range = 1.5 * range_init, nugget = nugget_init)
  )

  fit_one <- function(v_emp, model_init, fit.method = 2) {
    out <- tryCatch(
      gstat::fit.variogram(v_emp, model = model_init, fit.method = fit.method),
      error = function(e) NULL,
      warning = function(w) {
        suppressWarnings(
          tryCatch(
            gstat::fit.variogram(v_emp, model = model_init, fit.method = fit.method),
            error = function(e) NULL
          )
        )
      }
    )

    if (!is_valid_variogram_model(out)) return(NULL)
    out
  }

  for (nm in names(init_models)) {
    fit_try <- fit_one(v_emp, init_models[[nm]], fit.method = fit.method)
    if (!is.null(fit_try)) {
      if (verbose >= 2) message("Variogram fit succeeded with start model: ", nm)
      return(list(
        variogram_fit = fit_try,
        variogram_init = init_models[[nm]],
        fit_status = "fitted",
        fit_start_model = nm
      ))
    }
  }

  if (verbose >= 1) {
    message("Variogram fitting failed; using initial exponential model as fallback.")
  }

  list(
    variogram_fit = init_models$exp1,
    variogram_init = init_models$exp1,
    fit_status = "fallback_init_model",
    fit_start_model = "exp1"
  )
}


#' Fit random forest model for NO2
#'
#' @param train_dat Training data frame.
#' @param num_trees Number of trees.
#' @param min_node_size Minimum node size.
#' @param num_threads Number of threads.
#' @param seed Optional random seed.
#'
#' @return List representing the fitted model.
fit_rf_no2 <- function(train_dat,
                       num_trees = 500,
                       min_node_size = 5,
                       num_threads = 1,
                       seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  rf_fit <- ranger::ranger(
    formula = z ~ elevation + distcoast + pop_dens_local + TRI + TPI,
    data = train_dat[, c("z", "elevation", "distcoast", "pop_dens_local", "TRI", "TPI")],
    num.trees = num_trees,
    min.node.size = min_node_size,
    num.threads = num_threads
  )

  list(
    type = "rf",
    fit = rf_fit,
    train_data = train_dat,
    oob_mse = as.numeric(rf_fit$prediction.error)
  )
}

#' Fit homoskedastic kriging with external drift (KED)
#'
#' Fits a linear trend model and a variogram for residuals, followed by
#' kriging with external drift.
#'
#' @param train_dat Training data frame.
#' @param width Variogram bin width.
#' @param cutoff Maximum lag distance.
#' @param init_range Initial range parameter.
#' @param nugget_frac Nugget fraction.
#' @param fit.method Variogram fitting method.
#' @param verbose Verbosity level.
#'
#' @return List representing the fitted KED model.
fit_ked_no2 <- function(train_dat,
                        width = 10000,
                        cutoff = 200000,
                        init_range = 40000,
                        nugget_frac = 0.2,
                        fit.method = 2,
                        verbose = 0) {
  stopifnot(all(c("x", "y", "z", "elevation", "distcoast", "pop_dens_local", "TRI", "TPI") %in% names(train_dat)))

  train_sf <- sf::st_as_sf(train_dat, coords = c("x", "y"), crs = NA)

  fo <- z ~ elevation + distcoast + pop_dens_local + TRI + TPI

  fit_lm <- stats::lm(fo, data = train_dat)
  resid_lm <- stats::residuals(fit_lm)
  train_sf$resid_lm <- resid_lm

  emp_svgm <- make_empirical_variogram_no2(
    formula = resid_lm ~ 1,
    train_sf = train_sf,
    width = width,
    cutoff = cutoff,
    cressie = TRUE
  )

  resid_var <- stats::var(resid_lm, na.rm = TRUE)
  if (!is.finite(resid_var) || resid_var <= 0) resid_var <- 1

  range_init <- infer_range_init_no2(
    v_emp = emp_svgm,
    init_range = init_range,
    fallback = 40000
  )

  vfit <- fit_variogram_safe_no2(
    v_emp = emp_svgm,
    sill_init = resid_var,
    range_init = range_init,
    nugget_frac = nugget_frac,
    fit.method = fit.method,
    verbose = verbose
  )

  list(
    type = "ked",
    formula = fo,
    lm_fit = fit_lm,
    variogram_emp = emp_svgm,
    variogram_fit = vfit$variogram_fit,
    variogram_init = vfit$variogram_init,
    variogram_fit_status = vfit$fit_status,
    variogram_fit_start_model = vfit$fit_start_model,
    train_sf = train_sf,
    train_data = train_dat
  )
}



#' Fit heteroskedastic KED with population-dependent variance
#'
#' Extends KED by modeling residual variance as a function of population density
#' and performing kriging on standardized residuals.
#'
#' @param train_dat Training data frame.
#' @param width Variogram bin width.
#' @param cutoff Maximum lag distance.
#' @param init_range Initial range parameter.
#' @param var_floor_frac Minimum variance fraction.
#' @param eps Stabilization constant.
#' @param nugget_frac Nugget fraction.
#' @param fit.method Variogram fitting method.
#' @param verbose Verbosity level.
#'
#' @return List representing the fitted heteroskedastic KED model.
fit_ked_het_pop_no2 <- function(train_dat,
                                width = 10000,
                                cutoff = 200000,
                                init_range = 40000,
                                var_floor_frac = 0.05,
                                eps = 1e-6,
                                nugget_frac = 0.2,
                                fit.method = 2,
                                verbose = 0) {
  stopifnot(all(c("x", "y", "z", "elevation", "distcoast", "pop_dens_local", "TRI", "TPI") %in% names(train_dat)))

  fo <- z ~ elevation + distcoast + pop_dens_local + TRI + TPI

  # Mean model
  fit_lm <- stats::lm(fo, data = train_dat)
  resid <- stats::residuals(fit_lm)

  # Variance model on log-squared residuals
  var_dat <- train_dat
  var_dat$resid_sq_log <- log(resid^2 + eps)

  var_fit <- stats::lm(resid_sq_log ~ pop_dens_local, data = var_dat)

  log_sigma2_hat_train <- as.numeric(stats::predict(var_fit, newdata = train_dat))
  sigma2_hat_train <- exp(log_sigma2_hat_train)

  z_var <- stats::var(train_dat$z, na.rm = TRUE)
  if (!is.finite(z_var) || z_var <= 0) z_var <- 1

  var_floor <- var_floor_frac * z_var
  sigma2_hat_train <- pmax(sigma2_hat_train, var_floor)
  sigma_hat_train <- sqrt(sigma2_hat_train)

  # Standardized residuals
  train_dat2 <- train_dat
  train_dat2$resid <- resid
  train_dat2$sigma2_hat <- sigma2_hat_train
  train_dat2$e_star <- resid / sigma_hat_train

  train_sf <- sf::st_as_sf(train_dat2, coords = c("x", "y"), crs = NA)

  # Variogram of standardized residuals
  emp_svgm <- make_empirical_variogram_no2(
    formula = e_star ~ 1,
    train_sf = train_sf,
    width = width,
    cutoff = cutoff,
    cressie = TRUE
  )

  e_star_var <- stats::var(train_dat2$e_star, na.rm = TRUE)
  if (!is.finite(e_star_var) || e_star_var <= 0) e_star_var <- 1

  range_init <- infer_range_init_no2(
    v_emp = emp_svgm,
    init_range = init_range,
    fallback = 40000
  )

  vfit <- fit_variogram_safe_no2(
    v_emp = emp_svgm,
    sill_init = e_star_var,
    range_init = range_init,
    nugget_frac = nugget_frac,
    fit.method = fit.method,
    verbose = verbose
  )

  list(
    type = "ked_het_pop",
    formula = fo,
    lm_fit = fit_lm,
    var_fit = var_fit,
    var_floor = var_floor,
    variogram_emp = emp_svgm,
    variogram_fit = vfit$variogram_fit,
    variogram_init = vfit$variogram_init,
    variogram_fit_status = vfit$fit_status,
    variogram_fit_start_model = vfit$fit_start_model,
    train_sf = train_sf,
    train_data = train_dat2
  )
}


#' Fit NO2 prediction model
#'
#' Dispatches to one of the implemented NO2-specific model types.
#'
#' @param train_dat Training data frame.
#' @param model Model type ("rf", "ked", "ked_het_pop").
#' @param ... Additional arguments passed to the model-specific fitting function.
#'
#' @return Fitted model object.
fit_model_no2 <- function(train_dat,
                          model = c("rf", "ked", "ked_het_pop"),
                          ...) {
  model <- match.arg(model)

  if (model == "rf") {
    return(fit_rf_no2(train_dat, ...))
  }
  if (model == "ked") {
    return(fit_ked_no2(train_dat, ...))
  }
  if (model == "ked_het_pop") {
    return(fit_ked_het_pop_no2(train_dat, ...))
  }

  stop("Unknown model type.")
}



#' Predict with NO2 model
#'
#' Generates predictions and optionally prediction variances for new data.
#'
#' @param fit_obj Fitted model object.
#' @param newdata New data frame.
#' @param return_type Either `"pred"` or `"full"`.
#'
#' @return Either numeric predictions or a list with predictions and variances.
predict_no2_model <- function(fit_obj, newdata, return_type = c("pred", "full")) {
  return_type <- match.arg(return_type)

  if (fit_obj$type == "rf") {
    pred <- stats::predict(
      fit_obj$fit,
      data = newdata[, c("elevation", "distcoast", "pop_dens_local", "TRI", "TPI")]
    )$predictions

    pred <- as.numeric(pred)
    pred_var <- rep(fit_obj$oob_mse, nrow(newdata))

    out <- list(
      pred = pred,
      pred_var = pred_var
    )

    if (return_type == "pred") return(out$pred)
    return(out)
  }

  if (fit_obj$type == "ked") {
    if (!is_valid_variogram_model(fit_obj$variogram_fit)) {
      stop("Invalid variogram model stored in fit_obj$variogram_fit.")
    }

    new_sf <- sf::st_as_sf(newdata, coords = c("x", "y"), crs = sf::st_crs(fit_obj$train_sf))

    kr <- gstat::krige(
      fit_obj$formula,
      locations = fit_obj$train_sf,
      newdata = new_sf,
      model = fit_obj$variogram_fit,
      nmax = Inf,
      debug.level = 0
    )

    out <- list(
      pred = as.numeric(kr$var1.pred),
      pred_var = as.numeric(kr$var1.var)
    )

    if (return_type == "pred") return(out$pred)
    return(out)
  }

  if (fit_obj$type == "ked_het_pop") {
    if (!is_valid_variogram_model(fit_obj$variogram_fit)) {
      stop("Invalid variogram model stored in fit_obj$variogram_fit.")
    }

    trend_pred <- as.numeric(stats::predict(fit_obj$lm_fit, newdata = newdata))

    log_sigma2_new <- as.numeric(stats::predict(fit_obj$var_fit, newdata = newdata))
    sigma2_new <- pmax(exp(log_sigma2_new), fit_obj$var_floor)
    sigma_new <- sqrt(sigma2_new)

    new_sf <- sf::st_as_sf(newdata, coords = c("x", "y"), crs = sf::st_crs(fit_obj$train_sf))

    kr <- gstat::krige(
      e_star ~ 1,
      locations = fit_obj$train_sf,
      newdata = new_sf,
      model = fit_obj$variogram_fit,
      nmax = Inf,
      debug.level = 0
    )

    pred_star <- as.numeric(kr$var1.pred)
    pred_var_star <- as.numeric(kr$var1.var)

    out <- list(
      pred = trend_pred + sigma_new * pred_star,
      pred_var = sigma2_new * pred_var_star
    )

    if (return_type == "pred") return(out$pred)
    return(out)
  }

  stop("Unknown model type.")
}



#' Compute model-based risk from prediction variance
#'
#' Derives summary risk measures assuming unbiased predictions.
#'
#' @param pred_var Vector of prediction variances.
#'
#' @return Named numeric vector with bias, MSE, RMSE, and MAE.
compute_model_based_risk_from_var <- function(pred_var) {
  mse  <- mean(pred_var, na.rm = TRUE)
  rmse <- sqrt(mse)
  mae  <- mean(sqrt(pred_var), na.rm = TRUE) * sqrt(2 / pi)

  c(
    bias = 0,
    mse  = mse,
    rmse = rmse,
    mae  = mae
  )
}


#' Compute grid predictions and model-based risk
#'
#' Applies a fitted NO2 model to grid data and optionally computes model-based
#' performance summaries.
#'
#' @param fit_obj Fitted model object.
#' @param grid_dat Grid data frame.
#'
#' @return List with predictions, prediction variance, and model-based metrics.
compute_no2_grid_predictions <- function(fit_obj, grid_dat) {
  pred_obj <- predict_no2_model(fit_obj, grid_dat, return_type = "full")

  model_based <- NULL
  if (!is.null(pred_obj$pred_var)) {
    model_based <- compute_model_based_risk_from_var(pred_obj$pred_var)
  }

  list(
    predictions = pred_obj$pred,
    prediction_variance = pred_obj$pred_var,
    model_based = model_based
  )
}
