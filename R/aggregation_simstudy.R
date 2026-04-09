
extract_meta_row <- function(res, file) {
  m <- res$meta

  beta1 <- NA_real_
  beta2 <- NA_real_
  if (!is.null(m$beta)) {
    beta1 <- unname(m$beta["beta1"])
    beta2 <- unname(m$beta["beta2"])
  }

  data.frame(
    file = basename(file),
    simulation_id = tools::file_path_sans_ext(basename(file)),
    model = m$model %||% NA_character_,
    replicate = m$replicate %||% NA_integer_,
    sampling_design = m$sampling_design %||% NA_character_,
    trend_scenario = m$trend_scenario %||% NA_character_,
    beta1 = beta1,
    beta2 = beta2,
    eps_range = m$eps_range %||% NA_real_,
    eps_sigma2 = m$eps_sigma2 %||% NA_real_,
    heteroskedastic_eps = m$heteroskedastic_eps %||% NA,
    eps_var_ratio = m$eps_var_ratio %||% NA_real_,
    x2_range = m$x2_range %||% NA_real_,
    n = m$n %||% NA_integer_,
    grid_n_side = m$grid_n_side %||% NA_integer_,
    stringsAsFactors = FALSE
  )
}

extract_distance_table <- function(res, file) {
  meta_row <- extract_meta_row(res, file)

  if (is.null(res$distance_discrepancy_table)) {
    return(NULL)
  }

  dd <- res$distance_discrepancy_table
  rownames(dd) <- NULL

  cbind(
    meta_row[rep(1, nrow(dd)), , drop = FALSE],
    dd,
    stringsAsFactors = FALSE
  )
}

extract_estimator_rows <- function(res, file) {
  meta_row <- extract_meta_row(res, file)

  if (is.null(res$deployment) || is.null(res$deployment$performance)) {
    return(NULL)
  }

  true_rmse <- unname(res$deployment$performance["rmse"])
  true_mse  <- unname(res$deployment$performance["mse"])
  true_mae  <- unname(res$deployment$performance["mae"])

  rows <- list()

  add_row <- function(estimator, metrics, design_group, source = "cv") {
    if (is.null(metrics)) return(NULL)

    rmse_hat <- unname(metrics["rmse"])
    mse_hat  <- unname(metrics["mse"])
    mae_hat  <- unname(metrics["mae"])
    bias_hat <- unname(metrics["bias"])

    rows[[length(rows) + 1L]] <<- data.frame(
      estimator = estimator,
      design_group = design_group,
      source = source,
      rmse_hat = rmse_hat,
      mse_hat = mse_hat,
      mae_hat = mae_hat,
      bias_hat = bias_hat,
      true_rmse = true_rmse,
      true_mse = true_mse,
      true_mae = true_mae,
      rmse_error = rmse_hat - true_rmse,
      mse_error = mse_hat - true_mse,
      mae_error = mae_hat - true_mae,
      stringsAsFactors = FALSE
    )
  }

  add_estimator_block <- function(est_list, prefix, design_group) {
    if (is.null(est_list)) return(NULL)

    for (nm in names(est_list)) {
      add_row(
        estimator = paste0(prefix, "_", nm),
        metrics = est_list[[nm]],
        design_group = design_group,
        source = "cv"
      )
    }
  }

  # ----------------------------------------------------------
  # model-based uncertainty
  # ----------------------------------------------------------
  if (!is.null(res$deployment$model_based)) {
    add_row(
      estimator = "model_based",
      metrics = res$deployment$model_based,
      design_group = "model_based",
      source = "model_based"
    )
  }

  # ----------------------------------------------------------
  # LOOCV
  # ----------------------------------------------------------
  if (!is.null(res$loocv) && !is.null(res$loocv$estimators$unweighted)) {
    add_row(
      estimator = "loocv",
      metrics = res$loocv$estimators$unweighted,
      design_group = "loocv",
      source = "cv"
    )
  }

  # ----------------------------------------------------------
  # random CV
  # ----------------------------------------------------------
  if (!is.null(res$cv_random) && !is.null(res$cv_random$estimators)) {
    add_estimator_block(
      est_list = res$cv_random$estimators,
      prefix = "random",
      design_group = "random_cv"
    )
  }

  # ----------------------------------------------------------
  # spatial CV
  # ----------------------------------------------------------
  if (!is.null(res$cv_spatial) && !is.null(res$cv_spatial$estimators)) {
    add_estimator_block(
      est_list = res$cv_spatial$estimators,
      prefix = "spatial",
      design_group = "spatial_cv"
    )
  }

  # ----------------------------------------------------------
  # buffered LOO
  # ----------------------------------------------------------
  if (!is.null(res$buffered_loo) && !is.null(res$buffered_loo$results$estimators)) {
    add_estimator_block(
      est_list = res$buffered_loo$results$estimators,
      prefix = "buffered",
      design_group = "buffered_loo"
    )
  }

  # ----------------------------------------------------------
  # geographical kNNDM
  # ----------------------------------------------------------
  if (!is.null(res$cv_knndm_geo) && !is.null(res$cv_knndm_geo$estimators)) {
    add_estimator_block(
      est_list = res$cv_knndm_geo$estimators,
      prefix = "knndm_geo",
      design_group = "knndm_geo"
    )
  }

  # ----------------------------------------------------------
  # feature-space kNNDM
  # ----------------------------------------------------------
  if (!is.null(res$cv_knndm_feature) && !is.null(res$cv_knndm_feature$estimators)) {
    add_estimator_block(
      est_list = res$cv_knndm_feature$estimators,
      prefix = "knndm_feature",
      design_group = "knndm_feature"
    )
  }

  # ----------------------------------------------------------
  # extended feature-space kNNDM
  # ----------------------------------------------------------
  if (!is.null(res$cv_knndm_feature_extended) &&
      !is.null(res$cv_knndm_feature_extended$estimators)) {
    add_estimator_block(
      est_list = res$cv_knndm_feature_extended$estimators,
      prefix = "knndm_feature_extended",
      design_group = "knndm_feature_extended"
    )
  }

  if (length(rows) == 0) {
    return(NULL)
  }

  est_df <- do.call(rbind, rows)
  rownames(est_df) <- NULL

  # ----------------------------------------------------------
  # join distance discrepancy by design group
  # ----------------------------------------------------------
  if (!is.null(res$distance_discrepancy_table)) {
    dd <- res$distance_discrepancy_table
    names(dd)[names(dd) == "estimator"] <- "design_group"

    keep_cols <- c(
      "design_group",
      "mean_est", "mean_grid",
      "mean_ratio_grid_over_est",
      "median_est", "median_grid",
      "median_ratio_grid_over_est",
      "w1", "w1_over_mean_grid",
      "frac_grid_above_max_est"
    )
    keep_cols <- intersect(keep_cols, names(dd))
    dd <- dd[, keep_cols, drop = FALSE]

    est_df <- merge(est_df, dd, by = "design_group", all.x = TRUE, sort = FALSE)
  }

  cbind(
    meta_row[rep(1, nrow(est_df)), , drop = FALSE],
    est_df,
    stringsAsFactors = FALSE
  )
}

extract_case_collapsed_weight_diagnostics <- function(res) {
  rows <- list()
  kk <- 0L

  add_rows_from_block <- function(loss_df, weight_block, prefix) {
    if (is.null(loss_df) || is.null(weight_block)) return(NULL)

    for (nm in names(weight_block)) {
      ww <- weight_block[[nm]]
      wvec <- ww$weights %||% NULL
      if (is.null(wvec)) next

      w_case <- collapse_to_case_weights(loss_df, wvec)
      diag_row <- summarize_case_weight_vector(w_case)

      kk <<- kk + 1L
      rows[[kk]] <<- cbind(
        data.frame(
          estimator = paste0(prefix, "_", nm),
          balancing_vars = paste(ww$balancing_vars %||% character(0), collapse = ","),
          stringsAsFactors = FALSE
        ),
        diag_row,
        stringsAsFactors = FALSE
      )
    }
  }

  # random CV
  if (!is.null(res$cv_random) &&
      !is.null(res$cv_random$losses) &&
      !is.null(res$cv_random$weights)) {
    add_rows_from_block(
      loss_df = res$cv_random$losses,
      weight_block = res$cv_random$weights,
      prefix = "random"
    )
  }

  # spatial CV
  if (!is.null(res$cv_spatial) &&
      !is.null(res$cv_spatial$losses) &&
      !is.null(res$cv_spatial$weights)) {
    add_rows_from_block(
      loss_df = res$cv_spatial$losses,
      weight_block = res$cv_spatial$weights,
      prefix = "spatial"
    )
  }

  # buffered LOO
  if (!is.null(res$buffered_loo) &&
      !is.null(res$buffered_loo$results) &&
      !is.null(res$buffered_loo$results$losses) &&
      !is.null(res$buffered_loo$results$weights)) {
    add_rows_from_block(
      loss_df = res$buffered_loo$results$losses,
      weight_block = res$buffered_loo$results$weights,
      prefix = "buffered"
    )
  }

  # geographical kNNDM
  if (!is.null(res$cv_knndm_geo) &&
      !is.null(res$cv_knndm_geo$losses) &&
      !is.null(res$cv_knndm_geo$weights)) {
    add_rows_from_block(
      loss_df = res$cv_knndm_geo$losses,
      weight_block = res$cv_knndm_geo$weights,
      prefix = "knndm_geo"
    )
  }

  # feature-space kNNDM
  if (!is.null(res$cv_knndm_feature) &&
      !is.null(res$cv_knndm_feature$losses) &&
      !is.null(res$cv_knndm_feature$weights)) {
    add_rows_from_block(
      loss_df = res$cv_knndm_feature$losses,
      weight_block = res$cv_knndm_feature$weights,
      prefix = "knndm_feature"
    )
  }

  out <- dplyr::bind_rows(rows)
  if (!nrow(out)) {
    stop("No case-collapsed weight diagnostics could be extracted.", call. = FALSE)
  }

  out
}

extract_weight_blocks <- function(res) {
  blocks <- list()

  add_block <- function(name, losses, weights) {
    if (is.null(losses) || is.null(weights)) return(NULL)
    blocks[[name]] <<- list(losses = losses, weights = weights)
  }

  if (!is.null(res$cv_random) &&
      !is.null(res$cv_random$losses) &&
      !is.null(res$cv_random$weights)) {
    add_block("random", res$cv_random$losses, res$cv_random$weights)
  }

  if (!is.null(res$cv_spatial) &&
      !is.null(res$cv_spatial$losses) &&
      !is.null(res$cv_spatial$weights)) {
    add_block("spatial", res$cv_spatial$losses, res$cv_spatial$weights)
  }

  if (!is.null(res$buffered_loo) &&
      !is.null(res$buffered_loo$results) &&
      !is.null(res$buffered_loo$results$losses) &&
      !is.null(res$buffered_loo$results$weights)) {
    add_block("buffered", res$buffered_loo$results$losses, res$buffered_loo$results$weights)
  }

  if (!is.null(res$cv_knndm_geo) &&
      !is.null(res$cv_knndm_geo$losses) &&
      !is.null(res$cv_knndm_geo$weights)) {
    add_block("knndm_geo", res$cv_knndm_geo$losses, res$cv_knndm_geo$weights)
  }

  if (!is.null(res$cv_knndm_feature) &&
      !is.null(res$cv_knndm_feature$losses) &&
      !is.null(res$cv_knndm_feature$weights)) {
    add_block("knndm_feature", res$cv_knndm_feature$losses, res$cv_knndm_feature$weights)
  }

  if (!is.null(res$cv_knndm_feature_extended) &&
      !is.null(res$cv_knndm_feature_extended$losses) &&
      !is.null(res$cv_knndm_feature_extended$weights)) {
    add_block("knndm_feature_extended", res$cv_knndm_feature_extended$losses, res$cv_knndm_feature_extended$weights)
  }

  blocks
}

extract_weight_rows <- function(res, file) {
  meta_row <- extract_meta_row(res, file)
  blocks <- extract_weight_blocks(res)

  rows <- list()

  add_weight_block <- function(weight_obj, estimator, design_group) {
    if (is.null(weight_obj) || is.null(weight_obj$weights)) return(NULL)

    diag_row <- summarize_weight_vector(weight_obj$weights)

    rows[[length(rows) + 1L]] <<- cbind(
      meta_row,
      data.frame(
        estimator = estimator,
        design_group = design_group,
        stringsAsFactors = FALSE
      ),
      diag_row,
      stringsAsFactors = FALSE
    )
  }

  for (design_name in names(blocks)) {
    weight_list <- blocks[[design_name]]$weights

    for (nm in names(weight_list)) {
      add_weight_block(
        weight_obj = weight_list[[nm]],
        estimator = paste0(design_name, "_", nm),
        design_group = design_name
      )
    }
  }

  if (length(rows) == 0) return(NULL)

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

extract_weight_row_rows <- function(res, file) {
  meta_row <- extract_meta_row(res, file)
  blocks <- extract_weight_blocks(res)

  rows <- list()

  for (design_name in names(blocks)) {
    loss_df <- blocks[[design_name]]$losses
    weight_list <- blocks[[design_name]]$weights

    case_id_col <- infer_case_id_col(loss_df)

    for (nm in names(weight_list)) {
      weight_obj <- weight_list[[nm]]
      if (is.null(weight_obj) || is.null(weight_obj$weights)) next

      row_tab <- make_weight_row_table(
        loss_df = loss_df,
        weights = weight_obj$weights,
        case_id_col = case_id_col
      )

      rows[[length(rows) + 1L]] <- cbind(
        meta_row[rep(1, nrow(row_tab)), , drop = FALSE],
        data.frame(
          estimator = paste0(design_name, "_", nm),
          design_group = design_name,
          stringsAsFactors = FALSE
        ),
        row_tab,
        stringsAsFactors = FALSE
      )
    }
  }

  bind_rows_fill(rows)
}

extract_case_weight_rows <- function(res, file) {
  meta_row <- extract_meta_row(res, file)
  blocks <- extract_weight_blocks(res)

  rows <- list()

  for (design_name in names(blocks)) {
    loss_df <- blocks[[design_name]]$losses
    weight_list <- blocks[[design_name]]$weights

    case_id_col <- infer_case_id_col(loss_df)

    for (nm in names(weight_list)) {
      weight_obj <- weight_list[[nm]]
      if (is.null(weight_obj) || is.null(weight_obj$weights)) next

      case_tab <- summarize_case_weights(
        loss_df = loss_df,
        weights = weight_obj$weights,
        case_id_col = case_id_col
      )

      rows[[length(rows) + 1L]] <- cbind(
        meta_row[rep(1, nrow(case_tab)), , drop = FALSE],
        data.frame(
          estimator = paste0(design_name, "_", nm),
          design_group = design_name,
          stringsAsFactors = FALSE
        ),
        case_tab,
        stringsAsFactors = FALSE
      )
    }
  }

  bind_rows_fill(rows)
}


