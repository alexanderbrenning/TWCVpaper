# ============================================================================
# TWCV: shrinkage sensitivity and marginal range coverage of validation tasks
# Run from the repository root. Reads saved RDS files; no fitting or raking.
# Existing result files and manuscript figures are never overwritten.
# Requires dplyr and ggplot2 (already used by the paper's plotting scripts).
# ============================================================================

local({
  # User settings -------------------------------------------------------------
  lambda_grid <- seq(0, 1, by = 0.05)
  reference_lambda <- 0.2
  include_alternative_twcv_specs <- TRUE  # tables; figures use principal specs
  allow_compact_mse_reconstruction <- FALSE # require direct losses for the fresh VS run
  output_dir <- "validation_audit/shrinkage_coverage"
  margin_file <- "validation_audit/no2_calibration_margins.csv"
  verbose <- TRUE
  dpi <- 300

  stopifnot(all(is.finite(lambda_grid)), all(lambda_grid >= 0 & lambda_grid <= 1),
            length(reference_lambda) == 1L, is.finite(reference_lambda),
            reference_lambda >= 0, reference_lambda <= 1)
  lambda_grid <- sort(unique(c(0, lambda_grid, reference_lambda, 1)))
  for (p in c("dplyr", "ggplot2")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("Install the required package: ", p, call. = FALSE)
    }
  }
  suppressPackageStartupMessages(library(dplyr))
  suppressPackageStartupMessages(library(ggplot2))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  scheme_labels <- c(buffered_loo = "Target-buffered LOO", cv_random = "Random",
                     cv_spatial = "LOBO", cv_knndm_geo = "Spatial kNNDM",
                     cv_knndm_feature = "Feature kNNDM")
  scheme_colours <- c("Target-buffered LOO" = "#009E73", "Random" = "#0072B2",
                      "LOBO" = "#D55E00", "Spatial kNNDM" = "#E69F00",
                      "Feature kNNDM" = "#56B4E9")
  scheme_levels <- unname(scheme_labels)
  shrink_rows <- list()
  coverage_rows <- list()
  issues <- list()

  # Small helpers -------------------------------------------------------------
  scalar_num <- function(x) {
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x)) return(NA_real_)
    as.numeric(x)
  }
  scalar_chr <- function(x, default = "") {
    if (length(x) != 1L || is.na(x)) return(default)
    as.character(x)
  }
  first_num <- function(...) {
    x <- vapply(list(...), scalar_num, numeric(1))
    if (any(is.finite(x))) return(x[which(is.finite(x))[1L]])
    NA_real_
  }
  normalize <- function(w) {
    if (!is.numeric(w) || !length(w) || any(!is.finite(w)) ||
        any(w < 0) || sum(w) <= 0) return(NULL)
    as.numeric(w / sum(w))
  }
  almost_equal <- function(a, b, tol = 1e-7) {
    is.finite(a) && is.finite(b) && abs(a - b) <= tol * max(1, abs(a), abs(b))
  }
  mse_from <- function(x) {
    z <- scalar_num(x["mse"])
    if (!is.finite(z)) z <- scalar_num(x["rmse"])^2
    z
  }
  finite_mean <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }
  finite_sd <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) > 1L) stats::sd(x) else NA_real_
  }
  finite_quantile <- function(x, p) {
    x <- x[is.finite(x)]
    if (length(x)) unname(stats::quantile(x, p)) else NA_real_
  }
  finite_max <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) max(x) else NA_real_
  }
  write_csv <- function(x, file) {
    utils::write.csv(x, file.path(output_dir, file), row.names = FALSE, na = "")
  }
  principal_name <- function(study) {
    if (study == "virtual_species") "twcv_extended" else "twcv"
  }
  note_issue <- function(meta, scheme, estimator, issue) {
    issues[[length(issues) + 1L]] <<- cbind(
      meta, data.frame(scheme = scheme, estimator = estimator, issue = issue)
    )
  }
  case_ids <- function(losses) {
    if ("id" %in% names(losses)) return(losses$id)
    if ("test_id" %in% names(losses)) return(losses$test_id)
    NULL
  }

  # Recompute risk along the convex shrinkage path ----------------------------
  # Stored weights have mean one in the original implementation. Here they
  # are normalized to sum one; this is equivalent for both risk and ESS.
  # For complete losses, MSE(lambda) is linear in lambda, NOT RMSE(lambda).
  # With missing losses the original estimator renormalizes over finite losses;
  # both numerator and denominator must then be interpolated separately.
  direct_mse <- function(se, raw, lambda) {
    ok <- is.finite(se)
    if (!any(ok)) return(rep(NA_real_, length(lambda)))
    u <- rep(1 / length(raw), length(raw))
    a <- sum(raw[ok] * se[ok])
    b <- sum(u[ok] * se[ok])
    c <- sum(raw[ok])
    d <- sum(u[ok])
    den <- (1 - lambda) * c + lambda * d
    out <- ((1 - lambda) * a + lambda * b) / den
    out[!is.finite(out) | den <= 0] <- NA_real_
    out
  }

  shrink_block <- function(block, meta, scheme, est, n_original, true_rmse) {
    ww <- block$weights[[est]]
    raw <- normalize(ww$weights_raw)
    final <- normalize(ww$weights)
    old_lambda <- first_num(ww$shrink_lambda, block$twcv_specs[[est]]$shrink_lambda)
    if (is.null(raw) || is.null(final) || length(raw) != length(final) ||
        !is.finite(old_lambda) || old_lambda < 0 || old_lambda > 1) {
      note_issue(meta, scheme, est, "Missing/invalid raw weights, final weights or saved shrinkage")
      return(NULL)
    }
    n_task <- length(raw)
    uniform <- rep(1 / n_task, n_task)
    expected_final <- (1 - old_lambda) * raw + old_lambda * uniform
    # Compare on a relative (mean-one) scale to catch weight-alignment errors.
    if (max(abs(final - expected_final)) * n_task >
        1e-7 * max(1, n_task * max(final))) {
      note_issue(meta, scheme, est, "Stored final weights disagree with documented shrinkage")
      return(NULL)
    }

    saved_mse <- mse_from(block$estimators[[est]])
    saved_uniform_mse <- mse_from(block$estimators$unweighted)
    losses <- block$losses
    method <- "unavailable"
    mse <- rep(NA_real_, length(lambda_grid))
    n_finite_losses <- NA_integer_
    endpoint_check <- NA
    recovered_raw_mse <- NA_real_

    if (!is.null(losses)) {
      if (nrow(losses) != n_task || !"se" %in% names(losses) ||
          !is.numeric(losses$se)) {
        note_issue(meta, scheme, est, "Loss table does not align with stored weights")
      } else {
        n_finite_losses <- sum(is.finite(losses$se))
        if (any(losses$se[is.finite(losses$se)] < 0)) {
          note_issue(meta, scheme, est, "Negative squared loss in saved loss table")
        } else {
          check_old <- direct_mse(losses$se, raw, old_lambda)
          check_uniform <- direct_mse(losses$se, raw, 1)
          endpoint_check <- almost_equal(check_old, saved_mse) &&
            almost_equal(check_uniform, saved_uniform_mse)
          if (isTRUE(endpoint_check)) {
            mse <- direct_mse(losses$se, raw, lambda_grid)
            recovered_raw_mse <- direct_mse(losses$se, raw, 0)
            method <- "direct_losses"
          } else {
            if (!is.finite(saved_mse) || !is.finite(saved_uniform_mse)) {
              note_issue(meta, scheme, est, "Missing or non-finite saved MSE endpoint")
            } else {
              note_issue(meta, scheme, est, "Direct recomputation does not reproduce both saved MSE endpoints")
            }
          }
        }
      }
    } else if (allow_compact_mse_reconstruction && meta$study == "virtual_species") {
      # Compact VS files store MSE at old_lambda and at lambda=1. The raw MSE
      # follows algebraically IF all individual losses are finite (or the same
      # fraction of each weight distribution is lost to nonfinite responses).
      # No per-task loss count is retained: this condition is not verifiable.
      if (old_lambda < 1 && is.finite(saved_mse) && is.finite(saved_uniform_mse) &&
          saved_mse >= 0 && saved_uniform_mse >= 0) {
        recovered_raw_mse <- (saved_mse - old_lambda * saved_uniform_mse) /
          (1 - old_lambda)
        tolerance <- 1e-9 * max(1, saved_mse, saved_uniform_mse)
        if (recovered_raw_mse >= -tolerance) {
          recovered_raw_mse <- max(0, recovered_raw_mse)
          mse <- (1 - lambda_grid) * recovered_raw_mse + lambda_grid * saved_uniform_mse
          endpoint_check <- almost_equal((1 - old_lambda) * recovered_raw_mse +
                                          old_lambda * saved_uniform_mse, saved_mse)
          method <- "compact_mse_identity_assumed_finite"
        } else {
          note_issue(meta, scheme, est, "Compact MSE identity implies negative unshrunk MSE")
        }
      } else {
        note_issue(meta, scheme, est, "Compact MSE endpoints insufficient for reconstruction")
      }
    } else {
      note_issue(meta, scheme, est, "Individual squared losses not available")
    }

    # Case-collapsed ESS, using original sample size as denominator. The
    # uniform endpoint is task-uniform, NOT necessarily case-uniform.
    ids <- case_ids(losses)
    if (is.null(ids)) ids <- ww$unit_id
    ess <- rep(NA_real_, length(lambda_grid))
    n_cases <- NA_integer_
    if (length(ids) == n_task && !anyNA(ids)) {
      ids <- as.character(ids)
      by_case <- rowsum(cbind(raw = raw, uniform = uniform), ids, reorder = FALSE)
      n_cases <- nrow(by_case)
      if (is.finite(n_original) && n_original >= n_cases && n_original > 0) {
        ess <- vapply(lambda_grid, function(lam) {
          w <- (1 - lam) * by_case[, "raw"] + lam * by_case[, "uniform"]
          sum(w)^2 / sum(w^2)
        }, numeric(1))
      } else {
        note_issue(meta, scheme, est, "Original sample size absent or smaller than represented cases")
      }
    } else {
      note_issue(meta, scheme, est, "Missing/misaligned case identifiers; ESS not computed")
    }
    if (!is.finite(true_rmse) && meta$study != "no2") {
      note_issue(meta, scheme, est, "Deployment truth missing")
    }
    if (any(!is.finite(mse)) && method != "unavailable") {
      note_issue(meta, scheme, est, "Incomplete MSE curve (e.g. zero finite-loss weight mass)")
    }
    vars <- ww$balancing_vars
    if (is.null(vars)) vars <- block$twcv_specs[[est]]$balancing_vars
    rmse <- sqrt(mse)
    cbind(meta, data.frame(
      scheme = scheme, estimator = est,
      principal = est == principal_name(meta$study),
      balancing_vars = paste(sort(unique(vars)), collapse = ","),
      quantile_spacing = scalar_num(block$twcv_specs[[est]]$balance_by),
      saved_lambda = old_lambda,
      lambda = lambda_grid,
      n_original = n_original, n_cases = n_cases, n_tasks = n_task,
      n_finite_losses = n_finite_losses,
      mse_method = method, endpoint_check = endpoint_check,
      saved_mse = saved_mse, saved_uniform_mse = saved_uniform_mse,
      raw_mse = recovered_raw_mse,
      mse = mse, rmse = rmse, true_rmse = true_rmse,
      rmse_error = rmse - true_rmse,
      ess = ess, ess_fraction = ess / n_original,
      represented_case_fraction = n_cases / n_original,
      # These flags are constant over a replicate's lambda grid. Aggregation
      # uses complete curves so changing lambda cannot change replicate counts.
      complete_rmse_curve = all(is.finite(rmse)),
      complete_ess_curve = all(is.finite(ess))
    ))
  }

  # Marginal empirical range coverage ----------------------------------------
  # This is not a joint-support diagnostic. The union of marginal range
  # violations does not detect novel combinations within all marginal ranges.
  # Use actual realized task descriptors, not nominal buffer radii.
  range_block <- function(target, losses, meta, scheme, balancing_vars) {
    if (is.null(target) || is.null(losses) || !nrow(target) || !nrow(losses)) {
      return(NULL)
    }
    vars <- setdiff(names(target), "id")
    # The archived grid_tasks contains only id and task descriptors. Do not
    # silently discard a descriptor if it is absent in the validation table.
    vars <- vars[vapply(target[vars], is.numeric, logical(1))]
    if (!length(vars)) return(NULL)
    n_target <- nrow(target)
    below <- matrix(NA, n_target, length(vars), dimnames = list(NULL, vars))
    above <- below
    rows <- list()

    add_row <- function(name, low, high, n_val_finite, vmin, vmax, members) {
      ok <- !is.na(low) & !is.na(high)
      n_ok <- sum(ok)
      data.frame(
        descriptor = name, member_descriptors = paste(members, collapse = ","),
        n_target = n_target, n_target_evaluable = n_ok,
        n_validation = nrow(losses), n_validation_finite = n_val_finite,
        validation_min = vmin, validation_max = vmax,
        n_below = if (n_ok) sum(low[ok]) else NA_integer_,
        n_above = if (n_ok) sum(high[ok]) else NA_integer_,
        n_outside = if (n_ok) sum(low[ok] | high[ok]) else NA_integer_,
        fraction_below = if (n_ok) mean(low[ok]) else NA_real_,
        fraction_above = if (n_ok) mean(high[ok]) else NA_real_,
        fraction_outside = if (n_ok) mean(low[ok] | high[ok]) else NA_real_,
        target_unevaluable_fraction = 1 - n_ok / n_target
      )
    }
    for (v in vars) {
      vmin <- vmax <- NA_real_
      n_val_finite <- 0L
      if (v %in% names(losses) && is.numeric(losses[[v]])) {
        vv <- losses[[v]][is.finite(losses[[v]])]
        n_val_finite <- length(vv)
        if (n_val_finite) {
          vmin <- min(vv)
          vmax <- max(vv)
          ok <- is.finite(target[[v]])
          below[ok, v] <- target[[v]][ok] < vmin
          above[ok, v] <- target[[v]][ok] > vmax
        }
      }
      if (!n_val_finite) {
        note_issue(meta, scheme, "range", paste("No finite validation values for", v))
      }
      rows[[length(rows) + 1L]] <- add_row(v, below[, v], above[, v],
                                           n_val_finite, vmin, vmax, v)
    }
    add_union <- function(name, members) {
      if (!length(members) || !all(members %in% vars)) return(NULL)
      lo <- below[, members, drop = FALSE]
      hi <- above[, members, drop = FALSE]
      ok <- rowSums(is.na(lo) | is.na(hi)) == 0L
      any_lo <- any_hi <- rep(NA, n_target)
      any_lo[ok] <- rowSums(lo[ok, , drop = FALSE]) > 0L
      any_hi[ok] <- rowSums(hi[ok, , drop = FALSE]) > 0L
      # Lower and upper violations can occur together across descriptors.
      add_row(name, any_lo, any_hi, NA_integer_, NA_real_, NA_real_, members)
    }
    rows[[length(rows) + 1L]] <- add_union("Any descriptor", vars)
    if (length(balancing_vars) && !setequal(balancing_vars, vars)) {
      z <- add_union("Any balancing descriptor", balancing_vars)
      if (!is.null(z)) rows[[length(rows) + 1L]] <- z
    }
    cbind(meta, scheme = scheme, dplyr::bind_rows(rows))
  }

  # Read each result once and collect compact diagnostic rows -----------------
  process_result <- function(res, study, file, design = NULL, model = NULL,
                             sample_size_fallback = NA_real_) {
    m <- res$meta
    if (is.null(design)) design <- m$sampling_design
    if (is.null(design)) design <- m$sample_design
    if (is.null(model)) model <- m$model
    meta <- data.frame(
      study = study, file = basename(file),
      design = scalar_chr(design, if (study == "no2") "NO2" else "unknown"),
      model = scalar_chr(model, "unknown"),
      trend = scalar_chr(m$trend_scenario, "none"),
      residual_range = scalar_chr(m$eps_range, "none"),
      replicate = scalar_num(m$replicate), stringsAsFactors = FALSE
    )
    n_sample_tasks <- if (is.data.frame(res$tasks$sample_tasks)) {
      nrow(res$tasks$sample_tasks)
    } else {
      NA_real_
    }
    n_original <- first_num(m$n_sample, m$n, n_sample_tasks, sample_size_fallback)
    true_rmse <- if (study == "no2") NA_real_ else first_num(
      res$deployment$performance["rmse"], sqrt(mse_from(res$deployment$performance)),
      sqrt(scalar_num(res$deployment$deployment_risk))
    )
    target <- res$tasks$grid_tasks
    for (scheme in names(scheme_labels)) {
      block <- res[[scheme]]
      if (is.null(block)) {
        note_issue(meta, scheme, "all", "Task-generator block not retained")
        next
      }
      if (!is.null(block$results)) block <- block$results
      principal <- principal_name(study)
      available <- as.character(names(block$weights))
      if (!principal %in% available) {
        note_issue(meta, scheme, principal, "Principal TWCV weights absent")
      }
      ests <- if (include_alternative_twcv_specs) {
        available[startsWith(available, "twcv")]
      } else {
        intersect(principal, available)
      }
      for (est in ests) {
        x <- shrink_block(block, meta, scheme, est, n_original, true_rmse)
        if (!is.null(x)) shrink_rows[[length(shrink_rows) + 1L]] <<- x
      }
      vars <- block$weights[[principal]]$balancing_vars
      if (is.null(vars)) vars <- block$twcv_specs[[principal]]$balancing_vars
      if (!is.null(target) && !is.null(block$losses)) {
        x <- range_block(target, block$losses, meta, scheme, vars)
        if (!is.null(x)) coverage_rows[[length(coverage_rows) + 1L]] <<- x
      } else {
        note_issue(meta, scheme, "range", "Target and/or validation task descriptors not retained")
      }
    }
    invisible(NULL)
  }

  read_result <- function(f) {
    tryCatch(readRDS(f), error = function(e) {
      warning("Cannot read ", f, ": ", conditionMessage(e), call. = FALSE)
      issues[[length(issues) + 1L]] <<- data.frame(
        study = "unknown", file = basename(f), scheme = "all", estimator = "all",
        issue = paste("Read failure:", conditionMessage(e))
      )
      NULL
    })
  }
  sim_files <- sort(list.files("sim_analysis", pattern = "\\.rds$", full.names = TRUE))
  sim_files <- sim_files[basename(sim_files) != "analysis_run_summary.rds"]
  if (!length(sim_files)) warning("No geostatistical result files found.", call. = FALSE)
  for (i in seq_along(sim_files)) {
    f <- sim_files[i]
    if (verbose && (i == 1L || i %% 50L == 0L || i == length(sim_files))) {
      message("Geostatistical results: ", i, "/", length(sim_files))
    }
    res <- read_result(f)
    if (!is.null(res)) process_result(res, "geostatistical", f)
  }
  vs_files <- sort(list.files("vs_results", pattern = "^vsim_iter_.*\\.rds$", full.names = TRUE))
  if (!length(vs_files)) warning("No virtual-species result files found.", call. = FALSE)
  for (i in seq_along(vs_files)) {
    f <- vs_files[i]
    if (verbose && (i == 1L || i %% 10L == 0L || i == length(vs_files))) {
      message("Virtual-species results: ", i, "/", length(vs_files))
    }
    obj <- read_result(f)
    if (is.null(obj)) next
    for (design in names(obj$results)) {
      for (model in names(obj$results[[design]])) {
        rr <- obj$results[[design]][[model]]
        # Audit-ready compact files retain a shared deployment grid by design.
        if (is.null(rr$tasks$grid_tasks)) {
          rr$tasks$grid_tasks <- obj$diagnostics$grid_tasks_by_design[[design]]
        }
        process_result(rr, "virtual_species", f,
                       design, model, scalar_num(obj$settings$n))
      }
    }
  }
  f <- "no2_results/res_no2.rds"
  if (file.exists(f)) {
    obj <- read_result(f)
    for (model in names(obj$results)) {
      process_result(obj$results[[model]], "no2", f, "NO2", model)
    }
  } else {
    warning("No NO2 result file found.", call. = FALSE)
  }

  # Aggregate by study, model, simulation setting, task generator and lambda.
  # Bias is the mean error in estimating realized deployment RMSE. RMSEE is
  # sqrt(mean(error^2)), not RMSE of the underlying response predictions.
  # Report numbers of complete curves; do not silently change replicate sets
  # along the shrinkage path. Retain all per-replicate values for auditing.
  shrink <- dplyr::bind_rows(shrink_rows)
  coverage <- dplyr::bind_rows(coverage_rows)
  issue_table <- dplyr::bind_rows(issues)
  if (!nrow(issue_table)) issue_table <- data.frame(study = character(), file = character(), design = character(), model = character(), trend = character(), residual_range = character(), replicate = numeric(), scheme = character(), estimator = character(), issue = character())
  write_csv(issue_table, "diagnostic_issues.csv")
  if (!nrow(shrink) && !nrow(coverage)) {
    stop("No usable results found; see diagnostic_issues.csv.", call. = FALSE)
  }
  shrink_summary <- data.frame()
  range_summary <- data.frame()

  if (nrow(shrink)) {
    saveRDS(shrink, file.path(output_dir, "shrinkage_per_replicate.rds"))
    shrink_summary <- shrink |>
      group_by(study, model, design, trend, residual_range, scheme, estimator,
               principal, balancing_vars, quantile_spacing, saved_lambda, lambda) |>
      summarise(
        n_blocks = n(),
        n_complete_rmse = sum(complete_rmse_curve),
        n_complete_error = sum(complete_rmse_curve & is.finite(rmse_error)),
        n_complete_ess = sum(complete_ess_curve),
        n_compact_reconstructed = sum(mse_method == "compact_mse_identity_assumed_finite"),
        n_direct = sum(mse_method == "direct_losses"),
        n_missing_loss_blocks = sum(n_finite_losses < n_tasks, na.rm = TRUE),
        mean_rmse = finite_mean(rmse[complete_rmse_curve]),
        mean_true_rmse = finite_mean(true_rmse[complete_rmse_curve]),
        bias = finite_mean(rmse_error[complete_rmse_curve]),
        sd_error = finite_sd(rmse_error[complete_rmse_curve]),
        rmsee = sqrt(finite_mean(rmse_error[complete_rmse_curve]^2)),
        mcse_bias = if (n_complete_error > 1L) sd_error / sqrt(n_complete_error) else NA_real_,
        mean_ess = finite_mean(ess[complete_ess_curve]),
        mean_ess_fraction = finite_mean(ess_fraction[complete_ess_curve]),
        sd_ess_fraction = finite_sd(ess_fraction[complete_ess_curve]),
        median_ess_fraction = finite_quantile(ess_fraction[complete_ess_curve], 0.5),
        q10_ess_fraction = finite_quantile(ess_fraction[complete_ess_curve], 0.1),
        q90_ess_fraction = finite_quantile(ess_fraction[complete_ess_curve], 0.9),
        mean_represented_case_fraction = finite_mean(represented_case_fraction),
        .groups = "drop"
      )
    # Principal summary is the compact table intended for manuscript revision.
    write_csv(shrink_summary, "shrinkage_summary_all_specs.csv")
    write_csv(filter(shrink_summary, principal), "shrinkage_summary_principal.csv")
    endpoints <- shrink_summary |> filter(principal, lambda %in% c(0, reference_lambda, 1))
    write_csv(endpoints, "shrinkage_key_points.csv")
    # Record actual saved descriptor sets and shrinkage parameters, rather than
    # assuming the historical manuscript description is correct.
    configurations <- shrink |> distinct(study, model, scheme, estimator, principal,
                                         balancing_vars, quantile_spacing, saved_lambda)
    write_csv(configurations, "saved_weighting_configurations.csv")
  }
  if (nrow(coverage)) {
    saveRDS(coverage, file.path(output_dir, "range_coverage_per_replicate.rds"))
    range_summary <- coverage |>
      group_by(study, model, design, trend, residual_range, scheme, descriptor,
               member_descriptors) |>
      summarise(
        n_blocks = n(), n_evaluable = sum(is.finite(fraction_outside)),
        mean_fraction_below = finite_mean(fraction_below),
        mean_fraction_above = finite_mean(fraction_above),
        mean_fraction_outside = finite_mean(fraction_outside),
        sd_fraction_outside = finite_sd(fraction_outside),
        q90_fraction_outside = finite_quantile(fraction_outside, 0.9),
        max_fraction_outside = finite_max(fraction_outside),
        mean_target_unevaluable_fraction = finite_mean(target_unevaluable_fraction),
        mean_n_target = finite_mean(n_target),
        mean_n_target_evaluable = finite_mean(n_target_evaluable),
        .groups = "drop"
      )
    write_csv(range_summary, "range_coverage_summary.csv")
    # The NO2 case has one realization; retain its actual range endpoints.
    write_csv(filter(coverage, study == "no2"), "no2_range_coverage_detail.csv")
  }

  # Optional NO2 calibration discrepancy along shrinkage path -----------------
  # Use the earlier audit's unweighted and pre-shrinkage category proportions.
  # For complete category assignments, proportions mix linearly with lambda.
  # Do not make this calculation when missing category assignments can alter
  # the normalization denominators. No dependency on re-running raking.
  margin_summary <- data.frame()
  if (file.exists(margin_file)) {
    mg <- utils::read.csv(margin_file, stringsAsFactors = FALSE)
    required <- c("model", "scheme", "estimator", "descriptor", "category",
                  "target", "unweighted", "calibrated", "target_missing_fraction",
                  "validation_missing_fraction")
    if (all(required %in% names(mg))) {
      mg <- mg |> filter(startsWith(estimator, "twcv"))
      margin_groups <- split(mg, interaction(mg$model, mg$scheme, mg$estimator, drop = TRUE))
      margin_list <- lapply(margin_groups, function(z) {
        if (!nrow(z) || any(!is.finite(as.matrix(z[c("target", "unweighted", "calibrated",
               "target_missing_fraction", "validation_missing_fraction")]))) ||
            any(z$target_missing_fraction != 0 | z$validation_missing_fraction != 0)) {
          warning("Skipping margin curve with missing proportions/categories.", call. = FALSE)
          return(NULL)
        }
        # Proportions must sum to one within each descriptor.
        ss <- rowsum(as.matrix(z[c("target", "unweighted", "calibrated")]), z$descriptor)
        if (any(abs(ss - 1) > 1e-6)) {
          warning("Skipping incomplete category table.", call. = FALSE)
          return(NULL)
        }
        do.call(rbind, lapply(lambda_grid, function(lam) {
          discrepancy <- (1 - lam) * z$calibrated + lam * z$unweighted - z$target
          tv <- tapply(abs(discrepancy) / 2, z$descriptor, sum)
          data.frame(model = z$model[1], scheme = z$scheme[1], estimator = z$estimator[1],
                     lambda = lam, max_marginal_discrepancy = max(abs(discrepancy)),
                     mean_marginal_tv = mean(tv), max_marginal_tv = max(tv))
        }))
      })
      margin_summary <- dplyr::bind_rows(margin_list)
      if (nrow(margin_summary)) write_csv(margin_summary, "no2_shrinkage_margins.csv")
    } else {
      warning("Earlier NO2 margin CSV lacks required columns; skipping margin curves.", call. = FALSE)
    }
  } else {
    message("Earlier NO2 margin CSV not found; RMSE and ESS plots are still produced.")
  }

  # Plotting ------------------------------------------------------------------
  # Plot principal TWCV specification only. Alternative specifications are
  # available in the summary tables. Use consistent y limits for each metric
  # within a figure, despite the free-y facets (different metric units).
  model_label <- function(x) {
    out <- c(rf = "RF", ked = "RK", lm = "LM")[x]
    ifelse(is.na(out), x, unname(out))
  }
  design_label <- function(x) {
    out <- c(random = "Random", clustered = "Clustered", biased = "Biased", NO2 = "NO2")[x]
    ifelse(is.na(out), x, unname(out))
  }
  design_order <- function(x) {
    match(x, c("random", "clustered", "biased", "NO2"))
  }
  safe_file <- function(x) gsub("[^A-Za-z0-9_-]", "_", x)
  save_plot <- function(p, name, width, height) {
    if (verbose) message("Writing ", name, ".png")
    ggsave(file.path(output_dir, paste0(name, ".png")), p, width = width,
           height = height, units = "in", dpi = dpi, bg = "white", limitsize = FALSE)
  }
  # Do not silently average incompatible recorded weighting configurations.
  # A separate line would be required if the principal specification changed
  # between saved replicates. Omit those groups from the figure and keep CSVs.
  plot_ready <- function(d) {
    if (!nrow(d)) return(d)
    key <- c("study", "model", "design", "trend", "residual_range", "scheme", "lambda")
    dup <- duplicated(d[key]) | duplicated(d[key], fromLast = TRUE)
    if (any(dup)) {
      warning("Mixed saved principal configurations; omitted overlapping plot groups. See configuration CSV.",
              call. = FALSE)
      d <- d[!dup, , drop = FALSE]
    }
    d
  }
  add_scenario <- function(d, study) {
    d <- d[order(match(d$model, c("rf", "ked", "lm")), design_order(d$design),
                 suppressWarnings(as.numeric(d$residual_range)), na.last = TRUE), , drop = FALSE]
    d$scenario <- if (study == "geostatistical") {
      paste0(design_label(d$design), "; range ", d$residual_range)
    } else if (study == "virtual_species") {
      paste(model_label(d$model), design_label(d$design), sep = " / ")
    } else {
      model_label(d$model)
    }
    d$scenario <- factor(d$scenario, levels = unique(d$scenario))
    d$generator <- factor(unname(scheme_labels[d$scheme]), levels = scheme_levels)
    d
  }
  shrink_figure <- function(d, study, file, title) {
    if (!nrow(d)) return(invisible(NULL))
    d <- add_scenario(d, study)
    fields <- if (study == "no2") {
      c("mean_rmse", "mean_ess_fraction", "max_marginal_discrepancy")
    } else {
      c("rmsee", "mean_ess_fraction", "bias", "sd_error")
    }
    fields <- fields[fields %in% names(d)]
    fields <- fields[vapply(fields, function(v) any(is.finite(d[[v]])), logical(1))]
    if (!length(fields)) return(invisible(NULL))
    metric_names <- c(rmsee = "RMSEE", mean_ess_fraction = "Case ESS / n",
                      bias = "Bias of RMSE estimate", sd_error = "SD of RMSE error",
                      mean_rmse = "Estimated RMSE (µg/m³)",
                      max_marginal_discrepancy = "Max marginal discrepancy (pp)")
    long <- dplyr::bind_rows(lapply(fields, function(v) {
      data.frame(scenario = as.character(d$scenario), generator = d$generator,
                 lambda = d$lambda, metric = v,
                 value = d[[v]] * (if (v == "max_marginal_discrepancy") 100 else 1))
    }))
    panels <- as.vector(t(outer(levels(d$scenario), unname(metric_names[fields]),
                               paste, sep = "\n")))
    long$panel <- factor(paste(long$scenario, metric_names[long$metric], sep = "\n"),
                         levels = panels)
    # Include the common per-metric bounds in every panel. This avoids visual
    # exaggeration of small differences by independent facet scaling.
    bounds <- dplyr::bind_rows(lapply(fields, function(v) {
      vals <- long$value[long$metric == v & is.finite(long$value)]
      if (v == "mean_ess_fraction") {
        lim <- c(0, 1)
      } else if (v == "bias") {
        lim <- c(-1, 1) * max(abs(vals), 1e-8)
      } else if (v == "mean_rmse") {
        lim <- range(vals)
      } else {
        lim <- c(0, max(vals, 1e-8))
      }
      data.frame(panel = rep(paste(levels(d$scenario), metric_names[v], sep = "\n"), each = 2L),
                 lambda = 0, value = rep(lim, times = nlevels(d$scenario)))
    }))
    bounds$panel <- factor(bounds$panel, levels = panels)
    zeros <- unique(long[long$metric == "bias", "panel", drop = FALSE])
    p <- ggplot(long, aes(lambda, value, colour = generator, group = generator)) +
      geom_blank(data = bounds, aes(lambda, value), inherit.aes = FALSE) +
      geom_vline(xintercept = reference_lambda, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
      geom_line(linewidth = 0.65, na.rm = TRUE) +
      geom_point(data = long[long$lambda %in% c(0, reference_lambda, 1), ], size = 1.15, na.rm = TRUE) +
      facet_wrap(~panel, ncol = length(fields), scales = "free_y", drop = FALSE) +
      scale_x_continuous(breaks = c(0, 0.2, 0.5, 1), limits = c(0, 1)) +
      scale_colour_manual(values = scheme_colours, breaks = scheme_levels, drop = TRUE) +
      labs(title = title, x = "Shrinkage towards task-uniform weights", y = NULL,
           colour = NULL, caption = if (study == "virtual_species") {
             "Dashed line: lambda = 0.2. Complete replicate curves use saved individual losses; ESS uses the original sample size."
           } else if (study == "no2") {
             "Dashed line: lambda = 0.2. Deployment RMSE is unknown. Marginal discrepancy is in percentage points (pp)."
           } else {
             "Dashed line: lambda = 0.2. Simulation summaries use complete replicate curves; ESS uses the original sample size."
           }) +
      theme_bw(base_size = 10) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank(),
            strip.text = element_text(size = 9), plot.caption = element_text(hjust = 0, size = 8),
            plot.title = element_text(size = 12), panel.spacing = grid::unit(0.65, "lines"))
    if (nrow(zeros)) {
      zeros$zero <- 0
      p <- p + geom_hline(data = zeros, aes(yintercept = zero), colour = "grey70", linewidth = 0.3)
    }
    save_plot(p, file, width = max(8, 3.05 * length(fields)),
              height = max(4.4, 1.8 * nlevels(d$scenario) + 1.4))
    invisible(NULL)
  }

  if (nrow(shrink_summary)) {
    main <- plot_ready(filter(shrink_summary, principal))
    geo <- filter(main, study == "geostatistical")
    for (m in unique(geo$model)) {
      for (tr in unique(geo$trend[geo$model == m])) {
        z <- filter(geo, model == m, trend == tr)
        shrink_figure(z, "geostatistical", paste0("sfig_shrinkage_", safe_file(m), "_", safe_file(tr)),
                      paste0("Geostatistical simulation: ", model_label(m), ", ", tr, " trend"))
      }
    }
    shrink_figure(filter(main, study == "virtual_species"), "virtual_species",
                  "vsfig_shrinkage", "Virtual-species simulation: shrinkage sensitivity")
    no2 <- filter(main, study == "no2")
    if (nrow(margin_summary) && nrow(no2)) {
      no2 <- left_join(no2, margin_summary, by = c("model", "scheme", "estimator", "lambda"))
    }
    shrink_figure(no2, "no2", "aqsfig_shrinkage", "NO2 case study: shrinkage sensitivity")
  }

  # Compact coverage heatmaps. Numeric cell labels show percentages; colours
  # use a square-root scale to retain contrast at small uncovered fractions.
  coverage_figure <- function(d, study, file, title) {
    if (!nrow(d)) return(invisible(NULL))
    d <- add_scenario(d, study)
    d$descriptor_label <- d$descriptor
    pretty <- c(d = "Prediction distance", elevation = "Elevation", distcoast = "Coast distance",
                pop_dens_local = "Population count", TRI = "TRI", TPI = "TPI")
    k <- d$descriptor %in% names(pretty)
    d$descriptor_label[k] <- unname(pretty[d$descriptor[k]])
    # Show the union(s) first, then prediction distance and remaining variables.
    desired <- c("Any descriptor", "Any balancing descriptor", "Prediction distance",
                 "Elevation", "Coast distance", "Population count", "TRI", "TPI")
    order_desc <- c(intersect(desired, unique(d$descriptor_label)),
                    sort(setdiff(unique(d$descriptor_label), desired)))
    d$descriptor_label <- factor(d$descriptor_label, levels = rev(order_desc))
    d$cell_label <- ifelse(!is.finite(d$mean_fraction_outside), "NA",
                           ifelse(d$mean_fraction_outside > 0 & d$mean_fraction_outside < 0.001,
                                  "<0.1", sprintf("%.1f", 100 * d$mean_fraction_outside)))
    d$text_light <- is.finite(d$mean_fraction_outside) & d$mean_fraction_outside > 0.40
    p <- ggplot(d, aes(generator, descriptor_label, fill = mean_fraction_outside)) +
      geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = cell_label, colour = text_light), size = 3, show.legend = FALSE) +
      facet_wrap(~scenario, ncol = 2L) +
      scale_fill_gradient(low = "#f7fbff", high = "#08519c", limits = c(0, 1),
                          trans = "sqrt", breaks = c(0, .1, .5, 1),
                          labels = function(x) paste0(100 * x, "%"), na.value = "grey85") +
      scale_colour_manual(values = c(`FALSE` = "#222222", `TRUE` = "white")) +
      scale_x_discrete(drop = FALSE) +
      labs(title = title, x = NULL, y = NULL, fill = "Outside range",
           caption = "Cells: mean percentage of evaluable deployment tasks outside empirical validation ranges.\nAny descriptor is a union of marginal violations, not a joint extrapolation diagnostic.") +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom",
            panel.grid = element_blank(), strip.text = element_text(size = 9),
            plot.caption = element_text(hjust = 0, size = 8))
    save_plot(p, file, width = 10.5,
              height = max(4.8, ceiling(nlevels(d$scenario) / 2) * (1.25 + .28 * length(order_desc)) + 1.4))
    invisible(NULL)
  }
  if (nrow(range_summary)) {
    # Different balancing unions could be present for one saved design. Keep
    # the complete table, but avoid ambiguous duplicate heatmap cells.
    k <- c("study", "model", "design", "trend", "residual_range", "scheme", "descriptor")
    dup <- duplicated(range_summary[k]) | duplicated(range_summary[k], fromLast = TRUE)
    if (any(dup)) warning("Multiple definitions of a coverage union; omitted ambiguous heatmap cells.", call. = FALSE)
    r <- range_summary[!dup, , drop = FALSE]
    geo <- filter(r, study == "geostatistical")
    for (m in unique(geo$model)) {
      for (tr in unique(geo$trend[geo$model == m])) {
        coverage_figure(filter(geo, model == m, trend == tr), "geostatistical",
                        paste0("sfig_range_coverage_", safe_file(m), "_", safe_file(tr)),
                        paste0("Geostatistical simulation: ", model_label(m), ", ", tr, " trend"))
      }
    }
    coverage_figure(filter(r, study == "virtual_species"), "virtual_species",
                    "vsfig_range_coverage", "Virtual-species simulation: marginal range coverage")
    coverage_figure(filter(r, study == "no2"), "no2", "aqsfig_range_coverage",
                    "NO2 case study: marginal range coverage")
  }

  # A small inventory is useful when comparing results across reruns.
  if (nrow(shrink)) {
    inventory <- shrink |> filter(lambda == 0) |>
      count(study, model, scheme, estimator, mse_method, complete_rmse_curve,
            complete_ess_curve, name = "n_blocks")
    write_csv(inventory, "shrinkage_inventory.csv")
    print(as.data.frame(inventory |> filter(estimator == ifelse(study == "virtual_species", "twcv_extended", "twcv"))), row.names = FALSE)
  }
  message("Finished. Outputs: ", normalizePath(output_dir, winslash = "/", mustWork = FALSE))
  message("No model fits or original result-file writes performed.")
  if (nrow(shrink) && any(shrink$mse_method == "compact_mse_identity_assumed_finite")) {
    message("IMPORTANT: compact virtual-species MSE curves assume finite individual losses.",
            " The saved endpoints and ESS are available; the missing-loss assumption cannot be tested from compact files.")
  }
  if (nrow(issue_table)) message("Review diagnostic_issues.csv for missing or incompatible blocks.")
})
