# ============================================================
# LPD vs. deployment error for one focal simulation scenario
# strong trend, rho = 0.1
#
# Core functions are written to be reusable beyond the
# simulation study, e.g. for the air quality case study.
# ============================================================

source("../load_functions.R", chdir = TRUE, keep.source = TRUE)
fig_dir <- "figures"

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

# ------------------------------------------------------------
# 1. Generic helpers
# ------------------------------------------------------------

normalize_var_weights <- function(w, predictor_names = NULL) {
  w <- as.numeric(w)
  names(w) <- names(w) %||% predictor_names
  
  if (!is.null(predictor_names)) {
    w <- w[predictor_names]
  }
  
  w[!is.finite(w)] <- 0
  w <- abs(w)
  
  if (sum(w) <= 0) {
    w[] <- 1
  }
  
  w / sum(w)
}

rf_permutation_weights_global <- function(train_df,
                                          response = "z",
                                          predictors = c("x1", "x2"),
                                          num_trees = 500,
                                          num_threads = 1,
                                          seed = NULL) {
  if (!requireNamespace("ranger", quietly = TRUE)) {
    stop("Package 'ranger' is required.")
  }
  
  if (!is.null(seed)) set.seed(seed)
  
  dat <- train_df[, c(response, predictors), drop = FALSE]
  form <- stats::as.formula(
    paste(response, "~", paste(predictors, collapse = " + "))
  )
  
  fit <- ranger::ranger(
    formula = form,
    data = dat,
    num.trees = num_trees,
    importance = "permutation",
    num.threads = num_threads
  )
  
  vi <- fit$variable.importance
  vi <- vi[predictors]
  
  normalize_var_weights(vi, predictors)
}

lm_standardized_coef_weights_global <- function(train_df,
                                                response = "z",
                                                predictors = c("x1", "x2")) {
  dat <- train_df[, c(response, predictors), drop = FALSE]
  
  dat_sc <- as.data.frame(scale(dat))
  form <- stats::as.formula(
    paste(response, "~", paste(predictors, collapse = " + "))
  )
  
  fit <- stats::lm(form, data = dat_sc)
  cf <- stats::coef(fit)[predictors]
  
  normalize_var_weights(cf, predictors)
}

prepare_scaled_predictors <- function(df,
                                      predictors,
                                      center = NULL,
                                      scale = NULL) {
  X <- as.matrix(df[, predictors, drop = FALSE])
  
  if (is.null(center)) {
    center <- colMeans(X, na.rm = TRUE)
  }
  if (is.null(scale)) {
    scale <- apply(X, 2, stats::sd, na.rm = TRUE)
    scale[!is.finite(scale) | scale == 0] <- 1
  }
  
  Xs <- sweep(X, 2, center, "-")
  Xs <- sweep(Xs, 2, scale, "/")
  
  list(X = Xs, center = center, scale = scale)
}

weighted_distance_summary <- function(query_df,
                                      ref_df,
                                      predictors,
                                      var_weights,
                                      center = NULL,
                                      scale = NULL,
                                      threshold_dist = NULL,
                                      chunk_size = 1000) {
  prep_q <- prepare_scaled_predictors(query_df, predictors, center, scale)
  prep_r <- prepare_scaled_predictors(ref_df, predictors, prep_q$center, prep_q$scale)
  
  Xq <- prep_q$X
  Xr <- prep_r$X
  
  w <- normalize_var_weights(var_weights, predictors)
  sw <- sqrt(as.numeric(w))
  
  Xq <- sweep(Xq, 2, sw, "*")
  Xr <- sweep(Xr, 2, sw, "*")
  
  # Precompute reference norms
  xr2 <- rowSums(Xr^2)
  
  n_q <- nrow(Xq)
  min_dist <- numeric(n_q)
  count_within <- if (!is.null(threshold_dist)) integer(n_q) else NULL
  
  idx_starts <- seq(1, n_q, by = chunk_size)
  
  for (s in idx_starts) {
    e <- min(s + chunk_size - 1, n_q)
    Xqc <- Xq[s:e, , drop = FALSE]
    xq2 <- rowSums(Xqc^2)
    
    D2 <- outer(xq2, xr2, "+") - 2 * (Xqc %*% t(Xr))
    D2[D2 < 0] <- 0
    D <- sqrt(D2)
    
    min_dist[s:e] <- apply(D, 1, min)
    
    if (!is.null(threshold_dist)) {
      count_within[s:e] <- rowSums(D <= threshold_dist)
    }
  }
  
  list(
    min_dist = min_dist,
    count_within = count_within,
    center = prep_q$center,
    scale = prep_q$scale
  )
}

mean_pairwise_weighted_distance <- function(ref_df,
                                            predictors,
                                            var_weights,
                                            center = NULL,
                                            scale = NULL) {
  prep <- prepare_scaled_predictors(ref_df, predictors, center, scale)
  X <- prep$X
  
  w <- normalize_var_weights(var_weights, predictors)
  sw <- sqrt(as.numeric(w))
  X <- sweep(X, 2, sw, "*")
  
  n <- nrow(X)
  if (n < 2) return(NA_real_)
  
  x2 <- rowSums(X^2)
  D2 <- outer(x2, x2, "+") - 2 * (X %*% t(X))
  D2[D2 < 0] <- 0
  D <- sqrt(D2)
  
  mean(D[upper.tri(D)], na.rm = TRUE)
}

estimate_di_threshold_from_folds <- function(train_df,
                                             predictors,
                                             folds,
                                             var_weights,
                                             outlier_rule = 1.5) {
  predictors <- intersect(predictors, names(train_df))
  if (length(predictors) == 0) stop("No predictors available.")
  
  prep_full <- prepare_scaled_predictors(train_df, predictors)
  center <- prep_full$center
  scale <- prep_full$scale
  
  di_vals <- rep(NA_real_, nrow(train_df))
  
  for (f in unique(folds)) {
    test_idx <- which(folds == f)
    ref_idx  <- which(folds != f)
    
    if (length(test_idx) == 0 || length(ref_idx) < 2) next
    
    dsum <- weighted_distance_summary(
      query_df = train_df[test_idx, , drop = FALSE],
      ref_df   = train_df[ref_idx,  , drop = FALSE],
      predictors = predictors,
      var_weights = var_weights,
      center = center,
      scale = scale,
      threshold_dist = NULL
    )
    
    mean_ref_dist <- mean_pairwise_weighted_distance(
      ref_df = train_df[ref_idx, , drop = FALSE],
      predictors = predictors,
      var_weights = var_weights,
      center = center,
      scale = scale
    )
    
    di_vals[test_idx] <- dsum$min_dist / mean_ref_dist
  }
  
  di_vals <- di_vals[is.finite(di_vals)]
  if (length(di_vals) == 0) {
    stop("Could not estimate DI threshold from folds.")
  }
  
  q <- stats::quantile(di_vals, probs = c(0.25, 0.75), na.rm = TRUE)
  iqr <- q[2] - q[1]
  upper_whisker <- q[2] + outlier_rule * iqr
  
  di_inliers <- di_vals[di_vals <= upper_whisker]
  threshold <- max(di_inliers, na.rm = TRUE)
  
  list(
    threshold = threshold,
    di_values = di_vals,
    upper_whisker = upper_whisker
  )
}

compute_lpd <- function(query_df,
                        ref_df,
                        predictors,
                        var_weights,
                        di_threshold,
                        center = NULL,
                        scale = NULL) {
  mean_ref_dist <- mean_pairwise_weighted_distance(
    ref_df = ref_df,
    predictors = predictors,
    var_weights = var_weights,
    center = center,
    scale = scale
  )
  
  threshold_dist <- di_threshold * mean_ref_dist
  
  dsum <- weighted_distance_summary(
    query_df = query_df,
    ref_df = ref_df,
    predictors = predictors,
    var_weights = var_weights,
    center = center,
    scale = scale,
    threshold_dist = threshold_dist
  )
  
  data.frame(
    di = dsum$min_dist / mean_ref_dist,
    lpd = dsum$count_within,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------
# 2. Simulation-specific helper: locate simulation file
# ------------------------------------------------------------

make_simulation_filename_from_meta <- function(meta) {
  rho_label <- gsub("\\.", "p", sprintf("%0.2f", meta$eps_range))
  sprintf(
    "sim_sd-%s_trend-%s_rho-%s_rep-%04d.rds",
    meta$sampling_design,
    meta$trend_scenario,
    rho_label,
    as.integer(meta$replicate)
  )
}

# ------------------------------------------------------------
# 3. Extract LPD diagnostics from one analysis result
# ------------------------------------------------------------

extract_lpd_error_from_analysis <- function(analysis_file,
                                            simulations_dir = "simulations",
                                            predictors = c("x1", "x2"),
                                            cv_source = c("random", "loocv", "spatial"),
                                            sample_query_n = 3000,
                                            rf_num_trees = 500,
                                            rf_num_threads = 1,
                                            seed = NULL) {
  cv_source <- match.arg(cv_source)
  if (!is.null(seed)) set.seed(seed)
  
  res <- readRDS(analysis_file)
  sim_file <- file.path(simulations_dir, make_simulation_filename_from_meta(res$meta))
  
  if (!file.exists(sim_file)) {
    stop("Simulation file not found: ", sim_file)
  }
  
  sim_obj <- readRDS(sim_file)
  train_df <- sim_obj$data$sample
  grid_df  <- sim_obj$data$grid
  
  # model-specific variable weights
  if (res$meta$model %in% c("rf")) {
    var_weights <- rf_permutation_weights_global(
      train_df = train_df,
      response = "z",
      predictors = predictors,
      num_trees = rf_num_trees,
      num_threads = rf_num_threads,
      seed = seed
    )
    weight_method <- "RF permutation importance"
  } else {
    var_weights <- lm_standardized_coef_weights_global(
      train_df = train_df,
      response = "z",
      predictors = predictors
    )
    weight_method <- "Linear-model standardized coefficients"
  }
  
  folds <- switch(
    cv_source,
    random = res$cv_random$folds,
    loocv  = seq_len(nrow(train_df)),
    spatial = res$cv_spatial$folds
  )
  
  prep_full <- prepare_scaled_predictors(train_df, predictors)
  
  thr <- estimate_di_threshold_from_folds(
    train_df = train_df,
    predictors = predictors,
    folds = folds,
    var_weights = var_weights
  )
  
  lpd_df <- compute_lpd(
    query_df = grid_df,
    ref_df = train_df,
    predictors = predictors,
    var_weights = var_weights,
    di_threshold = thr$threshold,
    center = prep_full$center,
    scale = prep_full$scale
  )
  
  # deployment error from saved predictions
  pred <- res$deployment$predictions
  if (length(pred) != nrow(grid_df)) {
    stop("Length mismatch between deployment predictions and grid data.")
  }
  
  out <- cbind(
    data.frame(
      file = basename(analysis_file),
      model = res$meta$model,
      sampling_design = res$meta$sampling_design,
      trend_scenario = res$meta$trend_scenario,
      eps_range = res$meta$eps_range,
      replicate = res$meta$replicate,
      weight_method = weight_method,
      stringsAsFactors = FALSE
    ),
    lpd_df,
    data.frame(
      ae = abs(pred - grid_df$z),
      se = (pred - grid_df$z)^2,
      stringsAsFactors = FALSE
    )
  )
  
  if (!is.null(sample_query_n) && nrow(out) > sample_query_n) {
    out <- out[sample(seq_len(nrow(out)), sample_query_n), , drop = FALSE]
  }
  
  attr(out, "di_threshold") <- thr$threshold
  attr(out, "var_weights") <- var_weights
  out
}

# ------------------------------------------------------------
# 4. Collect focal-scenario data across models and designs
# ------------------------------------------------------------

collect_lpd_error_focal_scenario <- function(analysis_dir = "analysis",
                                             simulations_dir = "simulations",
                                             trend_scenario = "strong",
                                             eps_range = 0.1,
                                             predictors = c("x1", "x2"),
                                             cv_source = "random",
                                             sample_query_n = 3000,
                                             max_files_per_group = NULL,
                                             seed = 1) {
  files <- sort(list.files(analysis_dir, pattern = "\\.rds$", full.names = TRUE))
  if (length(files) == 0) stop("No analysis files found.")
  
  meta <- lapply(files, function(f) {
    res <- readRDS(f)
    data.frame(
      file = f,
      model = res$meta$model,
      sampling_design = res$meta$sampling_design,
      trend_scenario = res$meta$trend_scenario,
      eps_range = res$meta$eps_range,
      replicate = res$meta$replicate,
      stringsAsFactors = FALSE
    )
  })
  meta <- do.call(rbind, meta)
  
  meta$model[meta$model == "ked"] <- "ked_het_x1"
  
  meta <- meta[
    meta$trend_scenario == trend_scenario &
      meta$eps_range == eps_range &
      meta$model %in% c("rf", "ked_het_x1"),
    ,
    drop = FALSE
  ]
  
  if (!is.null(max_files_per_group)) {
    meta <- do.call(
      rbind,
      lapply(split(meta, list(meta$model, meta$sampling_design), drop = TRUE), function(d) {
        d[seq_len(min(nrow(d), max_files_per_group)), , drop = FALSE]
      })
    )
  }
  
  out_list <- vector("list", nrow(meta))
  
  for (i in seq_len(nrow(meta))) {
    out_list[[i]] <- extract_lpd_error_from_analysis(
      analysis_file = meta$file[i],
      simulations_dir = simulations_dir,
      predictors = predictors,
      cv_source = cv_source,
      sample_query_n = sample_query_n,
      seed = seed + i
    )
  }
  
  out <- do.call(rbind, out_list)
  
  out$model <- factor(
    out$model,
    levels = c("rf", "ked_het_x1"),
    labels = c("Random forest", "Heteroskedastic RK")
  )
  
  out$sampling_design <- factor(
    out$sampling_design,
    levels = c("random", "clustered", "biased"),
    labels = c("Random sampling", "Clustered sampling", "Biased sampling")
  )
  
  out
}

# ------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------

plot_lpd_vs_error <- function(lpd_dat,
                              error_var = c("ae", "se"),
                              point_alpha = 0.15,
                              bins = 35) {
  error_var <- match.arg(error_var)
  ylab <- if (error_var == "ae") "Absolute prediction error" else "Squared prediction error"
  
  # LaTeX caption:
  # \caption{
  # Relationship between local point density (LPD) and pointwise deployment error for the focal simulation scenario with strong trend and residual correlation range $\rho = 0.1$.
  # LPD was computed as the number of training points within the cross-validated dissimilarity threshold in weighted predictor space, using RF permutation importance for random forest and standardized linear-model coefficients for heteroskedastic regression kriging.
  # Panels compare prediction models and sampling designs. Lower LPD values indicate weaker local support in predictor space and are generally associated with larger prediction errors.
  # }
  # \label{fig:sim_lpd_vs_error}
  
  ggplot(lpd_dat, aes(x = lpd, y = .data[[error_var]])) +
    geom_bin2d(bins = bins) +
    scale_fill_viridis_c(trans = "log10", name = "Count") +
    geom_smooth(color = "black", se = FALSE, method = "gam", formula = y ~ s(x, bs = "cs")) +
    facet_grid(model ~ sampling_design) +
    theme_minimal() +
    labs(
      x = "Local point density (LPD)",
      y = ylab,
      title = "LPD versus deployment error",
      subtitle = "Strong trend, \u03c1 = 0.1"
    )
}

# ------------------------------------------------------------
# 6. Example usage
# ------------------------------------------------------------

lpd_dat <- collect_lpd_error_focal_scenario(
  analysis_dir = "analysis",
  simulations_dir = "simulations",
  trend_scenario = "strong",
  eps_range = 0.1,
  predictors = c("x1", "x2"),
  cv_source = "random",
  sample_query_n = 2500,
  max_files_per_group = 20,
  seed = 42
)

p_lpd <- plot_lpd_vs_error(lpd_dat, error_var = "ae")
print(p_lpd)

save_plot(p_lpd, "fig_sim_lpd_vs_ae_strong_rho01.png", width = 11, height = 6)

# optional squared-error version
p_lpd_se <- plot_lpd_vs_error(lpd_dat, error_var = "se")
print(p_lpd_se)

save_plot(p_lpd_se, "fig_sim_lpd_vs_se_strong_rho01.png", width = 11, height = 6)




###################################################




# ============================================================
# Binned LPD-error summaries and plots
# ============================================================

# ------------------------------------------------------------
# 1. Bin-and-summarize helper
# ------------------------------------------------------------

summarize_lpd_error_binned <- function(lpd_dat,
                                       error_var = c("ae", "se"),
                                       n_bins = 12,
                                       binning = c("quantile", "equal_width"),
                                       min_bin_size = 20) {
  error_var <- match.arg(error_var)
  binning <- match.arg(binning)
  
  df <- lpd_dat
  df <- df[is.finite(df$lpd) & is.finite(df[[error_var]]), , drop = FALSE]
  
  if (nrow(df) == 0) {
    stop("No finite rows available in lpd_dat.")
  }
  
  # define bins
  if (binning == "quantile") {
    breaks <- unique(stats::quantile(
      df$lpd,
      probs = seq(0, 1, length.out = n_bins + 1),
      na.rm = TRUE
    ))
  } else {
    breaks <- seq(min(df$lpd, na.rm = TRUE),
                  max(df$lpd, na.rm = TRUE),
                  length.out = n_bins + 1)
  }
  
  if (length(breaks) < 2) {
    stop("Could not construct valid LPD bins.")
  }
  
  df$lpd_bin <- cut(df$lpd, breaks = breaks, include.lowest = TRUE, ordered_result = TRUE)
  df <- df[!is.na(df$lpd_bin), , drop = FALSE]
  
  split_idx <- interaction(
    df$model,
    df$sampling_design,
    df$lpd_bin,
    drop = TRUE,
    lex.order = TRUE
  )
  
  pieces <- split(df, split_idx)
  
  out <- lapply(pieces, function(d) {
    n <- nrow(d)
    if (n < min_bin_size) return(NULL)
    
    data.frame(
      model = d$model[1],
      sampling_design = d$sampling_design[1],
      lpd_bin = d$lpd_bin[1],
      n = n,
      lpd_mean = mean(d$lpd, na.rm = TRUE),
      lpd_median = stats::median(d$lpd, na.rm = TRUE),
      rmse = sqrt(mean(d$se, na.rm = TRUE)),
      mae = mean(d$ae, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  
  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out) == 0) {
    stop("No bins satisfied min_bin_size.")
  }
  
  do.call(rbind, out)
}

# ------------------------------------------------------------
# 2. Plot helper
# ------------------------------------------------------------

plot_lpd_rmse_binned <- function(binned_df,
                                 use_median_x = FALSE,
                                 show_points = TRUE) {
  xvar <- if (use_median_x) "lpd_median" else "lpd_mean"
  
  # LaTeX caption:
  # \caption{
  # Root mean squared prediction error (RMSE) as a function of local point density (LPD) for the focal simulation scenario with strong trend and residual correlation range $\rho = 0.1$.
  # LPD values were grouped into quantile-based bins, and RMSE was computed within each bin.
  # Panels compare prediction models and sampling designs.
  # Lower LPD values indicate weaker local support in predictor space and are generally associated with larger prediction errors.
  # }
  # \label{fig:sim_lpd_vs_rmse_binned}
  
  p <- ggplot(binned_df, aes(x = .data[[xvar]], y = rmse, group = 1)) +
    facet_grid(model ~ sampling_design) +
    theme_minimal() +
    labs(
      x = "Local point density (LPD)",
      y = "RMSE",
      title = "RMSE as a function of local point density",
      subtitle = "Strong trend, \u03c1 = 0.1"
    )
  
  if (show_points) {
    p <- p + geom_point(aes(size = n))
  }
  
  p +
    geom_line(linewidth = 0.7) +
    scale_size_continuous(name = "Bin size")
}

# ------------------------------------------------------------
# 3. Example usage
# ------------------------------------------------------------

lpd_binned <- summarize_lpd_error_binned(
  lpd_dat,
  error_var = "se",
  n_bins = 12,
  binning = "quantile",
  min_bin_size = 20
)

p_lpd_rmse <- plot_lpd_rmse_binned(
  lpd_binned,
  use_median_x = FALSE,
  show_points = TRUE
)

print(p_lpd_rmse)
save_plot(p_lpd_rmse, "fig_sim_lpd_vs_rmse_binned_strong_rho01.png", width = 11, height = 6)

# optional CSV export
write.csv(
  lpd_binned,
  file.path("aggregated", "sim_lpd_binned_rmse_strong_rho01.csv"),
  row.names = FALSE
)




#################################################




plot_lpd_rmse_binned_overlay <- function(binned_df,
                                         use_median_x = FALSE,
                                         show_points = TRUE) {
  xvar <- if (use_median_x) "lpd_median" else "lpd_mean"
  
  ggplot(binned_df, aes(x = .data[[xvar]], y = rmse, color = model, group = model)) +
    facet_grid(. ~ sampling_design) +
    geom_line(linewidth = 0.7) +
    {if (show_points) geom_point(aes(size = n))} +
    theme_minimal() +
    labs(
      x = "Local point density (LPD)",
      y = "RMSE",
      title = "RMSE as a function of local point density",
      subtitle = "Strong trend, \u03c1 = 0.1",
      size = "Bin size"
    )
}

p_lpd_rmse_overlay <- plot_lpd_rmse_binned_overlay(lpd_binned)
print(p_lpd_rmse_overlay)
save_plot(p_lpd_rmse_overlay, "fig_sim_lpd_vs_rmse_binned_overlay_strong_rho01.png", width = 11, height = 4.8)





