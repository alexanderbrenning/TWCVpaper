# Run from the repository root. Read saved results only; no model fitting.
# Outputs: task_counts.csv, no2_calibration_margins.csv, and virtual-species
# calibration margins (RDS) and per-block summaries (CSV), in validation_audit/.
devtools::load_all()
dir.create('validation_audit', showWarnings = FALSE)
counts <- list()
margins <- list()
vs_margins <- list()
# Retain a separate VS table; the NO2-only file is consumed by the shrinkage audit.

# Count actual evaluated tasks. Compact virtual-species results retain weights
# and case IDs, but not necessarily fold assignments or task descriptors.
count_blocks <- function(res, study, file, design = NA_character_, model = NA_character_) {
  for (scheme in c('cv_random', 'cv_spatial', 'cv_knndm_geo', 'cv_knndm_feature', 'buffered_loo')) {
    block <- res[[scheme]]
    if (is.null(block)) next
    task_info <- block$task_object$task_info
    constraints <- block$task_object$constraints
    if (!is.null(block$results)) block <- block$results
    losses <- block$losses
    n <- if (!is.null(losses)) nrow(losses) else length(block$weights$dwcv$weights)
    if (n == 0L) n <- NA_integer_
    folds <- block$folds
    if (is.null(folds)) folds <- losses$fold
    fits <- if (scheme == 'buffered_loo') n else if (length(folds)) length(unique(folds[!is.na(folds)])) else NA_integer_
    # For fold-based CV, each original case appears in exactly one test fold.
    fold_counts <- if (length(folds) && !anyNA(folds)) table(folds) else integer(0)
    min_train <- if (length(task_info$n_train)) min(task_info$n_train) else
      if (length(fold_counts) && scheme != 'buffered_loo') length(folds) - max(fold_counts) else NA_real_
    max_excluded <- if (length(task_info$removed_frac)) max(task_info$removed_frac) else
      if (length(fold_counts) && scheme != 'buffered_loo') max(fold_counts) / length(folds) else NA_real_
    counts[[length(counts) + 1L]] <<- data.frame(study, file, design, model, scheme,
      n_tasks = n, n_fits = fits,
      min_train_observed = min_train,
      max_excluded_observed = max_excluded,
      configured_max_holdout = if (length(constraints$max_holdout_frac)) constraints$max_holdout_frac else NA_real_,
      configured_min_train = if (length(constraints$min_train_n)) constraints$min_train_n else NA_real_)
  }
}

# Compare empirical proportions on the exact target-derived categories.
# Missing descriptor values are reported separately, not silently counted as
# covered. Proportions are conditional on nonmissing category assignments.
margin_diagnostics <- function(res, model, study = 'no2', file = NA_character_, design = NA_character_) {
  target <- res$tasks$grid_tasks
  if (is.null(target)) {
    warning('Missing target task descriptors: ', study, '/', file, '/', design, '/', model)
    return(invisible(NULL))
  }
  for (scheme in c('cv_random', 'cv_spatial', 'cv_knndm_geo', 'cv_knndm_feature', 'buffered_loo')) {
    block <- res[[scheme]]
    if (is.null(block)) next
    if (!is.null(block$results)) block <- block$results
    losses <- block$losses
    if (is.null(losses)) next
    for (est in names(block$weights)) {
      if (est != 'dwcv' && !startsWith(est, 'twcv')) next
      w <- block$weights[[est]]
      spec <- block$twcv_specs[[est]]
      vars <- if (est == 'dwcv') 'd' else spec$balancing_vars
      by <- if (est == 'dwcv') 0.2 else spec$balance_by
      if (!length(vars) || length(by) != 1L) {
        warning('Missing calibration specification: ', scheme, '/', est)
        next
      }
      if (any(vapply(list(w$weights_raw, w$weights), function(x) length(x) != nrow(losses) || any(!is.finite(x)) || any(x < 0) || sum(x) <= 0, logical(1)))) {
        if (study == 'virtual_species') {
          warning('Invalid saved weights: ', file, '/', design, '/', model, '/', scheme, '/', est, '; skipping margin audit for this block.')
          next
        }
        stop('Invalid saved weights: ', scheme, '/', est)
      }
      bal <- prepare_balanced_tasks_cv(losses, target, balancing_vars = vars, by = by)
      for (v in vars) {
        a <- bal$sample_tasks_bal[[paste0(v, '_cat')]]
        b <- bal$grid_tasks_bal[[paste0(v, '_cat')]]
        lev <- levels(b)
        prop <- function(x, ww) {
          z <- vapply(lev, function(l) sum(ww[!is.na(x) & x == l]), numeric(1))
          if (sum(z) > 0) z / sum(z) else rep(NA_real_, length(z))
        }
        p <- prop(b, rep(1, length(b)))
        q <- prop(a, rep(1, length(a)))
        raw <- prop(a, w$weights_raw)
        final <- prop(a, w$weights)
        row <- data.frame(model, scheme, estimator = est, descriptor = v,
          category = lev, target = p, unweighted = q, calibrated = raw, shrunk = final,
          uncovered_target_mass = sum(p[!is.na(q) & q == 0]),
          abs_imbalance_before = abs(q-p), abs_imbalance_raw = abs(raw-p), abs_imbalance_final = abs(final-p),
          target_missing_fraction = mean(is.na(b)), validation_missing_fraction = mean(is.na(a)),
          converged = if (length(w$converged)) w$converged else NA,
          iterations = if (length(w$iterations)) w$iterations else NA_integer_)
        if (study == 'virtual_species') {
          vs_margins[[length(vs_margins) + 1L]] <<- cbind(file = file, design = design, row)
        } else {
          margins[[length(margins) + 1L]] <<- row
        }
      }
    }
  }
}

for (f in list.files('sim_analysis', pattern = '\\.rds$', full.names = TRUE)) {
  if (basename(f) == 'analysis_run_summary.rds') next
  res <- readRDS(f)
  count_blocks(res, 'geostatistical', basename(f), model = if (length(res$meta$model)) res$meta$model else NA_character_)
}
for (f in list.files('vs_results', pattern = '^vsim_iter_.*\\.rds$', full.names = TRUE)) {
  obj <- readRDS(f)
  for (design in names(obj$results)) {
    for (model in names(obj$results[[design]])) {
      rr <- obj$results[[design]][[model]]
      if (is.null(rr$tasks$grid_tasks)) {
        rr$tasks$grid_tasks <- obj$diagnostics$grid_tasks_by_design[[design]]
      }
      count_blocks(rr, 'virtual_species', basename(f), design, model)
      if (!is.null(rr$tasks$grid_tasks)) {
        margin_diagnostics(rr, model, 'virtual_species', basename(f), design)
      }
    }
  }
}
if (file.exists('no2_results/res_no2.rds')) {
  obj <- readRDS('no2_results/res_no2.rds')
  for (model in names(obj$results)) {
    count_blocks(obj$results[[model]], 'no2', 'res_no2.rds', model = model)
    margin_diagnostics(obj$results[[model]], model)
  }
} else {
  warning('NO2 results not found; no calibration diagnostics produced.')
}
if (length(counts)) {
  tab <- do.call(rbind, counts)
  write.csv(tab, 'validation_audit/task_counts.csv', row.names = FALSE)
  print(unique(tab[, c('study', 'scheme', 'n_tasks', 'n_fits', 'configured_max_holdout', 'configured_min_train')]))
} else {
  warning('No saved validation blocks found.')
}
if (length(margins)) {
  tab <- do.call(rbind, margins)
  write.csv(tab, 'validation_audit/no2_calibration_margins.csv', row.names = FALSE)
  message('Saved category-level calibration diagnostics.')
}
if (length(vs_margins)) {
  vs_tab <- do.call(rbind, vs_margins)
  saveRDS(vs_tab, 'validation_audit/vs_calibration_margins.rds')
  # One row per replicate/model/generator/estimator. The category table has
  # repeated uncovered mass within descriptors, so use the maximum rather
  # than summing repeated values. All proportions are on a 0--1 scale.
  groups <- split(vs_tab, interaction(vs_tab$file, vs_tab$design, vs_tab$model,
    vs_tab$scheme, vs_tab$estimator, drop = TRUE))
  max_finite <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  summary <- do.call(rbind, lapply(groups, function(z) {
    data.frame(z[1L, c('file', 'design', 'model', 'scheme', 'estimator', 'converged', 'iterations')],
      max_uncovered_marginal_mass = max_finite(z$uncovered_target_mass),
      max_abs_imbalance_before = max_finite(z$abs_imbalance_before),
      max_abs_imbalance_raw = max_finite(z$abs_imbalance_raw),
      max_abs_imbalance_final = max_finite(z$abs_imbalance_final),
      max_target_missing_fraction = max_finite(z$target_missing_fraction),
      max_validation_missing_fraction = max_finite(z$validation_missing_fraction))
  }))
  write.csv(summary, 'validation_audit/vs_calibration_summary.csv', row.names = FALSE)
  message('Saved virtual-species calibration diagnostics.')
}
message('Installed CAST version (not necessarily the version used for saved results): ',
        if (requireNamespace('CAST', quietly = TRUE)) as.character(packageVersion('CAST')) else 'not installed')
