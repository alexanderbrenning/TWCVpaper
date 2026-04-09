#' Augment CV losses with task descriptors
#'
#' Adds task-descriptor variables and realized prediction distances to a
#' cross-validation loss table by matching sample locations to precomputed
#' task descriptors.
#'
#' @param cv_losses Data frame of CV losses containing at least \code{id} and
#'   \code{fold}.
#' @param sample_dat Sample data.
#' @param grid_dat Grid or population data.
#' @param task_vars Character vector of task-descriptor variables.
#'
#' @return List with components \code{losses} (augmented loss table) and
#'   \code{grid_tasks}.
#' @export
augment_cv_task_descriptors <- function(cv_losses,
                                        sample_dat,
                                        grid_dat,
                                        task_vars) {

  stopifnot(!is.null(task_vars), length(task_vars) > 0)
  assert_required_columns(cv_losses, c("id", "fold"))
  assert_required_columns(sample_dat, c("id"))

  task_vars <- intersect(task_vars, names(sample_dat))
  task_vars <- intersect(task_vars, names(grid_dat))

  if (length(task_vars) == 0) {
    stop("No valid task_vars found in sample_dat and grid_dat.", call. = FALSE)
  }

  tasks <- compute_task_descriptors(
    sample_dat = sample_dat,
    grid_dat = grid_dat,
    env_vars = task_vars
  )

  sample_desc <- tasks$sample_tasks

  # enforce uniqueness of id
  if (anyDuplicated(sample_desc$id)) {
    stop("sample_tasks$id must be unique.", call. = FALSE)
  }

  idx <- match(cv_losses$id, sample_desc$id)

  if (anyNA(idx)) {
    stop("Some ids in cv_losses not found in sample_tasks.", call. = FALSE)
  }

  out <- cv_losses
  for (v in task_vars) {
    if (!(v %in% names(sample_desc))) {
      stop("Variable '", v, "' missing in sample_tasks.", call. = FALSE)
    }
    out[[v]] <- sample_desc[[v]][idx]
  }

  # realized prediction distance
  d_realized <- compute_cv_prediction_distances(
    sample_dat = sample_dat,
    folds = cv_losses$fold
  )

  idx_d <- match(out$id, sample_dat$id)
  out$d <- d_realized[idx_d]

  list(
    losses = out,
    grid_tasks = tasks$grid_tasks
  )
}


#' Augment buffered CV task losses with descriptors
#'
#' Adds task-descriptor variables to buffered cross-validation task losses,
#' using \code{test_id} to match tasks to sample locations. The balancing
#' variable \code{d} is set to the realized prediction distance under the
#' buffered training configuration.
#'
#' @param task_losses Data frame of buffered CV losses containing
#'   \code{test_id}.
#' @param sample_dat Sample data.
#' @param grid_dat Grid or population data.
#' @param task_vars Character vector of task-descriptor variables.
#'
#' @return List with components \code{losses} and \code{grid_tasks}.
#' @export
augment_buffered_task_descriptors <- function(task_losses,
                                              sample_dat,
                                              grid_dat,
                                              task_vars = NULL) {

  if (is.null(task_vars)) {
    stop("task_vars must be provided explicitly.", call. = FALSE)
  }

  task_vars <- intersect(task_vars, names(sample_dat))
  task_vars <- intersect(task_vars, names(grid_dat))

  if (length(task_vars) == 0) {
    stop("No valid task_vars found in sample_dat and grid_dat.", call. = FALSE)
  }

  tasks <- compute_task_descriptors(
    sample_dat = sample_dat,
    grid_dat = grid_dat,
    env_vars = task_vars
  )

  task_vars <- intersect(task_vars, names(tasks$sample_tasks))
  if (length(task_vars) == 0) {
    stop("No valid task_vars found in sample_tasks.", call. = FALSE)
  }

  sample_desc <- tasks$sample_tasks[, c("id", task_vars), drop = FALSE]
  idx_desc <- match(task_losses$test_id, sample_desc$id)

  if (anyNA(idx_desc)) {
    stop("Some test_id values in task_losses were not found in sample_dat.", call. = FALSE)
  }

  out <- task_losses
  for (v in task_vars) {
    out[[v]] <- sample_desc[[v]][idx_desc]
  }

  if (!("d_realized" %in% names(out))) {
    stop("task_losses must contain 'd_realized'.", call. = FALSE)
  }

  # Canonical balancing variable: realized distance under buffering
  out$d <- out$d_realized

  # Drop redundant copy to avoid ambiguity downstream
  out$d_realized <- NULL

  list(
    losses = out,
    grid_tasks = tasks$grid_tasks
  )
}


#' Prepare balanced task representations for CV
#'
#' Constructs balanced representations of sample and grid task descriptors
#' for weighting-based estimators such as TWCV.
#'
#' @param loss_df Data frame of sample-level losses.
#' @param grid_tasks Data frame of grid-level task descriptors.
#' @param balancing_vars Character vector of variables used for balancing.
#' @param by Numeric step size for quantile binning.
#'
#' @return List with \code{sample_tasks_bal} and \code{grid_tasks_bal}.
#' @export
prepare_balanced_tasks_cv <- function(loss_df,
                                      grid_tasks,
                                      balancing_vars,
                                      by = 0.2) {

  stopifnot(length(balancing_vars) > 0)

  sample_tasks_bal <- prepare_for_balancing(
    df = loss_df,
    vars = balancing_vars,
    ref_df = grid_tasks,
    by = by
  )

  grid_tasks_bal <- prepare_for_balancing(
    df = grid_tasks,
    vars = balancing_vars,
    ref_df = grid_tasks,
    by = by
  )

  list(
    sample_tasks_bal = sample_tasks_bal,
    grid_tasks_bal = grid_tasks_bal
  )
}


#' Prepare variables for balancing via discretization
#'
#' Transforms variables into categorical representations suitable for
#' balancing. Numeric variables are discretized using quantiles of a
#' reference distribution; categorical variables are aligned to the
#' reference support.
#'
#' @param df Data frame to transform.
#' @param vars Variables to transform.
#' @param ref_df Reference data frame.
#' @param by Quantile step size.
#'
#' @return Modified data frame with additional \code{*_cat} variables.
#' @export
prepare_for_balancing <- function(df,
                                  vars,
                                  ref_df,
                                  by = 0.2) {

  df_out <- df

  for (v in vars) {

    if (!(v %in% names(df))) {
      stop("Variable '", v, "' not found in df.", call. = FALSE)
    }
    if (!(v %in% names(ref_df))) {
      stop("Variable '", v, "' not found in ref_df.", call. = FALSE)
    }

    x_ref <- ref_df[[v]]
    x     <- df[[v]]
    out_name <- paste0(v, "_cat")

    # numeric variables
    if (is.numeric(x_ref) && length(unique(stats::na.omit(x_ref))) > 2) {

      probs <- seq(0, 1, by = by)
      qtiles <- stats::quantile(x_ref, probs = probs, na.rm = TRUE, names = FALSE)

      qtiles <- unique(qtiles)

      # degenerate case
      if (length(qtiles) < 2) {
        levs <- paste0(v, "_Q1")
        df_out[[out_name]] <- factor(
          ifelse(is.na(x), NA, levs),
          levels = levs,
          ordered = TRUE
        )
        next
      }

      qtiles[1] <- -Inf
      qtiles[length(qtiles)] <- Inf

      n_bins <- length(qtiles) - 1L
      levs <- paste0(v, "_Q", seq_len(n_bins))

      df_out[[out_name]] <- cut(
        x,
        breaks = qtiles,
        include.lowest = TRUE,
        labels = levs,
        ordered_result = TRUE
      )

    } else {

      ref_levels <- sort(unique(as.character(stats::na.omit(x_ref))))
      x_chr <- as.character(x)

      x_chr[!(x_chr %in% ref_levels) & !is.na(x_chr)] <- NA_character_

      df_out[[out_name]] <- factor(
        x_chr,
        levels = ref_levels,
        ordered = FALSE
      )
    }
  }

  df_out
}
