
#' Infer case identifier column from loss table
#'
#' Determines the column used to identify prediction cases in a loss data
#' frame. Prefers \code{"id"} if present, otherwise \code{"test_id"}.
#'
#' @param loss_df Data frame containing prediction losses.
#'
#' @return Character string naming the case identifier column.
#' @export
infer_case_id_col <- function(loss_df) {
  if ("id" %in% names(loss_df)) return("id")
  if ("test_id" %in% names(loss_df)) return("test_id")
  stop("Could not infer case id column from loss table.", call. = FALSE)
}


#' Collapse row-level weights to case-level weights
#'
#' Aggregates weights from individual task or row level to case level by
#' summing weights for each unique case identifier.
#'
#' @param loss_df Data frame containing prediction losses.
#' @param weights Numeric vector of weights corresponding to rows of
#'   \code{loss_df}.
#' @param case_id_col Optional character string specifying the case identifier
#'   column. If \code{NULL}, inferred via \code{infer_case_id_col()}.
#'
#' @return Numeric vector of aggregated case-level weights.
#'
#' @seealso \code{\link{infer_case_id_col}}
#'
#' @export
collapse_to_case_weights <- function(loss_df, weights, case_id_col = NULL) {
  stopifnot(length(weights) == nrow(loss_df))

  case_id_col <- case_id_col %||% infer_case_id_col(loss_df)

  keep <- is.finite(weights) & !is.na(loss_df[[case_id_col]])
  w <- as.numeric(weights[keep])
  case_id <- loss_df[[case_id_col]][keep]

  if (length(w) == 0) return(numeric(0))

  as.numeric(tapply(w, case_id, sum))
}



#' Collapse weights by identifier
#'
#' Aggregates a vector of weights to identifier level by summing weights
#' for each unique identifier. This is a convenience wrapper around
#' \code{\link{collapse_to_case_weights}} for cases where weights and
#' identifiers are provided as separate vectors.
#'
#' @param weights Numeric vector of weights.
#' @param unit_id Vector of identifiers corresponding to \code{weights}.
#'
#' @return Numeric vector of aggregated weights at identifier level.
#' @export
collapse_weights_by_id <- function(weights, unit_id) {
  collapse_to_case_weights(
    loss_df = data.frame(id = unit_id),
    weights = weights,
    case_id_col = "id"
  )
}


#' Summarize case-level weight distribution
#'
#' Computes summary statistics for a vector of case-level weights, including
#' effective sample size (ESS), quantiles, and inequality measures.
#'
#' @param w_case Numeric vector of non-negative case-level weights.
#'
#' @return Data frame with summary statistics.
#'
#' @seealso \code{\link{effective_sample_size}},
#'   \code{\link{gini_coefficient}},
#'   \code{\link{q95_weight}}
#'
#' @export
summarize_case_weight_vector <- function(w_case) {
  w_case <- as.numeric(w_case)
  w_case <- w_case[is.finite(w_case) & w_case >= 0]

  if (length(w_case) == 0) {
    return(data.frame(
      n_cases = 0,
      ess_case = NA_real_,
      ess_fraction_case = NA_real_,
      max_weight_case = NA_real_,
      q95_weight_case = NA_real_,
      gini_case = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  ess <- effective_sample_size(w_case)

  data.frame(
    n_cases = length(w_case),
    ess_case = ess,
    ess_fraction_case = ess / length(w_case),
    max_weight_case = max(w_case),
    q95_weight_case = q95_weight(w_case),
    gini_case = gini_coefficient(w_case),
    stringsAsFactors = FALSE
  )
}



#' Construct row-level weight table
#'
#' Combines a loss data frame with a corresponding weight vector into a table
#' containing row identifiers, case identifiers, and selected task descriptors.
#'
#' @param loss_df Data frame containing prediction losses.
#' @param weights Numeric vector of weights corresponding to rows of
#'   \code{loss_df}.
#' @param case_id_col Optional character string specifying the case identifier
#'   column. If \code{NULL}, inferred via \code{infer_case_id_col()}.
#'
#' @return Data frame with row-level weights and identifiers.
#' @export
make_weight_row_table <- function(loss_df,
                                  weights,
                                  case_id_col = NULL) {
  stopifnot(length(weights) == nrow(loss_df))

  case_id_col <- case_id_col %||% infer_case_id_col(loss_df)

  keep_cols <- intersect(
    c(case_id_col, "task_id", "fold", "d", "d_realized", "buffer_radius"),
    names(loss_df)
  )

  out <- loss_df[, keep_cols, drop = FALSE]
  names(out)[names(out) == case_id_col] <- "case_id"
  out$row_id <- seq_len(nrow(loss_df))
  out$weight <- as.numeric(weights)
  out
}



#' Summarize weights at case level
#'
#' Aggregates row-level weights to case level and computes summary statistics
#' for each case, including usage counts, weight totals, and distance summaries
#' if available.
#'
#' @param loss_df Data frame containing prediction losses.
#' @param weights Numeric vector of weights corresponding to rows of
#'   \code{loss_df}.
#' @param case_id_col Optional character string specifying the case identifier
#'   column. If \code{NULL}, inferred via \code{infer_case_id_col()}.
#'
#' @return Data frame with case-level weight summaries.
#' @export
summarize_case_weights <- function(loss_df,
                                   weights,
                                   case_id_col = NULL) {
  row_tab <- make_weight_row_table(
    loss_df = loss_df,
    weights = weights,
    case_id_col = case_id_col
  )

  idx_split <- split(seq_len(nrow(row_tab)), row_tab$case_id)

  out <- lapply(idx_split, function(idx) {
    d <- row_tab[idx, , drop = FALSE]

    dist_col <- if ("d" %in% names(d)) "d" else
      if ("d_realized" %in% names(d)) "d_realized" else
        NULL

    data.frame(
      case_id = d$case_id[1],
      n_uses = nrow(d),
      sum_weight = sum(d$weight, na.rm = TRUE),
      mean_weight = mean(d$weight, na.rm = TRUE),
      median_weight = stats::median(d$weight, na.rm = TRUE),
      max_weight = max(d$weight, na.rm = TRUE),
      q95_weight = q95_weight(d$weight),
      mean_distance = if (!is.null(dist_col)) mean(d[[dist_col]], na.rm = TRUE) else NA_real_,
      weighted_mean_distance = if (!is.null(dist_col)) stats::weighted.mean(d[[dist_col]], d$weight, na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, out)
  rownames(out) <- NULL

  out$weight_share <- out$sum_weight / sum(out$sum_weight, na.rm = TRUE)
  out$sum_weight_norm <- out$sum_weight / mean(out$sum_weight, na.rm = TRUE)
  out
}


#' Bind rows with column completion
#'
#' Combines a list of data frames by row, filling missing columns with
#' \code{NA} to ensure consistent structure.
#'
#' @param rows List of data frames (possibly with differing columns).
#'
#' @return Data frame with all rows bound and missing columns filled.
#'   Returns \code{NULL} if input is empty.
#'
#' @seealso \code{\link{make_weight_row_table}},
#'   \code{\link{infer_case_id_col}}
#'
#' @export
bind_rows_fill <- function(rows) {
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) return(NULL)

  all_cols <- unique(unlist(lapply(rows, names)))

  rows_filled <- lapply(rows, function(d) {
    missing_cols <- setdiff(all_cols, names(d))
    if (length(missing_cols) > 0) {
      for (nm in missing_cols) {
        d[[nm]] <- NA
      }
    }
    d[, all_cols, drop = FALSE]
  })

  out <- do.call(rbind, rows_filled)
  rownames(out) <- NULL
  out
}

