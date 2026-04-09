#' Conditional logging with verbosity levels
#'
#' Prints a timestamped message when the requested verbosity threshold is met.
#'
#' @param verbose Integer verbosity level supplied by the caller.
#' @param level Minimum verbosity level required for printing.
#' @param ... Objects to be concatenated into the message text.
#'
#' @return Invisibly `NULL`.
log_message <- function(verbose = 0, level = 1, ...) {
  if (verbose >= level) {
    timestamp <- format(Sys.time(), "%H:%M:%S")
    message(sprintf("[%s] %s", timestamp, paste(..., collapse = "")))
  }
}



#' Assert presence of required columns
#'
#' Checks whether a data object contains all required columns and throws an
#' error otherwise.
#'
#' @param x Data frame or similar object with named columns.
#' @param required Character vector of required column names.
#'
#' @return Invisibly returns \code{x} if all required columns are present.
#' @export
assert_required_columns <- function(x, required) {
  miss <- setdiff(required, names(x))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  invisible(x)
}

#' Extract coordinates from an sf object
#'
#' Returns point coordinates from an \code{sf} object as a two-column table
#' with columns \code{x} and \code{y}.
#'
#' @param x An \code{sf} object.
#'
#' @return A data.frame with columns \code{x} and \code{y}.
#' @export
xy_from_sf <- function(x) {
  coords <- sf::st_coordinates(x)
  data.frame(x = coords[, 1], y = coords[, 2])
}


#' Rescale numeric values to the unit interval
#'
#' Linearly rescales a numeric vector to the interval \eqn{[0, 1]}. If the
#' input is constant or non-finite, the function returns a vector filled with
#' \code{0.5}.
#'
#' @param z Numeric vector.
#'
#' @return Numeric vector scaled to \eqn{[0, 1]}.
#' @export
rescale01 <- function(z) {
  rng <- range(z, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || diff(rng) == 0) {
    return(rep(0.5, length(z)))
  }
  (z - rng[1]) / diff(rng)
}





#' Save a ggplot object to file
#'
#' Convenience wrapper around \code{ggplot2::ggsave()} that writes a plot
#' to a specified directory with predefined size and resolution.
#'
#' @param p A \code{ggplot} object.
#' @param filename Character string specifying the output file name.
#' @param fig_dir Character string specifying the output directory.
#'   Defaults to the current working directory.
#' @param width Numeric width of the saved plot (in inches).
#' @param height Numeric height of the saved plot (in inches).
#' @param dpi Resolution in dots per inch.
#'
#' @return Invisibly returns the file path of the saved plot.
#'
#' @examples
#' \dontrun{
#' save_plot(p, "figure.png", fig_dir = "figures")
#' }
#'
#' @export
save_plot <- function(p,
                      filename,
                      fig_dir = ".",
                      width = 11,
                      height = 5.2,
                      dpi = 300) {

  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  }

  out_path <- file.path(fig_dir, filename)

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    width = width,
    height = height,
    dpi = dpi
  )

  invisible(out_path)
}



#' NULL-coalescing operator
#'
#' Returns the left-hand side unless it is `NULL`, in which case the right-hand
#' side is returned.
#'
#' @param x Primary value.
#' @param y Fallback value used when `x` is `NULL`.
#'
#' @return `x` if not `NULL`, otherwise `y`.
#' @name NULL-coalescing
#' @rdname null-coalescing
`%||%` <- function(x, y) if (is.null(x)) y else x


#' Check for numeric coordinate columns
#'
#' Verifies that a data object contains numeric columns named `x` and `y`.
#'
#' @param dat A data frame or similar object with named columns.
#'
#' @return Invisibly `TRUE` if the check succeeds.
#' @examples
#' \dontrun{
#' dat <- data.frame(x = 1:3, y = 4:6)
#' check_xy_columns(dat)
#' }
check_xy_columns <- function(dat) {
  if (!all(c("x", "y") %in% names(dat))) {
    stop("Data must contain columns named 'x' and 'y'.", call. = FALSE)
  }
  if (!is.numeric(dat$x) || !is.numeric(dat$y)) {
    stop("Columns 'x' and 'y' must be numeric.", call. = FALSE)
  }
  invisible(TRUE)
}


#' Compute a Euclidean distance matrix
#'
#' Computes pairwise Euclidean distances either within one coordinate set or
#' between two coordinate sets.
#'
#' @param coords1 Matrix or data frame of coordinates with x/y columns or two
#'   columns.
#' @param coords2 Optional second matrix or data frame of coordinates. If
#'   omitted, distances within `coords1` are returned.
#'
#' @return A numeric matrix of Euclidean distances.
#' @examples
#' \dontrun{
#' xy <- data.frame(x = c(0, 1), y = c(0, 1))
#' pairwise_distance_matrix(xy)
#'
#' xy2 <- data.frame(x = c(1, 2), y = c(1, 2))
#' pairwise_distance_matrix(xy, xy2)
#' }
pairwise_distance_matrix <- function(coords1, coords2 = NULL) {
  coords1 <- as.matrix(coords1)

  if (is.null(coords2)) {
    return(as.matrix(stats::dist(coords1)))
  }

  coords2 <- as.matrix(coords2)

  x1 <- coords1[, 1]
  y1 <- coords1[, 2]
  x2 <- coords2[, 1]
  y2 <- coords2[, 2]

  sqrt(outer(x1, x2, "-")^2 + outer(y1, y2, "-")^2)
}
