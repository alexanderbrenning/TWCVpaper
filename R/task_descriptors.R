#' Compute nearest-neighbor distances between point sets
#'
#' Computes Euclidean nearest-neighbor distances from query points to reference
#' points based on coordinate columns `x` and `y`. When `exclude_self = TRUE`
#' and both point sets are identical, the distance to the second-nearest
#' neighbor is returned.
#'
#' @param query_coords Data frame, matrix, or similar object containing point
#'   coordinates in columns `x` and `y`.
#' @param ref_coords Data frame, matrix, or similar object containing reference
#'   coordinates in columns `x` and `y`.
#' @param exclude_self Logical; if `TRUE`, self-matches are excluded when query
#'   and reference coordinates are identical.
#'
#' @return A numeric vector of nearest-neighbor distances, one per query point.
#'
#' @examples
#' \dontrun{
#' pts <- data.frame(x = c(0, 1, 3), y = c(0, 0, 0))
#' nearest_neighbor_distance(pts, pts, exclude_self = TRUE)
#' }
nearest_neighbor_distance <- function(query_coords,
                                      ref_coords,
                                      exclude_self = FALSE) {
  q <- as.matrix(query_coords[, c("x", "y")])
  r <- as.matrix(ref_coords[, c("x", "y")])

  if (!exclude_self) {
    nn <- FNN::get.knnx(data = r, query = q, k = 1)
    return(as.numeric(nn$nn.dist[, 1]))
  }

  # Self-exclusion only matters when query and reference coordinates coincide.
  same_object <- nrow(q) == nrow(r) &&
    isTRUE(all.equal(q, r, check.attributes = FALSE))

  if (!same_object) {
    nn <- FNN::get.knnx(data = r, query = q, k = 1)
    return(as.numeric(nn$nn.dist[, 1]))
  }

  # For identical point sets, use the second-nearest neighbor.
  nn <- FNN::get.knnx(data = r, query = q, k = 2)
  as.numeric(nn$nn.dist[, 2])
}


#' Compute prediction task descriptors for sample and deployment locations
#'
#' Constructs task descriptors of the form \eqn{T = (x, d)}, where `d` is the
#' nearest-neighbor prediction distance and `x` denotes selected environmental
#' covariates. For sample locations, `d` is computed relative to the remaining
#' sample locations. For deployment-grid locations, `d` is computed relative to
#' the sample locations.
#'
#' @param sample_dat Data frame containing sampled observations. Must include
#'   columns `id`, `x`, and `y`.
#' @param grid_dat Data frame containing deployment or prediction locations.
#'   Must include columns `id`, `x`, and `y`.
#' @param env_vars Optional character vector of environmental covariate names to
#'   include in the task descriptors. If `NULL`, all common non-coordinate,
#'   non-response variables are used.
#'
#' @return A named list with two data frames:
#'   \describe{
#'     \item{sample_tasks}{Task descriptors for sample locations.}
#'     \item{grid_tasks}{Task descriptors for deployment-grid locations.}
#'   }
#'
#' @examples
#' \dontrun{
#' sample_dat <- data.frame(
#'   id = 1:3,
#'   x = c(0, 1, 2),
#'   y = c(0, 0, 0),
#'   z = c(10, 11, 12),
#'   elev = c(100, 110, 120)
#' )
#' grid_dat <- data.frame(
#'   id = 1:2,
#'   x = c(0.5, 1.5),
#'   y = c(0, 0),
#'   elev = c(105, 115)
#' )
#' compute_task_descriptors(sample_dat, grid_dat, env_vars = "elev")
#' }
compute_task_descriptors <- function(sample_dat,
                                     grid_dat,
                                     env_vars = NULL) {
  if (!all(c("x", "y") %in% names(sample_dat))) {
    stop("sample_dat must contain columns 'x' and 'y'.", call. = FALSE)
  }
  if (!all(c("x", "y") %in% names(grid_dat))) {
    stop("grid_dat must contain columns 'x' and 'y'.", call. = FALSE)
  }
  if (!("id" %in% names(sample_dat))) {
    stop("sample_dat must contain an 'id' column.", call. = FALSE)
  }
  if (!("id" %in% names(grid_dat))) {
    stop("grid_dat must contain an 'id' column.", call. = FALSE)
  }

  if (is.null(env_vars)) {
    env_vars <- intersect(
      setdiff(names(sample_dat), c("id", "x", "y", "z", "outcome")),
      setdiff(names(grid_dat),   c("id", "x", "y", "z", "outcome"))
    )
  } else {
    env_vars <- intersect(env_vars, intersect(names(sample_dat), names(grid_dat)))
  }

  d_sample <- nearest_neighbor_distance(
    query_coords = sample_dat[, c("x", "y")],
    ref_coords   = sample_dat[, c("x", "y")],
    exclude_self = TRUE
  )

  d_grid <- nearest_neighbor_distance(
    query_coords = grid_dat[, c("x", "y")],
    ref_coords   = sample_dat[, c("x", "y")],
    exclude_self = FALSE
  )

  sample_tasks <- data.frame(
    id = sample_dat$id,
    d = d_sample,
    stringsAsFactors = FALSE
  )

  grid_tasks <- data.frame(
    id = grid_dat$id,
    d = d_grid,
    stringsAsFactors = FALSE
  )

  for (v in env_vars) {
    sample_tasks[[v]] <- sample_dat[[v]]
    grid_tasks[[v]]   <- grid_dat[[v]]
  }

  list(
    sample_tasks = sample_tasks,
    grid_tasks = grid_tasks
  )
}
