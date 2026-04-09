
#' Plot a gridded spatial field with optional sample locations
#'
#' Visualizes a gridded spatial field using a raster representation and,
#' optionally, overlays sampled point locations.
#'
#' @param field_dat Data frame containing the spatial field. Must include
#'   numeric columns \code{x}, \code{y}, and the variable specified by
#'   \code{value_col}.
#' @param sample_dat Optional data frame containing sample locations. Must
#'   include columns \code{x} and \code{y}.
#' @param value_col Character string specifying the column in
#'   \code{field_dat} to be visualized.
#' @param title Optional plot title.
#' @param fill_limits Optional numeric vector of length 2 specifying the
#'   limits of the fill scale.
#' @param point_size Numeric; size of overlaid sample points.
#' @param point_stroke Numeric; stroke width of overlaid sample points.
#' @param point_colour Colour used for sample points.
#' @param palette_option Character; viridis palette option passed to
#'   \code{viridis::scale_fill_viridis()}.
#' @param legend_title Optional legend title. Defaults to \code{NULL}.
#'
#' @details
#' The function assumes that \code{field_dat} represents a regular grid and
#' therefore uses \code{ggplot2::geom_raster()}. Rows are sorted by
#' \code{y} and \code{x} before plotting to ensure stable rendering.
#'
#' If \code{sample_dat} is provided, sample locations are overlaid using point
#' symbols for visual comparison with the underlying field.
#'
#' @return A \code{ggplot2} object.
#'
#' @examples
#' \dontrun{
#' p <- plot_field_map(field_dat, sample_dat, value_col = "z")
#' print(p)
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_raster geom_point coord_equal labs theme_minimal theme element_blank
#' @importFrom viridis scale_fill_viridis
#' @export
plot_field_map <- function(field_dat,
                           sample_dat = NULL,
                           value_col = "z",
                           title = NULL,
                           fill_limits = NULL,
                           point_size = 1.2,
                           point_stroke = 0.35,
                           point_colour = "black",
                           palette_option = "D",
                           legend_title = NULL) {
  stopifnot(is.data.frame(field_dat))
  stopifnot(all(c("x", "y", value_col) %in% names(field_dat)))

  if (!is.null(sample_dat)) {
    stopifnot(is.data.frame(sample_dat))
    stopifnot(all(c("x", "y") %in% names(sample_dat)))
  }

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.", call. = FALSE)
  }
  if (!requireNamespace("viridis", quietly = TRUE)) {
    stop("Package 'viridis' is required.", call. = FALSE)
  }

  field_dat <- field_dat[order(field_dat$y, field_dat$x), , drop = FALSE]

  p <- ggplot2::ggplot(
    field_dat,
    ggplot2::aes(
      x = .data[["x"]],
      y = .data[["y"]],
      fill = .data[[value_col]]
    )
  ) +
    ggplot2::geom_raster() +
    ggplot2::coord_equal() +
    viridis::scale_fill_viridis(
      option = palette_option,
      limits = fill_limits,
      oob = scales::squish,
      name = legend_title
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    ) +
    ggplot2::labs(title = title)

  if (!is.null(sample_dat)) {
    p <- p +
      ggplot2::geom_point(
        data = sample_dat,
        ggplot2::aes(x = .data[["x"]], y = .data[["y"]]),
        inherit.aes = FALSE,
        shape = 3,
        size = point_size,
        stroke = point_stroke,
        colour = point_colour
      )
  }

  p
}
