#' Point track
#'
#' Plot scored ranges as points at bin midpoints. Useful for sparse data
#' (e.g. peak calls) or when an area/bar plot would visually saturate.
#'
#' @inheritParams track_bar
#' @param point.size Numeric. Size of each point.
#' @param point.shape Integer. ggplot2 shape code.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_point(tv_example$gr, "points")
#' @export
track_point <- function(data, track.name = NULL, point.size = 1,
  point.shape = 16, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "point")
}

build_point <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_point")
  final <- final[!is.na(final$y), ]
  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) {
    p <- p + zero_line_layer(ranges, params)
  }
  pcols <- strand_fill_colours(params)
  p <- p +
    geom_point(aes(colour = .data$y < 0), na.rm = TRUE,
      size = params$point.size %||% 1,
      shape = params$point.shape %||% 16,
      alpha = params$alpha) +
    scale_colour_manual(values = pcols, guide = "none") +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}

