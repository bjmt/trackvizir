#' Lollipop track
#'
#' Plot scored ranges as vertical sticks topped with a point. Bins below
#' zero are coloured with `colour.neg`.
#'
#' @inheritParams track_bar
#' @param lollipop.point.size Numeric. Size of the dot at the tip.
#' @param lollipop.stick.size Numeric. Width of the stick.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_lollipop(tv_example$gr, "lollipop")
#' @export
track_lollipop <- function(data, track.name = NULL, lollipop.point.size = 1.5,
  lollipop.stick.size = 0.3, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "lollipop")
}

build_lollipop <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_lollipop")
  final <- final[final$y != 0 & !is.na(final$y), ]
  pcols <- strand_fill_colours(params)
  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) {
    p <- p + zero_line_layer(ranges, params)
  }
  p <- p +
    geom_segment(aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y,
        colour = .data$y < 0),
      linewidth = params$lollipop.stick.size %||% 0.3, alpha = params$alpha,
      na.rm = TRUE) +
    geom_point(aes(colour = .data$y < 0),
      size = params$lollipop.point.size %||% 1.5, alpha = params$alpha,
      na.rm = TRUE) +
    scale_colour_manual(values = pcols, guide = "none") +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
