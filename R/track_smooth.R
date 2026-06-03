#' Smoothed line track
#'
#' Render binned scores as a smoothed regression line via
#' [ggplot2::geom_smooth()]: a loess fit by default, with the usual
#' confidence ribbon. Per-strand splitting works the same way as
#' [track_line()]: with `ignore.strand = FALSE`, the `+` and `-` strands
#' fit independent curves coloured by `colour.pos` / `colour.neg`.
#'
#' @inheritParams track_bar
#' @param smooth.method Smoothing method passed to
#'   [ggplot2::geom_smooth()]. Defaults to `"loess"`. Other useful
#'   options: `"lm"`, `"gam"` (with `mgcv` installed).
#' @param smooth.span Span parameter for `loess`. Lower = wigglier,
#'   higher = smoother. Defaults to `0.5`.
#' @param smooth.se Logical. Whether to draw the confidence ribbon.
#'   Defaults to `TRUE`.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_smooth(tv_example$gr, "smoothed")
#' @export
track_smooth <- function(data, track.name = NULL,
  smooth.method = "loess", smooth.span = 0.5, smooth.se = TRUE, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "smooth")
}

build_smooth <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_smooth")
  final <- final[order(final$strand, final$x), ]
  p <- ggplot(final, aes(.data$x, .data$y, group = .data$strand))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  pcols <- strand_fill_colours(params)
  p <- p +
    ggplot2::geom_smooth(aes(colour = .data$strand == "-",
        fill = .data$strand == "-"),
      method = params$smooth.method %||% "loess",
      span = params$smooth.span %||% 0.5,
      se = params$smooth.se %||% TRUE,
      formula = y ~ x,
      alpha = params$alpha * 0.3,
      na.rm = TRUE) +
    scale_colour_manual(values = pcols, guide = "none") +
    scale_fill_manual(values = pcols, guide = "none") +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
