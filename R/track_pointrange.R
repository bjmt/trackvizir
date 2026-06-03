#' Point-range track
#'
#' Render a point at `mid.col` with a vertical range from `low.col` to
#' `high.col`, i.e. a point estimate plus its confidence interval, one per
#' range. Like [track_errorbar()], but with the midpoint emphasized.
#'
#' @inheritParams track_errorbar
#' @param mid.col Character. Metadata column name for the point
#'   estimate. Defaults to `"score"`.
#' @param point.size Numeric. Radius of the central point.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' gr <- tv_example$gr
#' gr$low <- gr$score - 0.5
#' gr$high <- gr$score + 0.5
#' trackvizir(tv_example$window) +
#'   track_pointrange(gr)
#' @export
track_pointrange <- function(data, track.name = NULL,
  low.col = "low", high.col = "high", mid.col = "score",
  line.size = 0.5, point.size = 0.6, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "pointrange")
}

build_pointrange <- function(data, ranges, params) {
  df <- .extract_range_columns(data, ranges, params, "track_pointrange",
    low_col = params$low.col %||% "low",
    high_col = params$high.col %||% "high",
    mid_col = params$mid.col %||% "score")
  p <- ggplot(df, aes(x = .data$x, y = .data$mid,
      ymin = .data$low, ymax = .data$high))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  p <- p +
    ggplot2::geom_pointrange(linewidth = params$line.size %||% 0.5,
      size = params$point.size %||% 0.6,
      colour = params$colour.pos,
      alpha = params$alpha, na.rm = TRUE) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  final <- data.frame(y = c(df$low, df$high, df$mid))
  build_plot_shell(p, final, params, ranges)
}
