#' Line-range track
#'
#' Like [track_errorbar()] but without the caps: just a vertical segment from
#' `low.col` to `high.col` at each position. Useful when the bounds matter
#' more than reading off precise endpoints.
#'
#' @inheritParams track_errorbar
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' gr <- tv_example$gr
#' gr$low <- gr$score - 0.5
#' gr$high <- gr$score + 0.5
#' trackvizir(tv_example$window) +
#'   track_linerange(gr)
#' @export
track_linerange <- function(data, track.name = NULL,
  low.col = "low", high.col = "high", line.size = 0.5, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "linerange")
}

build_linerange <- function(data, ranges, params) {
  df <- .extract_range_columns(data, ranges, params, "track_linerange",
    low_col = params$low.col %||% "low",
    high_col = params$high.col %||% "high")
  p <- ggplot(df, aes(x = .data$x, ymin = .data$low, ymax = .data$high))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  p <- p +
    ggplot2::geom_linerange(linewidth = params$line.size %||% 0.5,
      colour = params$colour.pos,
      alpha = params$alpha, na.rm = TRUE) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  final <- data.frame(y = c(df$low, df$high))
  build_plot_shell(p, final, params, ranges)
}
