#' Bar track
#'
#' Plot scored ranges as bars. Width can come from the data ranges directly
#' (when `nbins`/`bin.size` are `NULL`) or from binning. Bars below zero are
#' coloured with `colour.neg`.
#'
#' @param data A [GenomicRanges::GRanges] with a numeric `score` (or set
#'   `score.col` to name a different metadata column).
#' @param track.name Optional label to print beside this track.
#' @param ... Any global parameter from [trackvizir()] (e.g. `ylims`,
#'   `colour.pos`, `bin.size`, `bin.smooth.k`, `highlight.ranges`) to
#'   override for this track only. See [trackvizir()] for the full list.
#'   `reset.params` accepts a character vector of applicable global option
#'   names to restore to their package defaults (including `NULL`). Resets win
#'   over inherited and local values. For example,
#'   `reset.params = "transformation.fun"` disables an inherited transformation.
#'   Ordinary `NULL` arguments continue to inherit. Dedicated options for other
#'   track types warn and are dropped.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_bar(tv_example$gr, "bar")
#' @export
track_bar <- function(data, track.name = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "bar")
}

build_bar <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_bar")
  final <- final[final$y != 0, ]
  # Clamp each bar's horizontal extent to the window so a bar that straddles
  # an edge is cut at the boundary rather than drawn into the x-scale
  # expansion margin. Bars left wholly outside drop out.
  final$xmin <- pmax(final$x - final$width / 2, start(ranges)[1])
  final$xmax <- pmin(final$x + final$width / 2, end(ranges)[1])
  final <- final[final$xmin < final$xmax, ]
  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) {
    p <- p + zero_line_layer(ranges, params)
  }
  barcols <- strand_fill_colours(params)
  p <- p +
    geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0,
        ymax = .data$y, fill = .data$y < 0), na.rm = TRUE,
      alpha = params$alpha) +
    scale_fill_manual(values = barcols, guide = "none") +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
