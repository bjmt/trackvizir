#' Line track
#'
#' Plot scored ranges as a connected line at bin midpoints. When
#' `ignore.strand = FALSE`, plus and minus strands are drawn as separate
#' lines coloured by `colour.pos` / `colour.neg`.
#'
#' @inheritParams track_bar
#' @param line.size Numeric. Line width.
#' @param line.type Line type passed to [ggplot2::geom_line()] (e.g. `"solid"`,
#'   `"dashed"`).
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_line(tv_example$gr, "signal")
#' @export
track_line <- function(data, track.name = NULL, line.size = 0.5,
  line.type = "solid", ...) {
  prep_track(c(as.list(environment()), list(...)), data, "line")
}

build_line <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_line")
  final <- final[order(final$strand, final$x), ]
  p <- ggplot(final, aes(.data$x, .data$y, group = .data$strand))
  if (params$zero.line) {
    p <- p + zero_line_layer(ranges, params)
  }
  pcols <- strand_fill_colours(params)
  p <- p +
    geom_line(aes(colour = .data$strand == "-"),
      linewidth = params$line.size %||% 0.5,
      linetype = params$line.type %||% "solid",
      alpha = params$alpha, na.rm = TRUE) +
    scale_colour_manual(values = pcols, guide = "none") +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
