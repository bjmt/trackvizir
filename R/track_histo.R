#' Histogram track
#'
#' Like [track_bar()], but always treats the data as a single strand. Useful
#' for non-stranded coverage, where what you want is a histogram-of-bin-values
#' view.
#'
#' @inheritParams track_bar
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_histo(tv_example$gr, "histogram")
#' @export
track_histo <- function(data, track.name = NULL, ...) {
  args <- c(as.list(environment()), list(...))
  args$ignore.strand <- TRUE
  prep_track(args, data, "histo")
}

build_histo <- function(data, ranges, params) {
  params$ignore.strand <- TRUE
  final <- prep_track_data(data, ranges, params, "track_histo")
  final <- final[final$y != 0 & !is.na(final$y), ]
  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) {
    p <- p + zero_line_layer(ranges, params)
  }
  p <- p +
    geom_bar(stat = "identity", na.rm = TRUE,
      width = final$width, alpha = params$alpha,
      fill = params$colour.pos) +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
