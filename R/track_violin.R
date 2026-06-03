#' Violin track (per-bin distribution across samples)
#'
#' Same input model as [track_boxplot()] (a named
#' [GenomicRanges::GRangesList] of N samples), but rendered with
#' [ggplot2::geom_violin()] instead of a boxplot.
#'
#' @inheritParams track_boxplot
#' @param violin.width Numeric. Width of each violin (passed to
#'   [ggplot2::geom_violin()] via `width`).
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' samples <- GenomicRanges::GRangesList(
#'   s1 = tv_example$gr, s2 = tv_example$gr2)
#' trackvizir(tv_example$window) +
#'   track_violin(samples)
#' @export
track_violin <- function(data, track.name = NULL,
  violin.width = NULL, ...) {
  if (!is(data, "GRangesList") && !is.list(data))
    stop("[track_violin] `data` must be a GRangesList or list of GRanges",
      call. = FALSE)
  args <- c(as.list(environment()), list(...))
  prep_track(args, data, "violin")
}

build_violin <- function(data, ranges, params) {
  final <- bin_track_data_grlist(data, ranges, params, "track_violin")
  if (!nrow(final))
    return(.empty_panel(ranges, params, c(0, 1)))
  p <- ggplot(final, aes(x = .data$x, y = .data$y, group = .data$x))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  p <- p +
    ggplot2::geom_violin(width = params$violin.width,
      fill = params$colour.pos,
      alpha = params$alpha, na.rm = TRUE) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
