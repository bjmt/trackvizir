#' Box-plot track (per-bin distribution across samples)
#'
#' Given a named [GenomicRanges::GRangesList] of N samples, bin each
#' sample's signal independently and draw a boxplot per bin
#' summarising the per-sample scores at that position. Useful for
#' showing per-condition variability over the plot window.
#'
#' Without binning (the default), boxplots are drawn at each raw scored
#' position, which is typically much too dense to read, so you'll usually
#' want to set `nbins` or `bin.size` to aggregate first.
#'
#' @param data A named [GenomicRanges::GRangesList] (or list of
#'   GRanges), one element per sample. Unnamed elements are auto-named
#'   `sample_1`, `sample_2`, and so on.
#' @param track.name Optional label.
#' @param boxplot.width Numeric. Width of each box in bp (passed to
#'   [ggplot2::geom_boxplot()] via `width`). Defaults to `NULL`
#'   (ggplot's automatic width).
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @export
track_boxplot <- function(data, track.name = NULL,
  boxplot.width = NULL, ...) {
  if (!is(data, "GRangesList") && !is.list(data))
    stop("[track_boxplot] `data` must be a GRangesList or list of GRanges",
      call. = FALSE)
  args <- c(as.list(environment()), list(...))
  prep_track(args, data, "boxplot")
}

build_boxplot <- function(data, ranges, params) {
  final <- bin_track_data_grlist(data, ranges, params, "track_boxplot")
  if (!nrow(final))
    return(.empty_dist_panel(ranges, params))
  p <- ggplot(final, aes(x = .data$x, y = .data$y, group = .data$x))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  p <- p +
    ggplot2::geom_boxplot(width = params$boxplot.width,
      fill = params$colour.pos,
      alpha = params$alpha, na.rm = TRUE,
      outlier.size = 0.4) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}

# Shared fallback for empty per-bin distribution data.
.empty_dist_panel <- function(ranges, params) {
  ggplot() +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
}
