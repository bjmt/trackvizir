#' Quantile-ribbon track (per-bin distribution across samples)
#'
#' Given a named [GenomicRanges::GRangesList] of N samples, bin each
#' sample's signal independently and draw a shaded ribbon between the
#' lower and upper quantiles plus a line at the median (or whatever
#' middle quantile is supplied). Cleaner than [track_boxplot()] /
#' [track_violin()] for large windows where per-bin boxes would crowd.
#'
#' @inheritParams track_boxplot
#' @param quantiles Numeric length-3 in `[0, 1]`. The three quantiles to
#'   compute per bin: `(lower, middle, upper)`. Defaults to
#'   `c(0.25, 0.5, 0.75)` (IQR + median).
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' samples <- GenomicRanges::GRangesList(
#'   s1 = tv_example$gr, s2 = tv_example$gr2)
#' trackvizir(tv_example$window) +
#'   track_quantile(samples)
#' @export
track_quantile <- function(data, track.name = NULL,
  quantiles = c(0.25, 0.5, 0.75), ...) {
  if (!is(data, "GRangesList") && !is.list(data))
    stop("[track_quantile] `data` must be a GRangesList or list of GRanges",
      call. = FALSE)
  if (length(quantiles) != 3L || any(quantiles < 0) || any(quantiles > 1) ||
      is.unsorted(quantiles))
    stop("[track_quantile] `quantiles` must be a sorted length-3 numeric ",
      "vector in [0, 1]", call. = FALSE)
  args <- c(as.list(environment()), list(...))
  prep_track(args, data, "quantile")
}

build_quantile <- function(data, ranges, params) {
  long <- bin_track_data_grlist(data, ranges, params, "track_quantile")
  if (!nrow(long))
    return(.empty_panel(ranges, params, c(0, 1)))
  q <- params$quantiles %||% c(0.25, 0.5, 0.75)
  agg <- do.call(rbind, lapply(split(long, long$x), function(d) {
    qs <- stats::quantile(d$y, probs = q, na.rm = TRUE, names = FALSE)
    data.frame(x = d$x[1], qlo = qs[1], qmid = qs[2], qhi = qs[3])
  }))
  agg <- agg[order(agg$x), ]
  final <- data.frame(y = c(agg$qlo, agg$qhi, agg$qmid))
  p <- ggplot(agg, aes(x = .data$x))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  p <- p +
    ggplot2::geom_ribbon(aes(ymin = .data$qlo, ymax = .data$qhi),
      fill = params$colour.pos,
      alpha = params$alpha * 0.35, na.rm = TRUE) +
    ggplot2::geom_line(aes(y = .data$qmid),
      colour = params$colour.pos,
      linewidth = 0.5,
      alpha = params$alpha, na.rm = TRUE) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
